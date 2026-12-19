"""Issue #35: exact-enumeration CPU pilot; no QiankunNet training claim."""
import argparse
import hashlib
import json
import resource
import tempfile
import time
from pathlib import Path

import numpy as np
from pyscf import ao2mo, fci, gto, scf
from pyscf.tools import fcidump

ARCHIVE_FCI = -107.43849085267871
FCIDUMP_SHA = "f84a1bc3179bd6302252ead465ecd4a0556e4d4d5d7b51919714d0059a8799a4"


def reference_n2():
    # Fixed name in the isolated runner workspace; no caller-provided path.
    path = Path("FCIDUMP")
    assert path.is_file() and not path.is_symlink()
    assert hashlib.sha256(path.read_bytes()).hexdigest() == FCIDUMP_SHA
    data = fcidump.read("FCIDUMP", verbose=False)
    n = data["NORB"]
    ne = data["NELEC"]
    assert (n, ne, data["MS2"]) == (10, 14, 0)
    solver = fci.direct_spin1.FCISolver()
    solver.conv_tol = 1e-11
    solver.max_cycle = 200
    solver.max_space = 36
    start = time.perf_counter()
    energy, vec = solver.kernel(data["H1"], data["H2"], n, ne, ecore=data["ECORE"])
    h2 = solver.absorb_h1e(data["H1"], data["H2"], n, ne, fac=0.5)
    hv = solver.contract_2e(h2, vec, n, ne) + data["ECORE"] * vec
    residual = float(np.linalg.norm(hv - energy * vec))
    err = float(energy - ARCHIVE_FCI)
    out = {"energy_Ha": float(energy), "archived_FCI_Ha": ARCHIVE_FCI,
               "difference_Ha": err, "residual_norm_Ha": residual,
               "norm": float(np.linalg.norm(vec)), "converged": bool(solver.converged),
               "dimensions": list(vec.shape), "seconds": time.perf_counter()-start}
    print(json.dumps(out), flush=True)
    assert solver.converged and residual < 1e-5 and abs(err) < 1e-6
    assert abs(out["norm"] - 1) < 1e-9


def h2_matrix(distance):
    return chain_matrix(distance, 2)


def chain_matrix(distance, n):
    mol = gto.M(atom=[("H", (0., 0., i * distance)) for i in range(n)], basis="sto-3g",
                unit="Angstrom", spin=0, verbose=0)
    mf = scf.RHF(mol).run(conv_tol=1e-12, max_cycle=200)
    assert mf.converged
    c = mf.mo_coeff
    assert c.shape[1] == n and mol.nelec == (n // 2, n // 2)
    h1 = c.T @ mf.get_hcore() @ c
    h2 = ao2mo.kernel(mol, c)
    solver = fci.direct_spin1.FCISolver()
    solver.conv_tol = 1e-12
    exact, _ = solver.kernel(h1, h2, n, mol.nelec, ecore=mol.energy_nuc())
    assert solver.converged
    eff = solver.absorb_h1e(h1, h2, n, mol.nelec, fac=0.5)
    side = fci.cistring.num_strings(n, n // 2)
    dim = side**2
    basis = np.eye(dim).reshape(dim, side, side)
    mat = np.column_stack([
        solver.contract_2e(eff, v, n, mol.nelec).reshape(dim) for v in basis
    ]) + mol.energy_nuc() * np.eye(dim)
    assert np.allclose(mat, mat.T, atol=1e-12, rtol=0)
    assert abs(np.linalg.eigvalsh(mat)[0] - exact) < 1e-10
    return mat, float(exact), float(mf.e_tot)


def h2_problem(distance):
    import torch as pt

    mat, exact, hf = h2_matrix(distance)
    h = pt.tensor(mat, dtype=pt.cdouble)
    eigenvalues, eigenvectors = np.linalg.eigh(mat)
    ground = pt.tensor(eigenvectors[:, 0], dtype=pt.cdouble)
    assert abs(float(eigenvalues[0])-exact) < 1e-10
    gap = float(eigenvalues[1] - eigenvalues[0])
    assert gap > 1e-8
    # PySCF CI row = alpha orbital, column = beta orbital.
    # ANQS direct permutation: even/odd indices carry opposite spin.
    states = pt.tensor([[int(a == 0), int(b == 0), int(a == 1), int(b == 1)]
                        for a in range(2) for b in range(2)], dtype=pt.int64)
    assert pt.all(states.sum(dim=1) == 2)
    assert pt.all(states[:, ::2].sum(dim=1) == 1)
    return h, ground, exact, hf, gap, states


def h2_ansatz(seed, states, work):
    return chain_ansatz(seed, states, work, 2)


def chain_ansatz(seed, states, work, n):
    import torch as pt
    from anqs.base import HilbertSpace
    from anqs.base.qubit_grouping import QubitGroupingConfig
    from anqs.stochastic.ansatzes.anqs import ANQSConfig, LogAbsPhaseANQS
    from anqs.stochastic.maskers import LocallyDecomposableMasker
    from anqs.stochastic.symmetries import (
        ParticleNumberSymmetry,
        SpinHalfProjectionSymmetry,
    )

    hs = HilbertSpace(qubit_num=2 * n, device=pt.device("cpu"),
                      parent_dir=work, rng_seed=seed,
                      popcount_mode="memory_efficient")
    masker = LocallyDecomposableMasker(
        hilbert_space=hs, symmetries=(
            ParticleNumberSymmetry(hilbert_space=hs, particle_num=n),
            SpinHalfProjectionSymmetry(hilbert_space=hs, spin=0),
        ))
    config = ANQSConfig(qubit_grouping_config=QubitGroupingConfig(qubit_per_qudit=1))
    model = LogAbsPhaseANQS(hilbert_space=hs, masker=masker, config=config)
    ids = hs.base_vec2base_idx(states)
    assert pt.equal(hs.base_idx2base_vec(ids), states)
    initial = model(ids).detach().clone()
    return model, ids, initial


def neural_h2(expanded=False):
    import torch as pt

    pt.set_num_threads(1)
    seeds = range(400, 412) if expanded else (333, 334, 335)
    learning_rates = (0.001, 0.003, 0.01) if expanded else (0.01, 0.001)

    def optimize(label, params, amplitudes, h, ground, exact, hf, distance, seed, lr):
        opt = pt.optim.Adam(params, lr=lr)
        start = time.perf_counter()
        best = float("inf")
        first = None
        checkpoints = {}
        initial_state = None
        first_step_displacement = None
        first_target_step = None
        first_target_seconds = None
        for step in range(301):
            psi = amplitudes()
            norm = pt.vdot(psi, psi).real
            assert pt.isfinite(psi).all() and abs(float(norm.detach())-1) < 1e-8
            energy = (pt.vdot(psi, h @ psi) / norm).real
            value = float(energy.detach())
            assert np.isfinite(value) and value >= exact - 1e-9
            state = (psi / pt.sqrt(norm)).detach()
            if first is None:
                first = value
                initial_state = state.clone()
            if step == 1:
                overlap2 = float(pt.vdot(initial_state, state).abs().square())
                assert 0.0 <= overlap2 <= 1.0 + 1e-10
                first_step_displacement = max(0.0, 1.0 - overlap2)
            fidelity = float(pt.vdot(ground, state).abs().square())
            assert 0.0 <= fidelity <= 1.0 + 1e-10
            if value-exact <= 0.0016 and first_target_step is None:
                first_target_step = step
                first_target_seconds = time.perf_counter()-start
            best = min(best, value)
            if step in (0, 1, 25, 100, 300):
                checkpoints[str(step)] = 1000*(value-exact)
            if step < 300:
                opt.zero_grad()
                energy.backward()
                opt.step()
        result = {"distance_A": distance, "seed": seed, "lr": lr,
                  "representation": label, "exact_FCI_Ha": exact,
                  "HF_Ha": hf, "initial_Ha": first, "best_Ha": best,
                  "final_Ha": value, "best_error_mHa": 1000*(best-exact),
                  "final_error_mHa": 1000*(value-exact),
                  "norm": float(norm.detach()), "checkpoints_mHa": checkpoints,
                  "first_step_displacement": first_step_displacement,
                  "initial_fidelity": float(pt.vdot(ground, initial_state).abs().square()),
                  "final_fidelity": fidelity,
                  "first_target_step": first_target_step,
                  "first_target_seconds": first_target_seconds,
                  "final_target": value-exact <= 0.0016,
                  "seconds": time.perf_counter()-start,
                  "peak_rss_KiB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
        print(json.dumps(result), flush=True)
        return first


    for distance in (0.74, 3.0):
        h, ground, exact, hf, _, states = h2_problem(distance)
        for seed in seeds:
            seed_initial = None
            for lr in learning_rates:
                with tempfile.TemporaryDirectory() as work:
                    model, ids, initial = h2_ansatz(seed, states, work)
                    if seed_initial is None:
                        seed_initial = initial.clone()
                    else:
                        assert pt.equal(initial, seed_initial)
                    direct = pt.nn.Parameter(initial.clone())
                    assert pt.equal(direct.detach(), initial)

                    def direct_normalized(direct=direct):
                        return direct / pt.linalg.vector_norm(direct)

                    neural_first = optimize("ANQS", model.parameters(), lambda model=model, ids=ids: model(ids),
                                            h, ground, exact, hf, distance, seed, lr)
                    direct_first = optimize("direct_CI", [direct], direct_normalized,
                                            h, ground, exact, hf, distance, seed, lr)
                    assert abs(neural_first - direct_first) < 1e-12


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference", action="store_true")
    parser.add_argument("--neural", action="store_true")
    parser.add_argument("--expanded", action="store_true")
    args = parser.parse_args()
    if args.reference:
        reference_n2()
    if args.neural or args.expanded:
        neural_h2(expanded=args.expanded)
