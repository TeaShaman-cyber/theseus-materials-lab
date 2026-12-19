"""Issue #35. Paired H2/H4 spin transfer and prospective checkpoint selection."""
import itertools
import json
import sys
import tempfile
import time
from contextlib import redirect_stdout

import numpy as np
import torch as pt
from nnqs_cpu_pilot import chain_ansatz, chain_matrix
from nnqs_spin_sr import unit_state
from pyscf.fci import cistring, spin_op

STEPS = 296
SEEDS = range(700, 712)
JOBS = tuple(itertools.product(("direct", "ANQS"), (False, True)))


def spin_basis(n):
    strings = cistring.make_strings(range(n), n // 2).tolist()
    # Bits are labels for PySCF alpha-row/beta-column CI coefficients.
    states = pt.tensor([[int(x >> i) & 1 for i in range(n) for x in (a, b)]
                        for a, b in itertools.product(strings, repeat=2)], dtype=pt.int64)
    assert len(pt.unique(states, dim=0)) == len(states)
    assert all(pt.all(states[:, k::2].sum(dim=1) == n // 2) for k in (0, 1))
    eye = np.eye(len(states))
    basis = eye.reshape(-1, len(strings), len(strings))
    s2 = np.column_stack([
        spin_op.contract_ss(v.copy(), n, (n // 2, n // 2)).ravel() for v in basis
    ])
    np.testing.assert_allclose(s2, s2.T, atol=1e-12)
    values, vectors = np.linalg.eigh(s2)
    ranks = {2: [3, 1, 0], 4: [20, 15, 1]}[n]
    np.testing.assert_allclose(values, np.repeat([0, 2, 6], ranks), atol=1e-10)
    # P(S=0) from the physical spin eigenvalues, independent of the Hamiltonian.
    projector = (eye - s2 / 2) @ (eye - s2 / 6)
    singlets = vectors[:, :ranks[0]]
    np.testing.assert_allclose(projector, singlets @ singlets.T, atol=1e-12)
    np.testing.assert_allclose(projector @ projector, projector, atol=1e-12)
    return states, projector, singlets


def problem(n, spacing):
    states, projector, singlets = spin_basis(n)
    matrix, exact, _ = chain_matrix(spacing, n)
    np.testing.assert_allclose(projector @ matrix, matrix @ projector, atol=1e-10, rtol=0)
    levels, vectors = np.linalg.eigh(matrix)
    ground = vectors[:, 0]
    np.testing.assert_allclose(projector @ ground, ground, atol=1e-8, rtol=0)
    energies, spin_vectors = np.linalg.eigh(singlets.T @ matrix @ singlets)
    assert abs(energies[0] - exact) < 1e-9 and levels[1] > levels[0] + 1e-9
    excited = singlets @ spin_vectors[:, 1]
    assert abs(ground @ excited) < 1e-8
    np.testing.assert_allclose(matrix @ excited, energies[1] * excited, atol=1e-9)
    gaps = [1000 * float(v[1] - v[0]) for v in (levels, energies)]
    h, proj, ref = (pt.tensor(x, dtype=pt.cdouble) for x in (matrix, projector, ground))
    return states, (h, proj, ref, exact, gaps)


def energy(psi, h):
    return pt.vdot(psi, h @ psi).real


def assess(state, data, restricted):
    h, proj, ref, exact, gaps = data
    assert abs(float(state.norm()) - 1) < 1e-10
    error = 1000 * (float(energy(state, h)) - exact)
    fidelity = float(pt.vdot(ref, state).abs().square())
    leakage = float((state - proj @ state).abs().square().sum())
    assert 0 <= fidelity <= 1 + 1e-10
    assert leakage <= 1 - fidelity + 1e-9
    assert not restricted or leakage < 1e-16
    assert error >= gaps[int(restricted)] * (1 - fidelity) - 1e-6
    return {"mHa": error, "fidelity": fidelity, "non_singlet": leakage}


def train(params, amplitudes, data, restricted, lr):
    h, projector, _, exact, gaps = data
    opt = pt.optim.Adam(params, lr=lr)
    minimum = float("inf")
    trace = []
    start = time.perf_counter()
    for step in range(STEPS + 1):
        raw = amplitudes()
        psi = unit_state(raw, projector if restricted else None)
        value = energy(psi, h)
        observed = float(value.detach())
        assert np.isfinite(observed) and observed >= exact - 1e-9
        trace.append(observed)
        if step == 0:
            initial = psi.detach().clone()
        if observed < minimum:
            minimum = observed
            saved = psi.detach().clone()
            chosen = step
        if step < STEPS:
            opt.zero_grad()
            value.backward()
            opt.step()
    elapsed = time.perf_counter() - start
    assert chosen == int(np.argmin(trace))
    assert abs(float(energy(saved, h)) - minimum) < 1e-12
    return {"initial": assess(initial, data, restricted),
            "final": assess(psi.detach(), data, restricted),
            "best": assess(saved, data, restricted), "step": chosen,
            "seconds": elapsed, "gaps_mHa": gaps, "exact_Ha": exact,
            "trace_Ha": trace, "best_state": pt.view_as_real(saved).tolist()}


def paired_trials(n, states, data, seed, work):
    pt.manual_seed(seed)
    np.random.seed(seed)
    model, ids, initial = chain_ansatz(seed, states, work, n)
    assert abs(float(initial.norm()) - 1) < 1e-8
    baseline = {k: v.detach().clone() for k, v in model.state_dict().items()}
    k = (seed - SEEDS.start) % len(JOBS)
    for rep, restricted in JOBS[k:] + JOBS[:k]:
        if rep == "direct":
            direct = pt.nn.Parameter(initial.clone())
            result = train([direct], lambda x=direct: x, data, restricted, 0.01)
        else:
            model.load_state_dict(baseline)
            assert pt.equal(model(ids).detach(), initial)
            result = train(model.parameters(), lambda: model(ids), data, restricted, 0.001)
        result.update(n=n, seed=seed, rep=rep, singlet=restricted)
        yield result


def run(output):
    pt.set_num_threads(1)
    for n, spacing in itertools.product((2, 4), (0.74, 3.0)):
        states, data = problem(n, spacing)
        print(f"H{n} spacing={spacing} gaps mHa={data[-1]}", flush=True)
        for seed in SEEDS:
            with tempfile.TemporaryDirectory() as work:
                group = list(paired_trials(n, states, data, seed, work))
            assert {(r["rep"], r["singlet"]) for r in group} == set(JOBS)
            for restricted in (False, True):
                pair = [r["initial"] for r in group if r["singlet"] == restricted]
                for field in pair[0]:
                    assert abs(pair[0][field] - pair[1][field]) < 1e-9
            for record in group:
                record["spacing"] = spacing
                record["ground_state"] = data[2].real.tolist()
                record["hamiltonian_Ha"] = data[0].real.tolist()
                print(json.dumps(record, allow_nan=False), file=output, flush=True)


if __name__ == "__main__":
    stream = sys.stdout
    with redirect_stdout(sys.stderr):
        run(stream)
