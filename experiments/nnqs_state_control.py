"""Issue #35: match amplitude-evaluation budgets for Adam state controls."""
import json
import statistics
import tempfile
import time

import numpy as np
import torch as pt
from nnqs_cpu_pilot import h2_matrix

METHODS = (
    ("fixed_001", 0.001, None, False),
    ("fixed_003", 0.003, None, False),
    ("fixed_010", 0.01, None, False),
    ("state", 0.01, 0.01, False),
    ("energy", 0.01, None, True),
    ("both", 0.01, 0.01, True),
)
TIMES = (0.1, 0.5, 1.0, 2.0)
BUDGET = 301
MAX_TRIALS = 12


def displacement(left, right):
    """Stable squared norm of the component orthogonal to a unit state."""
    residual = right - pt.vdot(left, right) * left
    return float(pt.vdot(residual, residual).real)


def evaluate(amplitudes, h, ground, exact, gap):
    psi = amplitudes()
    norm = pt.vdot(psi, psi).real
    assert pt.isfinite(psi).all() and abs(float(norm.detach()) - 1) < 1e-8
    energy = (pt.vdot(psi, h @ psi) / norm).real
    state = (psi / pt.sqrt(norm)).detach()
    value = float(energy.detach())
    fidelity = float(pt.vdot(ground, state).abs().square())
    assert np.isfinite(value) and value >= exact - 1e-9
    assert 0 <= fidelity <= 1 + 1e-10
    assert value - exact >= gap * (1 - fidelity) - 1e-9
    return energy, state, (1000 * (value - exact), fidelity)


def optimize(parameters, amplitudes, h, ground, exact, gap, method, budget=BUDGET):
    label, lr, radius, descent = method
    params = list(parameters)
    optimizer = pt.optim.Adam(params, lr=lr)
    control = radius is not None or descent
    started = time.perf_counter()
    energy, state, metrics = evaluate(amplitudes, h, ground, exact, gap)
    initial_state = state.clone()
    timeline = [(time.perf_counter() - started, *metrics)]
    evaluations, backwards, rejected, accepted = 1, 0, 0, 0
    max_displacement = 0.0
    max_energy_increase = 0.0
    reason = "evaluation_budget"
    while evaluations < budget:
        optimizer.zero_grad()
        energy.backward()
        backwards += 1
        before = [p.detach().clone() for p in params] if control else []
        optimizer.step()
        # Adam moments advance once per gradient, never per trial. A fully
        # rejected proposal restores parameters and terminates the run.
        delta = [p.detach() - b for p, b in zip(params, before)] if control else []
        accepted_trial = False
        for trial in range(MAX_TRIALS if control else 1):
            if evaluations >= budget:
                break
            if trial:
                with pt.no_grad():
                    for p, b, d in zip(params, before, delta):
                        p.copy_(b + 2.0 ** (-trial) * d)
            candidate = evaluate(amplitudes, h, ground, exact, gap)
            evaluations += 1
            _, candidate_state, candidate_metrics = candidate
            movement = displacement(state, candidate_state)
            increase = candidate_metrics[0] - metrics[0]
            assert 0 <= movement <= 1 + 1e-10
            if ((radius is None or movement <= radius)
                    and (not descent or increase <= 1e-9)):
                energy, state, metrics = candidate
                accepted += 1
                accepted_trial = True
                max_displacement = max(max_displacement, movement)
                max_energy_increase = max(max_energy_increase, increase)
                timeline.append((time.perf_counter() - started, *metrics))
                break
            rejected += 1
        if not accepted_trial:
            # Search exhausted or evaluation budget reached. The old graph is
            # invalid after trial writes; keep its detached state/metrics.
            assert control
            reason = "evaluation_budget" if evaluations == budget else "no_acceptable_trial"
            with pt.no_grad():
                for p, b in zip(params, before):
                    p.copy_(b)
            break
    elapsed = time.perf_counter() - started
    assert len(timeline) == accepted + 1
    assert evaluations == 1 + accepted + rejected <= budget
    assert accepted <= backwards <= budget - 1
    assert not control or radius is None or max_displacement <= radius
    assert not descent or max_energy_increase <= 1e-9
    snapshots = {}
    for limit in TIMES:
        available = [entry for entry in timeline if entry[0] <= limit]
        snapshots[str(limit)] = list(available[-1][1:]) if available else None
    target = next((entry[0] for entry in timeline if entry[1] <= 1.6), None)
    return {
        "method": label, "initial_error_mHa": timeline[0][1],
        "initial_fidelity": timeline[0][2], "final_error_mHa": metrics[0],
        "final_fidelity": metrics[1], "best_error_mHa": min(x[1] for x in timeline),
        "seconds": elapsed, "first_target_seconds": target,
        "evaluations": evaluations, "backwards": backwards, "accepted": accepted,
        "rejected": rejected, "max_displacement": max_displacement,
        "max_energy_increase_mHa": max_energy_increase, "stop": reason,
        "at_seconds": snapshots,
    }, initial_state


def self_test():
    a = pt.tensor([1, 0], dtype=pt.cdouble)
    b = pt.tensor([0, 1], dtype=pt.cdouble)
    assert displacement(a, a * 1j) == 0
    assert displacement(a, b) == 1
    mixed = (a + b * 1j) / np.sqrt(2)
    assert abs(displacement(a, mixed) - 0.5) < 1e-15
    assert abs(displacement(a, mixed * 1j) - displacement(a, mixed)) < 1e-15
    h = pt.diag(pt.tensor([0, 1], dtype=pt.cdouble))
    p = pt.nn.Parameter(mixed.clone())

    def amplitudes():
        return p / pt.linalg.vector_norm(p)

    original = p.detach().clone()
    rejected, _ = optimize([p], amplitudes, h, a, 0, 1,
                           ("test", 0.1, 0.0, False), budget=2)
    assert rejected["accepted"] == 0 and rejected["rejected"] == 1
    assert rejected["evaluations"] == 2 and rejected["backwards"] == 1
    assert pt.equal(p.detach(), original)
    exhausted, _ = optimize([p], amplitudes, h, a, 0, 1,
                            ("test", 0.1, 0.0, False), budget=20)
    assert exhausted["stop"] == "no_acceptable_trial"
    assert exhausted["rejected"] == MAX_TRIALS and pt.equal(p.detach(), original)
    fixed, _ = optimize([p], amplitudes, h, a, 0, 1,
                        ("test", 0.01, None, False), budget=3)
    assert fixed["accepted"] == 2 and fixed["rejected"] == 0
    assert fixed["evaluations"] == 3 and fixed["backwards"] == 2
    assert fixed["final_error_mHa"] < fixed["initial_error_mHa"]
    with pt.no_grad():
        p.copy_(original)
    bounded, _ = optimize([p], amplitudes, h, a, 0, 1,
                          ("test", 0.1, 0.001, True), budget=8)
    assert bounded["accepted"] > 0 and bounded["rejected"] > 0
    assert bounded["max_displacement"] <= 0.001
    assert bounded["max_energy_increase_mHa"] <= 1e-9
    print("state-control self-tests passed", flush=True)


def run():
    from anqs.base import HilbertSpace
    from anqs.base.qubit_grouping import QubitGroupingConfig
    from anqs.stochastic.ansatzes.anqs import ANQSConfig, LogAbsPhaseANQS
    from anqs.stochastic.maskers import LocallyDecomposableMasker
    from anqs.stochastic.symmetries import (
        ParticleNumberSymmetry,
        SpinHalfProjectionSymmetry,
    )

    pt.set_num_threads(1)
    self_test()
    rows = []
    for distance in (0.74, 3.0):
        mat, exact, hf = h2_matrix(distance)
        h = pt.tensor(mat, dtype=pt.cdouble)
        eigenvalues, eigenvectors = np.linalg.eigh(mat)
        ground = pt.tensor(eigenvectors[:, 0], dtype=pt.cdouble)
        gap = float(eigenvalues[1] - eigenvalues[0])
        assert abs(float(eigenvalues[0]) - exact) < 1e-10 and gap > 1e-8
        states = pt.tensor([[int(a == 0), int(b == 0), int(a == 1), int(b == 1)]
                            for a in range(2) for b in range(2)], dtype=pt.int64)
        assert pt.all(states.sum(dim=1) == 2)
        assert pt.all(states[:, ::2].sum(dim=1) == 1)
        for seed in range(500, 512):
            seed_initial = None
            # Rotate method order across seeds to reduce systematic timing bias.
            order = METHODS[seed % len(METHODS):] + METHODS[:seed % len(METHODS)]
            for method in order:
                with tempfile.TemporaryDirectory() as work:
                    hs = HilbertSpace(qubit_num=4, device=pt.device("cpu"),
                                      parent_dir=work, rng_seed=seed,
                                      popcount_mode="memory_efficient")
                    masker = LocallyDecomposableMasker(
                        hilbert_space=hs, symmetries=(
                            ParticleNumberSymmetry(hilbert_space=hs, particle_num=2),
                            SpinHalfProjectionSymmetry(hilbert_space=hs, spin=0),
                        ))
                    config = ANQSConfig(qubit_grouping_config=QubitGroupingConfig(qubit_per_qudit=1))
                    model = LogAbsPhaseANQS(hilbert_space=hs, masker=masker, config=config)
                    ids = hs.base_vec2base_idx(states)
                    assert pt.equal(hs.base_idx2base_vec(ids), states)
                    initial = model(ids).detach().clone()
                    if seed_initial is None:
                        seed_initial = initial.clone()
                    assert pt.equal(initial, seed_initial)
                    direct = pt.nn.Parameter(initial.clone())

                    def direct_normalized(direct=direct):
                        return direct / pt.linalg.vector_norm(direct)

                    pair = (
                        ("ANQS", model.parameters(), lambda model=model, ids=ids: model(ids)),
                        ("direct_CI", [direct], direct_normalized),
                    )
                    initial_states = []
                    for label, params, amplitudes in pair[::1 if seed % 2 else -1]:
                        row, initial_state = optimize(params, amplitudes, h, ground, exact, gap, method)
                        initial_states.append(initial_state)
                        row.update(distance_A=distance, seed=seed, representation=label,
                                   gap_Ha=gap, exact_FCI_Ha=exact, HF_Ha=hf)
                        rows.append(row)
                        print(json.dumps({"row": row}, allow_nan=False), flush=True)
                    assert displacement(*initial_states) < 1e-24
    assert len(rows) == 288
    assert len({(r["distance_A"], r["representation"], r["seed"], r["method"])
                for r in rows}) == 288
    for distance in (0.74, 3.0):
        for label in ("ANQS", "direct_CI"):
            for method, *_ in METHODS:
                group = [r for r in rows if (r["distance_A"], r["representation"], r["method"])
                         == (distance, label, method)]
                assert len(group) == 12
                summary = {
                    "distance_A": distance, "representation": label, "method": method,
                    "success": sum(r["final_error_mHa"] <= 1.6 for r in group),
                    "stopped": sum(r["stop"] == "no_acceptable_trial" for r in group),
                }
                for key in ("final_error_mHa", "final_fidelity", "seconds", "evaluations",
                            "accepted", "rejected", "backwards", "max_displacement"):
                    summary[key] = statistics.median(r[key] for r in group)
                for limit in TIMES:
                    points = [r["at_seconds"][str(limit)] for r in group]
                    available = [p for p in points if p is not None]
                    summary[f"at_{limit}s"] = {
                        "n": len(available), "success": sum(p[0] <= 1.6 for p in available),
                        "median_error_mHa": statistics.median(p[0] for p in available) if available else None,
                    }
                print(json.dumps({"summary": summary}, allow_nan=False), flush=True)


if __name__ == "__main__":
    run()
