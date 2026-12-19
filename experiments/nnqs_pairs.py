"""Issue #35. Select H4 checkpoint spans without ground-state access."""
import argparse
import itertools
import json
import sys
import tempfile
import time
from contextlib import redirect_stdout

import numpy as np
import torch as pt
from nnqs_chain import problem, train
from nnqs_cpu_pilot import chain_ansatz

SEEDS = range(800, 896)
SCAN_SEEDS = range(900, 964)
WIDTH = 4


def choices(x, h):
    """Return column indices and whether to conjugate the last column."""
    order = sorted(range(WIDTH), key=lambda k: np.vdot(x[:, k], h @ x[:, k]).real)
    best = order[0]

    def overlap(pair):
        i, j = pair
        return abs(np.vdot(x[:, i], x[:, j]))

    pair = min(itertools.combinations(range(WIDTH), 2), key=overlap)
    partner = min((k for k in range(WIDTH) if k != best),
                  key=lambda k: overlap((best, k)))
    flip = abs(np.dot(x[:, pair[0]], x[:, pair[1]])) < overlap(pair)
    return {
        "best": ([best], False),
        "first": ([0, 1], False),
        "energy": (order[:2], False),
        "overlap": (list(pair), False),
        "anchor": ([best, partner], False),
        "phase": (list(pair), bool(flip)),
        "self": ([best, best], True),
        "all": (list(range(WIDTH)), False),
    }


def ritz(x, h, indices, conjugate):
    basis = x[:, indices].copy()
    if conjugate:
        basis[:, -1] = basis[:, -1].conj()
    u, s, _ = np.linalg.svd(basis, full_matrices=False)
    q = u[:, s > s[0] * 1e-10]
    e, w = np.linalg.eigh(q.conj().T @ h @ q)
    psi = q @ w[:, 0]
    assert np.linalg.norm(q.conj().T @ (h @ psi - e[0] * psi)) < 1e-10
    assert e[0] <= np.min(np.diag(basis.conj().T @ h @ basis).real) + 1e-10
    return psi, q.shape[1]


def score(x, data, indices, conjugate):
    h, proj, ground, exact, _ = data
    psi, rank = ritz(x, h, indices, conjugate)
    assert abs(np.linalg.norm(psi) - 1) < 1e-10
    assert np.linalg.norm(proj @ psi - psi) < 1e-7
    error = 1000 * (np.vdot(psi, h @ psi).real - exact)
    assert error >= -1e-6
    return {"indices": indices, "conjugate": conjugate, "rank": rank, "mHa": float(error),
            "fidelity": float(abs(np.vdot(ground, psi))**2)}


def evaluate(records, tensors):
    h, proj, ground, exact, gaps = tensors
    data = (h.real.numpy(), proj.real.numpy(), ground.real.numpy(), exact, gaps)
    h, _, ground, _, _ = data
    x = np.column_stack([np.array(row["best_state"]) @ np.array([1, 1j]) for row in records])
    policies = choices(x, h)
    decision = warning(x, policies["best"][0][0])
    for i, row in enumerate(records):
        for v in (x[:, i], x[:, i].conj()):
            assert abs(np.vdot(v, h @ v).real - exact - row["best"]["mHa"] / 1000) < 1e-10
            assert abs(abs(np.vdot(ground, v))**2 - row["best"]["fidelity"]) < 1e-10
        row["self"] = score(x, data, [i, i], True)
    results = {k: score(x, data, *v) for k, v in policies.items()}
    for key in ("best", "first", "energy", "overlap", "anchor"):
        assert results["all"]["mHa"] <= results[key]["mHa"] + 1e-6
    return results, decision


def checkpoint(seed, states, tensors):
    pt.manual_seed(seed)
    np.random.seed(seed)
    with tempfile.TemporaryDirectory() as work:
        model, ids, initial = chain_ansatz(seed, states, work, 4)
        assert abs(float(initial.norm()) - 1) < 1e-8
        result = train(model.parameters(), lambda: model(ids), tensors, True, 0.001)
    result["seed"] = seed
    return result


def warning(x, winner):
    """Only ray geometry and the energy winner enter this pre-Ritz test."""
    minimum = float(min(abs(x[:, winner].conj() @ x)))
    return {"minimum_overlap": minimum, "policy": "anchor" if minimum < 0.98 else "energy"}


def run(spacing, output, seeds=SEEDS):
    pt.set_num_threads(1)
    states, tensors = problem(4, spacing)
    for start in seeds[::WIDTH]:
        records = [checkpoint(seed, states, tensors) for seed in range(start, start + WIDTH)]
        before = time.perf_counter()
        results, decision = evaluate(records, tensors)
        elapsed = time.perf_counter() - before
        block = {"spacing": spacing, "records": records, "results": results, "analysis_s": elapsed,
                 "hamiltonian_Ha": tensors[0].real.tolist()}
        block["warning"] = decision
        print(json.dumps(block, allow_nan=False), file=output, flush=True)
        print(f"spacing={spacing} block={start} complete", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("spacing", type=float)
    parser.add_argument("--scan", action="store_true")
    args = parser.parse_args()
    stream = sys.stdout
    with redirect_stdout(sys.stderr):
        run(args.spacing, stream, SCAN_SEEDS if args.scan else SEEDS)
