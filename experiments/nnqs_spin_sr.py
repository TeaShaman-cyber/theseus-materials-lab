"""Issue #35. Exact H2 spin separation and damped natural gradient on CPU."""
import json
import sys
import tempfile
import time
from contextlib import redirect_stdout
from itertools import product

import numpy as np
import torch as pt
from nnqs_cpu_pilot import h2_ansatz, h2_problem
from pyscf.fci import spin_op

RIDGE = 1e-4
TAU = 0.5
STEPS = 37
SEEDS = range(600, 612)


def spin_reference(h):
    """Two electrons, one alpha and one beta, in two spatial orbitals."""
    basis = np.eye(4).reshape(4, 2, 2)
    s2 = np.column_stack([
        spin_op.contract_ss(v.copy(), 2, (1, 1)).reshape(4) for v in basis
    ])
    identity = pt.eye(4, dtype=h.dtype)
    singlet = (identity + identity[[0, 2, 1, 3]]) / 2
    pt.testing.assert_close(identity - singlet, pt.tensor(s2, dtype=h.dtype) / 2)
    pt.testing.assert_close(singlet @ singlet, singlet)
    pt.testing.assert_close(singlet @ h, h @ singlet, atol=1e-11, rtol=0)
    levels, vectors = pt.linalg.eigh(h)
    pt.testing.assert_close(singlet @ vectors[:, 0], vectors[:, 0])
    pt.testing.assert_close(singlet @ vectors[:, 1], pt.zeros_like(vectors[:, 1]),
                            atol=1e-9, rtol=0)
    return singlet, levels, vectors


def real_flat(x):
    return (pt.view_as_real(x.resolve_conj()) if x.is_complex() else x).reshape(-1)


def direction(psi, h, params):
    # Differentiate at the current ray with the projector held fixed.
    unit = psi.detach()
    tangent = psi - unit * pt.vdot(unit, psi)
    outputs = real_flat(tangent)
    rows = []
    for i, scalar in enumerate(outputs):
        gradients = pt.autograd.grad(scalar, params, retain_graph=i + 1 < len(outputs))
        rows.append(pt.cat([real_flat(g) for g in gradients]))
    jac = pt.stack(rows)
    residual = h @ unit - pt.vdot(unit, h @ unit).real * unit
    rhs = real_flat(residual)
    kernel = jac @ jac.T + RIDGE * pt.eye(len(outputs), dtype=jac.dtype)
    return jac.T @ pt.linalg.solve(kernel, rhs)


@pt.no_grad()
def apply_direction(params, step):
    offset = 0
    assert pt.isfinite(step).all()
    for p in params:
        target = pt.view_as_real(p) if p.is_complex() else p
        n = target.numel()
        target.add_(step[offset:offset+n].reshape_as(target), alpha=-TAU)
        offset += n
    assert offset == step.numel()


def unit_state(raw, projector):
    x = raw if projector is None else projector @ raw
    norm = pt.linalg.vector_norm(x)
    assert float(norm.detach()) > 1e-12
    return x / norm


def check_direction(h, projector):
    raw = pt.tensor([1+2j, 2-1j, 3+1j, -1j], dtype=pt.cdouble)
    raw = raw / raw.norm()
    for phase in (1, 1j):
        p = pt.nn.Parameter(raw * phase)
        unit = unit_state(p, None)
        step = direction(unit, h, [p])
        x = unit.detach()
        r = h @ x - x * pt.vdot(x, h @ x).real
        pt.testing.assert_close(step, real_flat(r) / (1 + RIDGE), atol=1e-9, rtol=1e-8)
        apply_direction([p], step)
        pt.testing.assert_close(p.detach(), x - TAU * r / (1 + RIDGE))
    p = pt.nn.Parameter(pt.view_as_real(raw).clone())
    x = unit_state(pt.view_as_complex(p), projector)
    step = direction(x, h, [p])
    projected = projector @ raw
    r = h @ x.detach() - pt.vdot(x.detach(), h @ x.detach()).real * x.detach()
    scale = projected.norm()
    pt.testing.assert_close(step, real_flat(r) * scale / (1 + RIDGE * scale**2),
                            atol=1e-9, rtol=1e-8)


def measures(psi, energy, reference, restricted):
    singlet, levels, vectors = reference
    state = psi.detach()
    weights = (vectors.mH @ state).abs().square()
    triplet = float((state - singlet @ state).abs().square().sum())
    error = 1000 * (float(energy.detach()) - float(levels[0]))
    assert abs(float(weights.sum()) - 1) < 1e-9
    assert abs(triplet - float(weights[1])) < 1e-8
    assert abs(error - 1000 * float(weights @ (levels - levels[0]))) < 1e-7
    assert error >= -1e-7 and (not restricted or triplet < 1e-15)
    return [error, float(weights[0]), triplet, float(weights[2:].sum())]


def optimize(amplitudes, params, h, reference, restricted, method, lr):
    params = [p for p in params if p.requires_grad]
    projector = reference[0] if restricted else None
    adam = pt.optim.Adam(params, lr=lr) if method == "adam" else None
    count = STEPS * (8 if adam else 1)
    result = {"updates": count, "sweeps": count if adam else 8 * count,
              "half_second": None, "one_second": None}
    start = time.perf_counter()
    for i in range(count + 1):
        psi = unit_state(amplitudes(), projector)
        energy = pt.vdot(psi, h @ psi).real
        metrics = measures(psi, energy, reference, restricted)
        elapsed = time.perf_counter() - start
        if i == 0:
            result["initial"] = metrics
        if i == STEPS:
            result["step37"] = metrics
        if elapsed <= 0.5:
            result["half_second"] = metrics
        if elapsed <= 1:
            result["one_second"] = metrics
        if i == count:
            break
        if adam:
            adam.zero_grad()
            energy.backward()
            adam.step()
        else:
            apply_direction(params, direction(psi, h, params))
    result.update(final=metrics, seconds=elapsed)
    return result


def generate(distance, seed, h, reference, states):
    with tempfile.TemporaryDirectory() as work:
        model, ids, initial = h2_ansatz(seed, states, work)
        start = {k: v.detach().clone() for k, v in model.state_dict().items()}
        jobs = list(product(("direct", "ANQS"), (False, True), ("adam", "sr")))
        offset = (seed - SEEDS.start) % len(jobs)
        for rep, restricted, method in jobs[offset:] + jobs[:offset]:
            if rep == "ANQS":
                model.load_state_dict(start)
                assert pt.equal(model(ids).detach(), initial)
                params = model.parameters()

                def amplitudes():
                    return model(ids)
            else:
                direct = pt.nn.Parameter(initial.clone())
                params = [direct]

                def amplitudes(direct=direct):
                    return direct
            result = optimize(amplitudes, params, h, reference, restricted, method,
                              0.001 if rep == "ANQS" else 0.01)
            result.update(distance=distance, seed=seed, rep=rep, singlet=restricted,
                          method=method, gaps_mHa=((reference[1] - reference[1][0]) * 1000).tolist())
            yield result


def run(output):
    pt.set_num_threads(1)
    for distance in (0.74, 3.0):
        h, ground, exact, _, _, states = h2_problem(distance)
        reference = spin_reference(h)
        assert abs(float(reference[1][0]) - exact) < 1e-10
        assert abs(float(pt.vdot(ground, reference[2][:, 0]).abs()) - 1) < 1e-10
        check_direction(h, reference[0])
        for seed in SEEDS:
            group = list(generate(distance, seed, h, reference, states))
            assert len(group) == 8
            for restricted in (False, True):
                subset = [r["initial"] for r in group if r["singlet"] == restricted]
                assert len(subset) == 4 and np.allclose(subset, subset[0], atol=1e-9, rtol=0)
            for record in group:
                print(json.dumps(record, allow_nan=False), file=output, flush=True)


if __name__ == "__main__":
    stream = sys.stdout
    with redirect_stdout(sys.stderr):
        run(stream)
