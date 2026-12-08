"""Pilot 18 numerical screen, not an accepted executable selector theorem."""

from fractions import Fraction as Q

from pilot14 import M, cap, eta, ops, plus, scale, times, u


def half(q):
    assert q >= 0
    if not q:
        return eta
    k = q.numerator.bit_length() - q.denominator.bit_length()
    if q < Q(2) ** k:
        k -= 1
    assert Q(2) ** k <= q < Q(2) ** (k + 1)
    return Q(2) ** max(k - 53, -1075)


def operation(g, i, V, boxes):
    if i < len(boxes):
        return boxes[i]
    op, j, k = g[i]
    return (
        times(V[j], V[k])
        if op == "mul"
        else plus(V[j], scale(V[k], 1 if op == "add" else -1))
    )


def eval_case(g, boxes, roots):
    n = len(boxes) + len(g)
    m = len(boxes)
    I = []
    F = []
    P0 = []
    old = []
    exact = []
    ps = []
    for i in range(n):
        A = operation(g, i, I, boxes)
        P = operation(g, i, F, boxes)
        assert A[0] == P[0] and A[1] <= P[1] and cap(P) <= M
        b = u * cap(P) + (eta if i < m or g[i][0] == "mul" else 0)
        e = min(b, abs(Q(float(A[0])) - A[0])) if i < m and A[1] == 0 else b
        I.append(A)
        P0.append(P)
        old.append(b)
        exact.append(e)
        F.append((P[0], P[1] + b))
        if i < m:
            ps.append([])
        else:
            op, j, k = g[i]
            ps.append(
                [
                    (j, scale(plus(I[k], F[k]), Q(1, 2))),
                    (k, scale(plus(I[j], F[j]), Q(1, 2))),
                ]
                if op == "mul"
                else [(j, (Q(1), Q(0))), (k, (Q(1 if op == "add" else -1), Q(0)))]
            )
    fixed = [min(exact[i], half(cap(P0[i]))) for i in range(n)]
    # Only half-ULP is dynamically refined. Old mixed bound and coefficient balls
    # are kept fixed. If the ideal cap and old pre-cap have identical half-ULP,
    # any nested dynamic pre-cap must give the same half-ULP.
    targets = {
        i
        for i in range(m, n)
        if half(cap(I[i])) != half(cap(P0[i]))
        and fixed[i] > min(exact[i], half(cap(I[i])))
    }
    closure = set(targets)
    for i in reversed(range(m, n)):
        if i in closure:
            closure.update(g[i][1:])

    def sweep(selected):
        V = {}
        b = fixed.copy()
        for i in sorted(selected):
            P = operation(g, i, V, boxes)
            assert P[0] == I[i][0] == P0[i][0] and I[i][1] <= P[1] <= P0[i][1]
            b[i] = min(exact[i], half(cap(P)))
            V[i] = (P[0], P[1] + b[i])
        return b

    d = sweep(set(range(n)))
    a = sweep(closure)
    assert a == d and all(x <= y for x, y in zip(a, fixed))

    def B(beta):
        w = {}
        for i, x in roots:
            w[i] = plus(w.get(i, (Q(0), Q(0))), (Q(x), Q(0)))
        out = Q(0)
        for i in reversed(range(n)):
            c = w.pop(i, (Q(0), Q(0)))
            out += cap(c) * beta[i]
            for j, h in ps[i]:
                w[j] = plus(w.get(j, (Q(0), Q(0))), times(c, h))
        assert not w
        return out

    return fixed, a, B(fixed), B(a), len(targets), len(closure - set(range(m))), n - m


def verify(g, x, roots, B):
    v = [float(y) for y in x]
    q = list(x)
    for i, (op, j, k) in sorted(g.items()):
        v.append(ops[op](v[j], v[k]))
        q.append(ops[op](q[j], q[k]))
    e = abs(sum(w * (Q(v[i]) - q[i]) for i, w in roots))
    assert e <= B
