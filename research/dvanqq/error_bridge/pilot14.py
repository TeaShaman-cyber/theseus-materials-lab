"""Pilot 14 exact-rational numerical screen, transferred from Math Lab #241.
Not a native BLAS/compiler or physical certificate.
"""

import operator
from fractions import Fraction as Q

g = {
    10: ("mul", 2, 4),
    11: ("mul", 3, 5),
    12: ("mul", 2, 5),
    13: ("mul", 3, 4),
    14: ("sub", 10, 11),
    15: ("add", 12, 13),
    16: ("mul", 14, 8),
    17: ("mul", 15, 9),
    18: ("mul", 14, 9),
    19: ("mul", 15, 8),
    20: ("sub", 16, 17),
    21: ("add", 18, 19),
    22: ("mul", 6, 8),
    23: ("mul", 7, 9),
    24: ("mul", 6, 9),
    25: ("mul", 7, 8),
    26: ("sub", 22, 23),
    27: ("add", 24, 25),
    28: ("add", 0, 20),
    29: ("add", 1, 21),
    30: ("add", 28, 26),
    31: ("add", 29, 27),
    32: ("add", 6, 14),
    33: ("add", 7, 15),
    34: ("mul", 32, 8),
    35: ("mul", 33, 9),
    36: ("mul", 32, 9),
    37: ("mul", 33, 8),
    38: ("sub", 34, 35),
    39: ("add", 36, 37),
    40: ("add", 0, 38),
    41: ("add", 1, 39),
}
u = Q(1, 2**53)
eta = Q(1, 2**1075)
M = Q((2**53 - 1) * 2**971)


def cap(a):
    return abs(a[0]) + a[1]


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def times(a, b):
    x, r = a
    y, s = b
    return x * y, abs(x) * s + abs(y) * r + r * s


def scale(a, b):
    return a[0] * b, a[1] * abs(b)


def forward(boxes):
    I = []
    F = []
    beta = []
    parents = []
    rad = []
    for i in range(42):
        if i < 10:
            A = P = boxes[i]
            ps = []
            h = eta
        else:
            op, j, k = g[i]
            if op == "mul":
                A = times(I[j], I[k])
                P = times(F[j], F[k])
                ps = [
                    (j, scale(plus(I[k], F[k]), Q(1, 2))),
                    (k, scale(plus(I[j], F[j]), Q(1, 2))),
                ]
                h = eta
            else:
                s = 1 if op == "add" else -1
                A = plus(I[j], scale(I[k], s))
                P = plus(F[j], scale(F[k], s))
                ps = [(j, (Q(1), Q(0))), (k, (Q(s), Q(0)))]
                h = 0
        if cap(P) > M:
            return None
        b = u * cap(P) + h
        I.append(A)
        F.append((P[0], P[1] + b))
        beta.append(b)
        parents.append(ps)
        rad.append(b + sum(cap(c) * rad[j] for j, c in ps))
    return parents, beta, rad


def cert(state, l, r):
    ps, beta, rad = state
    w = {l: (Q(1), Q(0)), r: (Q(-1), Q(0))}
    B = Q(0)
    for i in reversed(range(42)):
        c = w.pop(i, (Q(0), Q(0)))
        B += cap(c) * beta[i]
        for j, a in ps[i]:
            w[j] = plus(w.get(j, (Q(0), Q(0))), times(c, a))
    C = rad[l] + rad[r]
    assert not w and 0 <= B <= C
    return B, C


ops = {"add": operator.add, "sub": operator.sub, "mul": operator.mul}


def evalg(q, rounded):
    v = [float(x) for x in q] if rounded else list(q)
    for i in range(10, 42):
        op, j, k = g[i]
        v.append(ops[op](v[j], v[k]))
    return v
