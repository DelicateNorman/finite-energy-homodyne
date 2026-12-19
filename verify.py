"""Finite examples, not a test for nonexistence in the form domain."""

from fractions import Fraction as F
from itertools import product
from math import factorial

import sympy as sp

x = sp.Symbol("x", real=True)


def need(condition, label):
    if not condition:
        raise ValueError(label)


def state(terms, angle=0):
    # (mode, amplitude, phase in units of pi). Exact inputs below only.
    v = {}
    for n, r, phase in terms:
        need(type(n) is int and n >= 0 and n not in v, "invalid mode")
        need(isinstance(phase, (int, F)), "phase")
        v[n] = r * sp.exp(sp.I * sp.pi * sp.Rational((phase - n * angle) % 2))
    return v


def inner(a, b):
    return sp.simplify(sum(sp.conjugate(v) * b.get(k, 0) for k, v in a.items()))


def density(v):
    h = sum(z * sp.hermite(n, x) / sp.sqrt(2**n * factorial(n)) for n, z in v.items())
    return sp.Poly(sp.expand(h * sp.conjugate(h)), x)


def check(f, g, angles, target):
    a, b = state(f), state(g)
    need(inner(a, a) == inner(b, b) == 1, "norm")
    need(inner(a, b) == 0, "orthogonality")
    for v in (a, b):
        need(inner(v, {k: (2 * k + 1) * c for k, c in v.items()}) == target, "energy")
    for angle in angles:
        need(isinstance(angle, (F, int)), "angle")
        d = density(state(f, angle)) - density(state(g, angle))
        need(all(sp.simplify(c) == 0 for c in d.all_coeffs()), "law")


def grid(m, base):
    h = 1 / sp.sqrt(2)

    def arm(sign):
        return [(0, h, 0), (m, h, m * base + F(sign, 2))]

    return arm(1), arm(-1), [base + F(j, m) for j in range(m)]


def lattice(lines, d, w):
    need(all(isinstance(z, (int, F)) for z in (*d, w)) and w > 0, "rational box")
    need(max(abs(z) / 2 for z in d) + w < F(1, 2), "seam")
    margins = []
    for a, b in lines:
        need(type(a) is type(b) is int and (a or b), "integer line")
        t = a * d[0] + b * d[1]
        gap = min(t % 1, (-t) % 1) - 2 * w * (abs(a) + abs(b))
        need(gap > 0, "arc overlap")
        margins.append(gap)
    return min(margins)


def reject(label, fn, *args):
    try:
        fn(*args)
    except ValueError as err:
        if str(err) == label:
            print("rejected:", label)
            return
        raise
    raise ArithmeticError("missed " + label)


if __name__ == "__main__":
    for m in (1, 2, 3, 4, 5, 8, 11, 17):
        for base in (0, F(3, 13)):
            check(*grid(m, base), m + 1)
        print("exact Hermite densities, two origins: m =", m, "E =", m + 1)
    lines = [(1, 0), (0, 1), (1, 2), (2, -3), (7, 1), (-2, 5)]
    M = len(lines)
    L = max(abs(a) + abs(b) for a, b in lines)
    w = F(1, 8 * M * L)
    d = max(
        product((F(n, 31) for n in range(-15, 16)), repeat=2),
        key=lambda p: min(
            abs((p[0] * a + p[1] * b + F(1, 2)) % 1 - F(1, 2)) for a, b in lines
        ),
    )
    print(
        "Zak squares: d =",
        d,
        "half-width",
        w,
        "min arc gap (turns)",
        lattice(lines, d, w),
    )
    f, g, angles = grid(3, 0)
    reject("norm", check, [(0, 1, 0), f[1]], g, angles, 4)
    reject("orthogonality", check, f, f, angles, 4)
    reject("energy", check, f, g, angles, 3)
    reject("law", check, f, g, angles + [F(1, 6)], 4)
    reject("law", check, *grid(3, F(1, 6))[:2], angles, 4)
    reject("arc overlap", lattice, lines, (F(0), F(1, 4)), w)
    reject("seam", lattice, lines, (F(1), F(1, 4)), w)
