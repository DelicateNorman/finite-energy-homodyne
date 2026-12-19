"""Independent symbolic Weyl integral and direct coherent-state quadratures."""

from math import factorial

import numpy as np
import sympy as sp
from scipy.integrate import quad_vec

s, x, y = sp.symbols("s x y", real=True)
i = sp.I


def need(condition, label):
    if not condition:
        raise ArithmeticError(label)


def wave(v, z):
    return sum(
        c * sp.hermite(n, z) / sp.sqrt(2**n * factorial(n)) for n, c in v.items()
    )


def kernel(v):
    return wave(v, s + y / 2) * sp.conjugate(wave(v, s - y / 2))


def symbol(f, g):
    # Omit exp[-(x^2+y^2)/4]. Insert moments of exp(-s^2+ixs)/sqrt(pi).
    k = sp.Poly(kernel(f) - kernel(g), s)
    moments = [sp.Integer(1)]
    for _ in range(k.degree()):
        p = moments[-1]
        moments.append(sp.expand((sp.diff(p, x) - x * p / 2) / i))
    return sp.expand(sum(c * moments[n] for (n,), c in k.terms()))


def integral(p):
    total = 0
    for (a, b), c in sp.Poly(sp.expand(p * sp.conjugate(p)), x, y).terms():
        if a % 2 == b % 2 == 0:
            total += c * sp.factorial2(a - 1) * sp.factorial2(b - 1)
    return sp.simplify(total)


def inspect(f, g):
    p = symbol(f, g)
    norm = integral(p)
    kinetic = sum(integral(sp.diff(p, z) - p * z / 2) for z in (x, y))
    trap = sum(integral(p * z / 2) for z in (x, y))
    target = sum(
        (2 * n + 1) * c * sp.conjugate(c) for v in (f, g) for n, c in v.items()
    )
    need(norm == 2 and sp.simplify(kinetic + trap - target) == 0, "Plancherel")
    print("symbol norm squared", norm, "kinetic", kinetic, "trap", trap, "sum", target)
    return p


a = 1 / sp.sqrt(2)
for m in range(1, 6):
    p = inspect({0: a, m: i * a}, {0: a, m: -i * a})
    angular = sp.im(sp.expand((x + i * y) ** m))
    need(sp.cancel(p / angular).is_constant() is True, "angular profile")
inspect({0: a, 2: i * a}, {0: sp.Rational(1, 2), 2: -i / 2, 1: a})


# Integrate positions and derivatives, including interference, without the
# characteristic-function transform. Diagnostic only.
def gaussian_pair(radius, theta):
    q = radius * np.cos(theta)
    p = radius * np.sin(theta)
    b = np.exp(-(radius**2))

    def read(t):
        v = np.pi ** (-0.25) * np.exp(-0.5 * (t - q) ** 2 + 1j * p * (t - q / 2))
        w = np.pi ** (-0.25) * np.exp(-0.5 * (t + q) ** 2 - 1j * p * (t + q / 2))

        def mix(u, z):
            e = (u + z) / np.sqrt(2 + 2 * b)
            o = (u - z) / np.sqrt(2 - 2 * b)
            return (e + 1j * o) / np.sqrt(2), (e - 1j * o) / np.sqrt(2)

        f, g = mix(v, w)
        df, dg = mix((q - t + 1j * p) * v, (-q - t - 1j * p) * w)
        return np.array(
            [
                abs(f) ** 2,
                abs(g) ** 2,
                f.conjugate() * g,
                abs(df) ** 2 + abs(t * f) ** 2,
                abs(dg) ** 2 + abs(t * g) ** 2,
                abs(abs(f) ** 2 - abs(g) ** 2),
            ]
        )

    data, err = quad_vec(read, -16.0, 16.0, epsabs=1e-10, epsrel=1e-10, limit=4000)
    energy = 1 + radius**2 / np.tanh(radius**2)
    bound = 2 * np.exp(-q * q) / np.sqrt(1 - b * b)
    need(
        err < 1e-7 and np.max(abs(data[:-1] - [1, 1, 0, energy, energy])) < 1e-9,
        "quadrature",
    )
    need(data[-1].real <= bound + 1e-10, "overlap")
    print(
        "s %.2f angle %.2f E %.8f L1 %.9f <= %.9f"
        % (radius, theta, data[3].real, data[5].real, bound)
    )


for radius in (0.13, 1.5, 4.0):
    for theta in (0.2, 1.0):
        gaussian_pair(radius, theta)
