"""Independent normalization and endpoint diagnostics. Run without -O."""

from math import exp, log, sqrt

import mpmath as m
from scipy.integrate import quad
from scipy.special import jv, jvp

m.mp.dps = 45
a = m.mpf(2) / 3
c = 3 / (2 * (6 * m.pi) ** (m.mpf(4) / 3))
P = 3 / (8 * m.sqrt(m.pi))


def coefficients():
    # Compactify the singular endpoint with a cubic substitution.
    def f(u, power):
        x = u**3 / 2
        w = 6 * c * (x ** (-1 / m.mpf(3)) + (1 - x) ** (-1 / m.mpf(3)) - 1)
        z = m.log(2 * a * P / w) / a
        return 3 * u**2 * (w * (z + 1 / a) if power else z)

    width, power = [m.quad(lambda u, j=j: f(u, j), [0, 1]) for j in (0, 1)]
    edge = m.log(a * P / (6 * c * m.sqrt(2))) / a - m.mpf(".5")
    # Independent calculation in the physical fraction, without substitution.
    for j, target in enumerate([width, power, edge]):

        def g(x, j=j):
            w = (
                6
                * float(c)
                * (x ** (-1 / 3) + ((1 - x) ** (-1 / 3) - 1 if j != 2 else 0))
            )
            z = 1.5 * log((2 if j != 2 else 1 / sqrt(2)) * float(P) * 2 / (3 * w))
            return z if j != 1 else w * (z + 1.5)

        check = quad(g, 0.0, 1.0, points=[0.5], epsabs=1e-10, epsrel=1e-10)[0]
        assert abs(check - float(target)) < 1e-8
        print(("width", "power", "edge")[j], m.nstr(target, 20))
    return width, power, edge


def spectral(N, s):
    # Original Bessel formula. Integrate with an endpoint-scaled variable.
    gamma = N ** (1 / 3)
    beta = sqrt(1 - gamma**-2)
    n = N * s
    scale = 2 * n / (gamma * beta)
    val = (
        quad(
            lambda u: jv(2 * n, 2 * n * (beta - u / scale)),
            0,
            min(65, beta * scale),
            epsabs=1e-34,
            epsrel=1e-9,
        )[0]
        / scale
    )
    first = 3 * n * jvp(2 * n, 2 * n * beta) / (beta * gamma**4)
    second = 3 * n * n * val / (beta**3 * gamma**6)
    alpha = 2 * N * (float(m.atanh(1 / gamma)) - 1 / gamma)
    return second / first, N * (first - second) / (2 * sqrt(s) * exp(-alpha * s))


def convolution(q):
    # Independently integrate the triangular convolution and check its sum.
    alpha = 2 / 3

    def h(s):
        return quad(
            lambda y: (q - abs(y)) * exp(-alpha * abs(s - y)),
            -q,
            q,
            points=[0.0, min(q, s)],
            epsabs=1e-14,
        )[0]

    hq = h(q)
    assert abs(hq - (1 - exp(-alpha * q)) ** 2 / alpha**2) < 1e-10
    assert (
        abs(h(0) / hq - (2 * q / alpha - 2 * (1 - exp(-alpha * q)) / alpha**2) / hq)
        < 1e-10
    )
    assert abs(2 * q * q / alpha - q * (h(0) + 2 * hq / (1 - exp(-alpha * q)))) < 1e-10
    for i in range(101):
        s = q * i / 50
        assert h(s) <= hq * exp(alpha * (q - s)) + 1e-10


if __name__ == "__main__":
    coefficients()
    for n in [4096, 32768]:
        for s in [4, 16, 64]:
            r, t = spectral(n, s)
            print(n, s, f"subtraction={r:.7f} spectral={t:.7f}")
            if s == 64:
                assert abs(r - 0.5) < 0.02 and abs(t - float(P)) < 0.008
    for q in [0.7, 2.0, 4.125, 16.0, 31.0]:
        convolution(q)
    print("Five convolutions and 505 envelope checks passed")
