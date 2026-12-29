"""Checks on finite blocks, including integer phase jumps and repeated labels."""

import math
from cmath import exp, phase
from random import Random

rng = Random(91309)
pi = math.pi


def shortest(z, w):
    return phase(w * z.conjugate()) / (2 * pi)


def lift(points, q):
    n = len(points)
    f = [exp(2j * pi * q * x) for x in points]
    for i in range(n - 1):
        d = q * (points[i + 1] - points[i])
        if d <= 0.5 or d >= 1.4:
            raise ValueError("adjacent distance")
    means = {
        (i, j): sum(f[i : j + 1]) / (j - i + 1) for j in range(n) for i in range(j + 1)
    }
    if min(map(abs, means.values())) < 0.95:
        raise ValueError("small interval mean")
    # Independently use the two paths from either singleton to the common interval.
    for i in range(n):
        x = 0.0
        for j in range(i + 1, n):
            x += shortest(means[i, j - 1], means[i, j])
            y = sum(shortest(means[t, j], means[t + 1, j]) for t in range(i, j))
            if abs(x + y - q * (points[j] - points[i]) + (j - i)) > 1e-9:
                raise ValueError("lift")
    return n * (n - 1) // 2


def variance(m, q, s):
    # Integrate over an offset numerically, then compare with the closed expression.
    phi = 2j * pi * s / q
    vec = [exp(phi * j) for j in range(m)]
    z = sum(vec)
    samples = [z * exp(phi * ((r + 0.5) / 4096)) for r in range(4096)]
    avg = sum(samples) / len(samples)
    v = sum(abs(w - avg) ** 2 for w in samples) / len(samples)
    sinc = math.sin(phi.imag / 2) / (phi.imag / 2) if s else 1
    correct = abs(z) ** 2 * (1 - sinc**2)
    assert abs(correct - v) < 2e-6 * (1 + abs(z) ** 2)


if __name__ == "__main__":
    count = 0
    for n in [3, 8, 17, 41, 64]:
        for q in [1.0, 2.73, 8.0, 15.31]:
            for trial in range(5):
                base = [(j + rng.uniform(-0.03, 0.03)) / q for j in range(n)]
                count += lift(base, q)
            for s in [0.0, q / 3, q, q + 1 / n, q * 2.17]:
                variance(n, q, s)
    print(count, "lifted pairs on 100 perturbed blocks and 100 grid variance tests")
    mutations = [[j + shift * (j >= 8) for j in range(16)] for shift in [-1, 1, 2]]
    mutations.append([j * 1.125 for j in range(16)])
    for v in mutations:
        try:
            lift(v, 1)
        except ValueError:
            continue
        raise AssertionError("invalid block accepted")
    print("Rejected a repeated site, two integer jumps and a slowly rotating block")
