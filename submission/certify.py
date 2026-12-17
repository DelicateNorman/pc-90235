"""Exact checks for a uniform coercivity estimate, PC-90235. Standard library."""

from fractions import Fraction as F
from math import isqrt


def kernels():
    # Squared Hilbert-Schmidt weights for a fixed sum of indices.
    for a, b, limit in (
        (1, 3, 1),
        (5, 5, F(135, 1000)),
        (7, 7, F(84, 1000)),
        (5, 7, F(1089, 10000)),
        (3, 3, F(1, 3)),
    ):
        # Full sign block uses positive offsets 1 and 3.
        vals = []
        for k in range(12):
            v = sum(F(3, (4 * i + a) * (4 * (k - i) + b)) for i in range(k + 1))
            vals.append(v)
        assert max(vals) <= limit
        assert vals[-1] < vals[-2]
        if a == 1:
            assert vals[1] == F(22, 35) and vals[2] < F(47, 100)
            assert vals[0] > vals[1] > vals[2] > vals[3]
    for low, k, limit in ((1, 1, F(39, 100)), (1, 2, F(29, 100)), (2, 2, F(22, 100))):
        v = sum(F(3, (4 * i + 1) * (4 * (i + k) - 1)) for i in range(1, 65))
        v += sum(F(3, (4 * i - 1) * (4 * (i + k) + 1)) for i in range(low, 65))
        assert v + F(2, 5 * 64) < limit
    assert F(135, 1000) + F(1, 3) + 2 * F(29, 100) < F(105, 100)
    assert (F(19, 10) - F(8, 5) / F(19, 10)) ** 2 > F(105, 100)
    print("Five convolution and three difference bounds: passed")


def root(x):
    # Outward rational square root for nonnegative fractions.
    scale = 10**8
    return F(isqrt(x.numerator * scale**2 // x.denominator) + 1, scale)


beta = F(9, 50)
delta = F(1, 6)
r3 = root(F(3))
b0 = beta * root(F(1, 63))
b1 = beta * root(F(22, 100))
b2 = beta * root(F(135, 1000))
b3 = beta * root(F(84, 1000))
b4 = beta * root(F(1, 3))


def high(c, u, v):
    z = root(u * u + v * v)
    t = b0 + F(33, 100) * v + b1 * z
    return 1 + c - b2 * z - t, 1 - c - b3 * v - t


def check(c, lower, m, u, v, rho):
    if root(c * c + beta**2 / 15) + (1 + F(19, 10) * beta) * root(3 * rho) >= 1:
        return False
    P, Q = high(c, u, v)
    if min(P, Q) <= 0:
        return False
    # At the lower corner compensate all square-root rounding errors.
    d = F(1, 10**6)
    P0, Q0 = (x + d for x in high(c, lower, m))
    a = u * u
    b = v * v
    X = (beta**2 / (3 * P) + 3 * (1 + beta) ** 2 / (7 * Q)) * a
    X += (3 * beta**2 / (13 * P) + 3 * (1 + beta) ** 2 / (11 * Q)) * b
    Y = beta**2 / (15 * P) + b4 * u * max(abs(1 - F(2, 5) / w) for w in (P, P0))
    Y += (F(1, 5) + beta**2 / 13) * a / P
    Y += (
        (F(1, 9) + (beta**2 + 2 * beta) / 17) / P + beta**2 / (7 * Q)
    ) * b + 2 * beta * u * v / (13 * P)
    lo = (1 + beta) / (7 * Q0) + beta / (13 * P0) - 1 / (9 * P)
    hi = (1 + beta) / (7 * Q) + beta / (13 * P) - 1 / (9 * P0)
    z2 = root(max(lo * lo, hi * hi) + max(1 / (9 * P), 1 / (7 * Q)) ** 2)
    z3 = (1 + beta) * (1 / (13 * P) + 1 / (11 * Q))
    Z = r3 * beta * max(z2, z3) * v * root(a + b)
    A = 1 + beta + c - X
    B = 1 - c - Y
    return (
        A > 0 and B > 0 and A * B > (root(1 + delta - lower * lower - m * m) + Z) ** 2
    )


def visit(lower, m, size, k=0):
    rho = delta - F(371, 1000) * lower * lower - F(53, 100) * m * m
    if rho < 0:
        return (1, k)
    u, v = lower + size, m + size
    for c in (F(-1, 10), F(-1, 20), F(0)):
        if check(c, lower, m, u, v, rho):
            return (1, k)
    if k >= 16:
        raise ArithmeticError(("Not certified", lower, m, size))
    results = [
        visit(lower + i * size / 2, m + j * size / 2, size / 2, k + 1)
        for i in range(2)
        for j in range(2)
    ]
    return sum(r[0] for r in results), max(r[1] for r in results)


if __name__ == "__main__":
    kernels()
    print("Cover leaves and maximum depth:", visit(F(0), F(0), F(1)))
