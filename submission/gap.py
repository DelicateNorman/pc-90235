"""Rational lower bounds for the cost gap. No input files."""

from fractions import Fraction as F
from math import isqrt


def interval(t):
    d = 10**10
    a = isqrt(t.numerator * d * d // t.denominator)
    return F(a, d), F(a + 1, d)


def estimates(s):
    x, X = interval(2 * s)
    h, H = interval(1 + 2 * s)
    # asinh(x) = 2 atanh(x/(1+hypot(1,x))).
    w, W = x / (1 + H), X / (1 + h)
    assert 0 < w < W < 1

    def poly(t):
        return 2 * sum(t ** (2 * j + 1) / (2 * j + 1) for j in range(20))

    a, A = poly(w), poly(W) + 2 * W**41 / (41 * (1 - W * W))
    assert a > X / h
    return s - X * A + h - 1, 1 - A / x, 1 - a / X, (a - X / h) / X**3


def certify():
    def atan(z, n):
        return sum((-1) ** j * z ** (2 * j + 1) / (2 * j + 1) for j in range(n))

    pi0 = F("3.14159")
    assert 16 * atan(F(1, 5), 8) - 4 * atan(F(1, 239), 3) > pi0
    for m in range(3, 7):
        t = pi0**2 * (m - 1) / (3 * m * m)
        assert 3 * m * estimates(t)[0] > F(".502")
    print("Contact sizes 3 to 6: gap > 0.502")
    s = F(".822")
    assert pi0**2 / 12 > s
    g, q, Q, _ = estimates(s)
    assert g > F(".0792") and F(".167") < q < Q < F(".168")
    _, slope, _, curv = estimates(F("1.1"))
    b, e, f = F(".023"), F(".007"), F(22, 35)
    assert slope > F(".191") >= Q + b and curv > F(".1")
    assert b / 2 > e
    assert (b / 2 - e) * (F(".167") * (1 - f) - b - e * f) > (b / 2) ** 2
    floor = 6 * (F(".0792") + e * s - b * b / F(".4"))
    assert floor == F(".501789")
    print("Contact size 2: gap > 0.501789")


if __name__ == "__main__":
    certify()
