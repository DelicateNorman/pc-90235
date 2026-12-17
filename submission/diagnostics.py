"""Independent numerical cross-checks only. Not used to certify the proof."""

import numpy as np
from math import pi, asinh, sqrt

b = 0.18
choices = (0, -0.05, -0.1)


def radii(c, u, v):
    a = b * np.hypot(u, v)
    loss = b / np.sqrt(63) + 0.33 * v + np.sqrt(0.22) * a
    return 1 + c - loss - a * np.sqrt(0.135), 1 - c - loss - b * v * np.sqrt(0.084)


def envelope(u, v, P, Q, Pmax, Qmax):
    p = 1 / P
    q = 1 / Q
    lower = 1 / Pmax
    m = 1 / Qmax
    x = 3 * (
        b * b * p * (u * u / 9 + v * v / 13)
        + (1 + b) ** 2 * q * (u * u / 7 + v * v / 11)
    )
    y = (
        p
        * (
            (u * u + b * b / 3) / 5
            + v * v / 9
            + (u * b) ** 2 / 13
            + b * (2 + b) * v * v / 17
            + 2 * b * u * v / 13
        )
        + b * b * q * v * v / 7
    )
    y += b * u / np.sqrt(3) * np.maximum(abs(1 - 0.4 * p), abs(1 - 0.4 * lower))
    # Bound d2 by midpoint plus propagated reciprocal errors.
    f = (1 + b) / 7
    g = b / 13
    midpoint = (f * (q + m) + (g - 1 / 9) * (p + lower)) / 2
    error = (f * (q - m) + (g + 1 / 9) * (p - lower)) / 2
    near = np.hypot(abs(midpoint) + error, np.maximum(p / 9, q / 7))
    far = (1 + b) * (p / 13 + q / 11)
    z = np.maximum(near, far) * np.sqrt(3 * (u * u + v * v)) * b * v
    return x, y, z


def grid(n, delta):
    worst = 1
    count = 0
    for first in range(0, n, 64):
        a = np.arange(first, min(first + 64, n))[:, None] / n
        d = np.arange(n)[None, :] / n
        left = delta - 0.371 * a * a - 0.53 * d * d
        i, j = np.nonzero(left >= -1e-14)
        if not len(i):
            continue
        count += len(i)
        rem = left[i, j]
        s, t = a[i, 0], d[0, j]
        u, v = s + 1 / n, t + 1 / n
        best = np.full_like(u, -1.0)
        for c in choices:
            p, q = radii(c, u, v)
            x, y, z = envelope(u, v, p, q, *radii(c, s, t))
            # Small eigenvalue, not the determinant.
            L = 1 + b + c - x
            R = 1 - c - y
            h = np.sqrt(1 + delta - s * s - t * t) + z
            eig = (L + R) / 2 - np.hypot((L - R) / 2, h)
            other = (
                1
                - np.hypot(c, b / np.sqrt(15))
                - (1 + 1.9 * b) * np.sqrt(3 * np.maximum(rem, 0))
            )
            best = np.maximum(
                best, np.minimum(np.minimum(p, q), np.minimum(eig, other))
            )
        worst = min(worst, best.min())
    print(
        f"Grid {n}, delta {delta:.7f}, {count} active cells, worst eigenvalue test {worst:.7f}"
    )
    return worst


def matrix_trials():
    rng = np.random.default_rng(235)
    N = 12
    indices = np.array([0, -1] + list(range(1, N + 1)) + list(range(-N, -1)))
    D = np.diag(indices + 0.25)
    S = np.sign(D)
    R = (indices[:, None] + indices[None, :] == 0).astype(float)
    H = np.diag(abs(indices + 0.25) ** (-0.5))
    worst = 0
    trials = 0
    bad = 0
    for it in range(360):
        a = np.zeros(4 * N + 1, complex)
        a[0] = rng.normal()
        n = 2 + it % 10
        tail = rng.normal(size=n) + 1j * rng.normal(size=n)
        if it % 5 == 0:
            tail[:] = 0
            tail[it % 2] = 1j
        if it % 13 == 0:
            tail[:] = 0
            tail[-1] = 1
        size = rng.random() ** 0.4 if it else 0.0
        a[2 : n + 2] = (
            tail
            * size
            / np.sqrt(
                6 * (0.371 * abs(tail[0]) ** 2 + 0.53 * np.linalg.norm(tail[1:]) ** 2)
            )
        )
        a[1] = (-1) ** it * np.sqrt(7 / 6 - np.linalg.norm(a[2 : n + 2]) ** 2)
        a[-n - 1 :] = a[n + 1 : 0 : -1].conj()
        u = abs(a[2])
        v = np.linalg.norm(a[3 : n + 2])
        W = a[indices[:, None] - indices[None, :]] * np.sqrt(3) / 4
        for c in choices:
            trials += 1
            J = S + c * np.eye(2 * N + 1) + b * R
            M = H @ ((J @ D + D @ J) / 2 + 0.5j * (J @ W - W @ J)) @ H
            P, Q = radii(c, u, v)
            X, Y, Z = envelope(u, v, P, Q, P, Q)
            F = np.diag(np.r_[np.full(N, P), np.full(N - 1, Q)])
            assert np.linalg.eigvalsh(M[2:, 2:] - F)[0] > -1.0e-12
            B = -M[:2, 2:]
            p = np.arange(1, N + 1)
            q = np.arange(N, 1, -1)
            t = a.imag
            recon = np.array(
                [
                    np.r_[
                        -b * np.sqrt(3) * t[p] / np.sqrt(4 * p + 1),
                        np.sqrt(3) * (-1j * a[q] + b * t[q]) / np.sqrt(4 * q - 1),
                    ],
                    np.r_[
                        (
                            1j * a[p + 1].conj()
                            - b * t[p - 1]
                            - b * (p == 1) / np.sqrt(3)
                        )
                        / np.sqrt(4 * p + 1),
                        b * t[q + 1] / np.sqrt(4 * q - 1),
                    ],
                ]
            )
            LL = np.array(
                [[1 + c + b, 1j * a[1]], [-1j * a[1], 1 - c - b * t[2] / np.sqrt(3)]]
            )
            worst = max(worst, abs(M[:2, :2] - LL).max(), abs(B - recon).max())
            L = B @ np.linalg.solve(F, B.conj().T)
            assert (
                L[0, 0].real <= X + 1.0e-12
                and L[1, 1].real + b * t[2] / np.sqrt(3) <= Y + 1.0e-12
            )
            assert abs(L[0, 1]) <= Z + 1.0e-12
            # Omit the mode-reflection term from the prediction of one entry.
            if abs(B[1, 0] - 1j * a[2].conj() / np.sqrt(5)) > 0.01:
                bad += 1
    assert worst < 1.0e-12 and bad == trials
    print(
        f"{trials} matrix cases passed; maximum entry error < 1e-12; omitted term detected {bad} times"
    )


def gap():
    def g(s):
        x = sqrt(2 * s)
        return s - x * asinh(x) + sqrt(1 + x * x) - 1

    vals = [3 * m * g(pi * pi * (m - 1) / (3 * m * m)) for m in range(3, 7)]
    print("Jensen at sizes 3 to 6:", *(round(h, 7) for h in vals))
    assert min(vals) > 0.502
    # Check both extremal slopes with the convex conjugate and bisection.
    q = 1 - asinh(sqrt(2 * 0.822)) / sqrt(2 * 0.822)
    for w in np.linspace(-0.023, 0.023, 101):
        lower, r = 0.0, 3.0
        for _ in range(60):
            t = (lower + r) / 2
            if 1 - asinh(t) / t > q + w:
                r = t
            else:
                lower = t
        s = t * t / 2
        assert g(s) - g(0.822) - (q + w) * (s - 0.822) + 5 * w * w >= -1.0e-12
    print("101 tangent minima passed")


if __name__ == "__main__":
    matrix_trials()
    gap()
    assert grid(1000, 1 / 6) > 0
    assert grid(1000, 0.19) < 0
