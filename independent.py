"""Numerical illustration of a fixed point, then separate quadrature on the apparent disk."""

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre

m0 = 1 / 3
a0 = 0.75
A2 = a0 * (m0 + (1 - m0) * a0)


def shear(m):
    return 2 * A2 / (np.sqrt(m * m + 4 * (1 - m) * A2) + m)


def D(m):
    return 2 * A2 / (3 * np.sqrt(shear(m)))


def wave(t, n):
    th = 2 * np.arcsin(np.sqrt(t))
    return (
        t**1.5
        * (1 - t) ** 2.5
        * (np.sinc(n * th / (2 * np.pi)) / np.sinc(th / (2 * np.pi))) ** 8
        * np.cos((5 * n + 1) * th)
    )


def forward(t, q, m, nodes):
    c = np.sqrt(1 - m)
    k = m / (1 - m)
    U = q(t)
    local = c * U + 2 * c * c / 3 * U**1.5
    # s=S(t)sin^2(theta) regularizes both ends of the support of F.
    xi, w = roots_legendre(nodes)
    theta = np.pi * (xi + 1) / 4
    p = t[1:]
    S = p * k / (k + shear(m))
    for _ in range(8):
        Q = q(S)
        H = (1 - S) * Q / (1 - Q)
        Hp = ((1 - S) * q(S, 1) / (1 - Q) - Q) / (1 - Q)
        S -= (k * (S - p) + H) / (k + Hp)
    s = S[:, None] * np.sin(theta) ** 2
    Q = q(s)
    u = np.sqrt(np.maximum(0, k * (p[:, None] - s) * (1 - Q) / ((1 - s) * Q) - 1))
    n0 = (c / 2) * S * ((q(s, 1) * (u - np.arctan(u)) * np.sin(2 * theta)) @ w)
    v = (xi + 1) / 2
    s = p[:, None] * v**2
    Q = q(s)
    n1 = (
        m
        / 2
        * p
        * ((v * q(s, 1) * (1 - Q) / ((1 - s) * np.sqrt(Q)) * (p[:, None] - s)) @ w)
    )
    return local, np.r_[0, n0 + n1]


def solve(n=4, beta=0.005, grid=960, nodes=128):
    m = m0 + beta / n
    t = np.linspace(0, 1, grid + 1)
    q0 = CubicSpline(t, t * (a0 + 0.25 * t))
    target = sum(forward(t, q0, m0, nodes)) + (D(m) - D(m0)) * wave(t, n)
    q = q0
    c = np.sqrt(1 - m)
    for step in range(45):
        local, nonlocal_term = forward(t, q, m, nodes)
        residual = target - nonlocal_term - local
        assert abs(residual[-1]) < 2e-8
        residual[-1] = 0  # exact invariant from total projected area
        if np.max(np.abs(residual)) < 2e-14:
            break
        Q = q(t) + residual / (c + c * c * np.sqrt(q(t)))
        Q[[0, -1]] = [0, 1]
        q = CubicSpline(t, Q, bc_type=((1, shear(m)), "not-a-knot"))
    assert np.max(abs(residual)) < 4e-13
    return m, q, q0, target


def disk(q, m, n=4, size=120):
    # Coordinates on the disk are tied to the observer. This calculation
    # uses neither the Abel formula nor the latitude ring quadrature.
    x, w = roots_legendre(size)
    mu = (1 + x[:, None]) / 2
    phi = 2 * np.pi * (np.arange(4 * size) + 0.5) / (4 * size)
    rho = np.sqrt(1 - mu**2)
    u = (np.sqrt(1 - m) * mu + np.sqrt(m) * rho * np.cos(phi)) ** 2
    s = u.copy()
    for _ in range(7):
        s -= (q(s) - u) / q(s, 1)
    v = rho * np.sin(phi) * np.sqrt((1 - s) / (1 - u))
    wt = np.pi / (4 * size) * w[:, None] * mu * (1 + mu)
    return np.array([np.sum(wt * v ** (2 * j)) for j in range(n + 2)])


def check():
    for n in [3, 4, 7]:
        for grid, nodes in [(750, 100), (1500, 180)]:
            m, q, r, _ = solve(n, grid=grid, nodes=nodes)
            t = q.x
            d2 = q(t, 2)
            err = disk(q, m, n, 150) - disk(r, m0, n, 150)
            print(
                n,
                grid,
                "delta m, curvature range, raw moment discrepancy through 2N, next",
                *(
                    f"{v:.6g}"
                    for v in [m - m0, d2.min(), d2.max(), max(abs(err[:-1])), err[-1]]
                ),
            )
            assert d2.min() > 0.4 and d2.max() < 0.6
            assert max(abs(err[:-1])) < 1e-9


if __name__ == "__main__":
    check()
