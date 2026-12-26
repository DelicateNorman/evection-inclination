"""Integrate in a planar angle coordinate, separately for both branches."""

import numpy as np
from scipy.integrate import solve_ivp


def transfer(a, sign, h=None, tol=3e-12):
    # sin(theta)=sech(x), cos(theta)=sign*tanh(x). At finite h integrate
    # the whole half-turn without the even-coefficient reconstruction.
    delta = 0 if h is None else np.exp(-h)

    def rhs(x, state):
        sine = 1 / np.cosh(x)
        cosine = sign * np.tanh(x)
        dist = delta + sine**2 / 2
        root = np.sqrt(dist * (4 * a + dist))
        high = a + (dist + root) / 2
        y = high if sign == 1 else a * a / high
        # |d theta/dt| = root/y avoids subtracting close angular speeds.
        speed = sine * y / root
        A = -a * a * speed / y**3
        B = speed * (cosine * cosine + a * a / y)
        q, r, p, s = state
        return A * p, A * s, B * q, B * r

    start, end = (0, 30) if h is None else (-31 - h / 2, 31 + h / 2)
    W = solve_ivp(
        rhs,
        [start, end],
        [1.0, 0.0, 0.0, 1.0],
        rtol=tol,
        atol=tol / 30,
        method="DOP853",
    )
    assert W.success
    G = W.y[:, -1].reshape((2, 2))
    N = np.diag([1, np.sqrt(a * (1 + a))])
    return np.linalg.solve(N, G @ N)


def rotation(t):
    return np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])


def limit(a, sign=1):
    F = transfer(a, sign)
    k = np.sqrt((a + 1) / 2)
    s = np.arcsinh(np.sinh(30) / np.sqrt(1 + 1 / (8 * a)))
    M = rotation(-k * s) @ F
    T = np.diag([1, -1])
    S = M @ T @ np.linalg.inv(M) @ T
    d = (F.T @ F)[0, 1]
    return d, S


def asymptotic_trace(a, h, S):
    ell = np.log(np.sqrt(8) / np.sqrt(1 + 1 / (8 * a)))
    return np.trace(rotation(np.sqrt((a + 1) / 2) * (h + 2 * ell)) @ S)


if __name__ == "__main__":
    print("a         r_plus             branch sum       fraction       sqrt(a)*r_plus")
    for a in [0.0001, 0.001, 0.01, 0.1, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0]:
        d, S = limit(a)
        m, _ = limit(a, -1)
        assert abs(d + m) < 3e-9 * max(1, d)
        if a == 1:
            assert 0.15824817 < d < 0.15824818
        print(
            f"{a:7g} {d:17.10e} {d + m:13.3e} {2 * np.arctan(abs(d)) / np.pi:15.9f} {np.sqrt(a) * d:16.10f}"
        )
    print("unit strength, finite h, direct half-turn")
    print("h    trace plus        branch sum          plus trace error")
    S = limit(1.0)[1]
    for h in [4, 8, 12, 16, 20, 24, 28, 32]:
        u, v = [np.trace(transfer(1.0, s, h)) for s in (1, -1)]
        # The change of variables reverses sign after pi.
        err = u - asymptotic_trace(1.0, h, S)
        print(f"{h:2d}  {u:15.10f} {u + v:16.3e} {err:21.3e}")
        assert abs(u + v) < 1e-8
        if h >= 20:
            assert abs(err) < 2e-6
