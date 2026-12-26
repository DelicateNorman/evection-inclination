"""Taylor disks, interval arithmetic and a tail estimate for the unit-strength case."""

from flint import arb, arb_series, ctx
from pathlib import Path
import json


def step(x, h, N):
    s = arb_series([x, 1])
    C = (s.exp() + (-s).exp()) / 2
    A = -(((3 * C - 1) / (3 * C + 1)) ** 2)
    B = (1 + 9 * (C * C - 1) / (3 * C - 1) ** 2) / 2
    A, B = [A[i] for i in range(N)], [B[i] for i in range(N)]
    ratio = 4 * h
    err = arb(0, (3 * ratio ** (N + 1) / (1 - ratio)).abs_upper())

    def col(i, j):
        q = [arb(i)]
        p = [arb(j)]
        for n in range(N):
            q.append(sum(A[l] * p[n - l] for l in range(n + 1)) / (n + 1))
            p.append(sum(B[l] * q[n - l] for l in range(n + 1)) / (n + 1))

        def horner(v):
            z = v[-1]
            for item in reversed(v[:-1]):
                z = z * h + item
            return z + err

        return horner(q), horner(p)

    return *col(1, 0), *col(0, 1)


def enclose():
    N = 25
    S = 26
    ctx.prec = 160
    ctx.cap = N + 1
    h = arb(1) / 32
    a, b, c, d = arb(1), arb(0), arb(0), arb(1)
    for i in range(32 * S):
        u, v, w, z = step(i * h, h, N)
        a, b, c, d = u * a + w * b, v * a + z * b, u * c + w * d, v * c + z * d
    assert (a * d - b * c).contains(1)
    D = 8 * arb(-S).exp()
    tail = ((2 * D).exp() - 1) * ((a * a + b * b) * (c * c + d * d)).sqrt()
    r = a * c + b * d + arb(0, tail.abs_upper())
    assert r > 0
    return dict(
        shear=r, fraction=2 * r.atan() / arb.pi(), amplitude=2 * (1 + r * r).sqrt()
    )


def check(values, data):
    assert set(values) == set(data)
    for k, (lo, hi) in data.items():
        assert arb(lo) < values[k] < arb(hi)
        assert arb(hi) - arb(lo) < arb("1e-6")


if __name__ == "__main__":
    values = enclose()
    for k, v in values.items():
        print(k, v)
    data = json.loads(Path("bench.json").read_text())
    check(values, data)
    n = 0
    for key, (lo, hi) in data.items():
        for bad in [[hi, "3"], ["0", lo], [lo, "4"]]:
            try:
                check(values, {**data, key: bad})
            except AssertionError:
                n += 1
            else:
                raise ValueError("accepted a corrupted enclosure")
    print(n, "altered intervals rejected")
