"""Rational comparisons and exact finite Fourier checks in the construction."""

from fractions import Fraction as Q
from pathlib import Path
from copy import deepcopy
import json


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def conv(p, q):
    a = [0] * (len(p) + len(q) - 1)
    for j, x in enumerate(p):
        for k, y in enumerate(q):
            a[j + k] += x * y
    return a


def coeffs(n, freq):
    # Ignore the common positive factor 1/(4^(5+k)n^8). Shift all
    # exponents so the middle coefficient corresponds to the zero mode.
    poly = [1]
    for j in range(8):
        poly = conv(poly, [1] * n)
    for j in range(2):
        poly = conv(poly, [-1, 2, -1])
    for j in range(3):
        poly = conv(poly, [1, 2, 1])
    out = []
    for j in range(n + 1):
        mid = len(poly) // 2
        out.append(poly[mid + freq] if freq <= mid else 0)
        poly = conv(poly, [1, 2, 1])
    return out


def verify(data):
    a, b, tube, gain = map(Q, (data[k] for k in ("sqrt07", "sqrt06", "tube", "gain")))
    s = Q(3, 5)
    need(a > 0 and a * a < Q(7, 10) and b > 0 and b * b < s, "square roots")
    # m ≤ 9/25, c ≥ 4/5, sqrt(kappa) ≤ 3/4
    need(
        Q(3, 4) / (2 * a) + Q(13, 10) * Q(9, 25) / (3 * Q(4, 5) * a) < tube <= Q(7, 10),
        "tube",
    )
    r = Q(2, 5)
    DS = r**3 / Q(1, 2)
    DR = DS / 2
    DJ = r**2 + Q(3, 4) * DS
    need(
        (DJ / (s * b) + Q(3, 10) * DR * Q(3, 2) / (s * s * b)) / 8 < gain <= Q(9, 100),
        "curvature",
    )
    rows = data["examples"]
    need([n for n, f in rows] == [2, 3, 4, 7, 13, 32], "sample list")
    for n, f in rows:
        need(isinstance(f, int) and f > 0, "frequency")
        p = coeffs(n, f)
        need(not any(p[:n]), "uncancelled low moment")
        need(p[-1] == 1, "first surviving coefficient")
    return len(rows), sum(n for n, f in rows)


if __name__ == "__main__":
    data = json.loads(Path("bench.json").read_text())
    print("certified examples and cancelled transformed moments", *verify(data))
    for key, value in [
        ("sqrt07", ".84"),
        ("sqrt06", ".78"),
        ("tube", ".65"),
        ("gain", ".08"),
        ("freq", 35),
        ("freq", 37),
        ("freq", -36),
    ]:
        bad = deepcopy(data)
        if key == "freq":
            bad["examples"][3][1] = value
        else:
            bad[key] = value
        try:
            verify(bad)
        except ValueError as err:
            print("rejected", key, value, str(err))
        else:
            raise RuntimeError("accepted a bad input")
