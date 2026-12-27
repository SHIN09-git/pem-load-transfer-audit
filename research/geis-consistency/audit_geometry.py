"""Independent exact line sweep of all supplied outer polygons.

This checks the planar counting step. Run masking.py, extrapolate.py,
shift.py and pareto.py for the individual scientific certificates.
"""

import csv
import gzip
import json
from collections import Counter
from fractions import Fraction as F

from spectra import RESULTS, read

TOP = 100_000_001
WALL = 8_000_000_000


def rows(name):
    with (RESULTS / (name + ".csv")).open(encoding="utf8", newline="") as fp:
        return list(csv.DictReader(fp))


def portfolios():
    scans = read()
    planes = {}

    def add(i, w):
        a, b = w[22], w[45]
        c = sum(TOP * abs(v) - v * z for v, z in zip(w, scans[i].z, strict=True))
        planes.setdefault(i, []).append((a, b, c))

    with gzip.open(RESULTS / "top_witnesses.jsonl.gz", "rt", encoding="utf8") as f:
        for row in map(json.loads, f):
            for target in ("re_lo", "re_hi", "im_lo", "im_hi", "joint"):
                add(row["index"], row[target][1])
    for name in ("offset", "retention"):
        with gzip.open(
            RESULTS / (name + "_witnesses.json.gz"), "rt", encoding="utf8"
        ) as f:
            for i, w in json.load(f)["w"]:
                add(i, w)
    assert len(planes) == 1100
    for side in planes.values():
        assert any(a > 0 and b == 0 for a, b, c in side)
        for sign in (-1, 1):
            assert any(
                a == 0 and sign * b > 0 and c < abs(b) * WALL for a, b, c in side
            )
    return scans, planes


def section(line, polygon, bounds):
    # Substitute x=(c-b y)/a. Keep endpoints as unreduced integer pairs.
    a, b, c = line
    lo, dl, hi, dh = bounds
    for u, v, w in polygon:
        coef = a * v - b * u
        rhs = a * w - c * u
        if coef == 0:
            if rhs < 0:
                return None
        elif coef > 0:
            if rhs * dl < lo * coef:
                return None
            if rhs * dh < hi * coef:
                hi, dh = rhs, coef
        else:
            # Dividing by a negative coefficient reverses the sign.
            if rhs * dh < hi * coef:
                return None
            if rhs * dl < lo * coef:
                lo, dl = -rhs, -coef
    return lo, dl, hi, dh


def main():
    scans, planes = portfolios()
    caps = {r["group"]: int(r["maximum"]) for r in rows("offset")}
    membership = {
        i: ("all", s.mea, s.phase, s.mea + "_" + s.phase)
        for i, s in enumerate(scans)
        if i in planes
    }
    orig = {int(r["index"]) for r in rows("top_residuals") if r["full"] == "1"}
    assert len(orig) == 578
    front = [(int(r["retained"]), int(r["gained"])) for r in rows("retention")]
    upper = [max(m for n, m in front if n >= v) for v in range(len(orig) + 1)]
    maxima = Counter()
    active_lines = 0
    for own in planes.values():
        for line in own:
            if line[0] <= 0:
                continue
            base = section(line, own, (-WALL, 1, WALL, 1))
            if base is None:
                continue
            active_lines += 1
            events = []
            for j, poly in planes.items():
                bounds = section(line, poly, base)
                if bounds:
                    l, dl, h, dh = bounds
                    assert dl > 0 and dh > 0 and l * dh <= h * dl
                    # Closed sets: process starts before ends at a shared ordinate.
                    events.append((F(l, dl), -1, j))
                    events.append((F(h, dh), 1, j))
            current = Counter()
            n = 0
            for _, direction, j in sorted(events):
                if j in orig:
                    n -= direction
                for key in membership[j]:
                    current[key] -= direction
                    maxima[key] = max(maxima[key], current[key])
                if direction < 0:
                    assert current["all"] - n <= upper[n]
            assert n == 0 and not any(current.values())
    assert dict(maxima) == caps, (maxima, caps)
    print(
        "Active right boundaries",
        active_lines,
        "group maxima",
        len(caps),
        "Pareto counts",
        len(front),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    main()
