"""Integer geometry of a shared additive correction at the highest frequency."""

import argparse
import gzip
import json
from dataclasses import replace
from itertools import product

from extrapolate import KEEP, OBJECTIVES, PAIR, WITNESSES, offset, scans
from masking import CUT, project
from proof import bernstein, positive, upper
from spectra import RESULTS, T, save

PROOF = RESULTS / "offset_witnesses.json.gz"
LIMIT = 8 * T


def shifted(scan, b):
    z = list(scan.z)
    for j, x in zip(PAIR, b, strict=True):
        assert type(x) is int
        z[j] += x
    return replace(scan, z=tuple(z))


def outer(scan, w, verify=True):
    if verify:
        assert positive(bernstein(scan.freq, w))
        assert (
            sum(k * v for k, v in zip(scan.freq, w[len(scan.freq) :], strict=True)) <= 0
        )
    rhs = (CUT + 1) * sum(map(abs, w)) - sum(
        z * v for z, v in zip(scan.z, w, strict=True)
    )
    return w[PAIR[0]], w[PAIR[1]], rhs


def center(scan, p, verify=True):
    if verify:
        assert upper(project(scan, KEEP), p) <= CUT
    return tuple(round(x) for x in offset(scan, p))


def cross(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def hull(points):
    h = CUT - 2
    pts = sorted(
        {(x + u, y + v) for x, y in points for u, v in product((-h, h), repeat=2)}
    )

    def chain(seq):
        result = []
        for p in seq:
            while len(result) > 1 and cross(result[-2], result[-1], p) <= 0:
                result.pop()
            result.append(p)
        return result[:-1]

    return chain(pts) + chain(reversed(pts))


def inside(points, b):
    vertices = hull(points)
    assert len(vertices) >= 4
    return all(
        cross(v, w, b) >= 0 for v, w in zip(vertices, vertices[1:] + vertices[:1])
    )


def groups(data):
    # Index once by load and MEA. All choices use the same objective.
    result = {"all": []}
    for i, s in data.items():
        for name in ("all", s.phase, s.mea, s.mea + "_" + s.phase):
            result.setdefault(name, []).append(i)
    return result


def load_records(verify=True):
    data, planes, points = {}, {}, {}
    with gzip.open(WITNESSES, "rt", encoding="utf8") as f:
        for (i, s, _), line in zip(scans(), f, strict=True):
            record = json.loads(line)
            assert i == record["index"] and all(
                record[k] == v for k, v in s.meta().items()
            )
            data[i] = s
            planes[i], points[i] = [], []
            for k in OBJECTIVES:
                p, w = record[k]
                planes[i].append(outer(s, w, verify))
                points[i].append(center(s, p, verify))
            # Each coordinate has a pure positive and pure negative plane.
            for j in (0, 1):
                for sign in (-1, 1):
                    assert any(
                        sign * u[j] > 0 and u[1 - j] == 0 and u[2] < abs(u[j]) * LIMIT
                        for u in planes[i]
                    )
    return data, planes, points


def possible(planes, x, y, r):
    return all(a * x + b * y <= c + r * (abs(a) + abs(b)) for a, b, c in planes)


def prove(planes, indices, cap):
    # x,y and r are in ticks / 2^12, so continuous coverage includes all seams.
    scale = 2**12
    walls = {
        i: [(a, b, c * scale, abs(a) + abs(b)) for a, b, c in planes[i]]
        for i in indices
    }
    stack = [(0, 0, LIMIT * scale, indices)]
    nodes = 0
    while stack:
        x, y, r, ids = stack.pop()
        nodes += 1
        keep = [
            i
            for i in ids
            if all(a * x + b * y <= c + norm * r for a, b, c, norm in walls[i])
        ]
        if len(keep) <= cap:
            continue
        assert r > 1, (len(keep), cap, x / scale, y / scale)
        t = (r + 1) // 2
        for dx, dy in product((-t, t), repeat=2):
            stack.append((x + dx, y + dy, t, keep))
    return nodes


def main(write=False):
    data, planes, points = load_records()
    with gzip.open(PROOF, "rt", encoding="utf8") as f:
        record = json.load(f)
    for i, w in record["w"]:
        planes[i].append(outer(data[i], w))
    for i, p in record["p"]:
        points[i].append(center(data[i], p))
    rows = []
    categories = groups(data)
    assert set(categories) == set(record["centers"])
    for name, ids in categories.items():
        b = record["centers"][name]
        assert len(b) == 2 and all(type(x) is int for x in b)
        yes = [i for i in ids if inside(points[i], b)]
        nodes = prove(planes, ids, len(yes))
        assert all(possible(planes[i], *b, 0) for i in yes)
        row = {
            "group": name,
            "eligible": len(ids),
            "maximum": len(yes),
            "real_tick": b[0],
            "imag_tick": b[1],
            "boxes": nodes,
            "feasible_indices": "|".join(map(str, yes)),
        }
        rows.append(row)
        print(name, len(ids), len(yes), b, nodes, flush=True)
    save("offset", rows, not write)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--write", action="store_true")
    main(cli.parse_args().write)
