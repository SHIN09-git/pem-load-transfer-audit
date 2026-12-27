"""Certify all nondominated counts of retained and newly compatible scans."""

import argparse
import gzip
import json
from itertools import product

from masking import CUT
from proof import lower, upper
from shift import LIMIT, PROOF, center, inside, load_records, outer, possible
from spectra import RESULTS, save

FILE = RESULTS / "retention_witnesses.json.gz"


def setup(verify=True):
    data, planes, points = load_records(verify)
    with gzip.open(PROOF, "rt", encoding="utf8") as f:
        base = json.load(f)
    for i, w in base["w"]:
        planes[i].append(outer(data[i], w, verify))
    for i, p in base["p"]:
        points[i].append(center(data[i], p, verify))
    old = set()
    with (RESULTS / "witnesses.jsonl").open(encoding="utf8") as f:
        for i, line in enumerate(f):
            if i not in data:
                continue
            r = json.loads(line)
            p = r["p"]
            if upper(data[i], p) <= CUT:
                old.add(i)
                points[i].append(center(data[i], p, verify))
            elif verify:
                assert lower(data[i], r["w"])[0] > CUT
    assert len(old) == 578
    return data, planes, points, old


def dominate(planes, old, pairs):
    """For each square, dominate its coordinatewise upper count by a realized pair."""
    best = [max(m for n, m in pairs if n >= j) for j in range(579)]
    scale = 4096
    walls = {
        i: [(a, b, c * scale, abs(a) + abs(b)) for a, b, c in terms]
        for i, terms in planes.items()
    }
    nodes = 0
    stack = [(0, 0, LIMIT * scale, list(walls))]
    while stack:
        x, y, r, ids = stack.pop()
        keep = [
            i for i in ids if all(a * x + b * y <= c + v * r for a, b, c, v in walls[i])
        ]
        n = sum(i in old for i in keep)
        gains = len(keep) - n
        nodes += 1
        if gains <= best[n]:
            continue
        assert r > 1, (n, gains, x / scale, y / scale)
        t = (r + 1) // 2
        for dx, dy in product((-t, t), repeat=2):
            stack.append((x + dx, y + dy, t, keep))
    return nodes


def main(write=False):
    data, planes, points, old = setup()
    with gzip.open(FILE, "rt", encoding="utf8") as f:
        rec = json.load(f)
    for i, w in rec["w"]:
        planes[i].append(outer(data[i], w))
    for i, p in rec["p"]:
        points[i].append(center(data[i], p))
    pairs = []
    rows = []
    for n, m, b in rec["achieved"]:
        assert (
            type(n) is type(m) is int and len(b) == 2 and all(type(x) is int for x in b)
        )
        assert not pairs or (n > pairs[-1][0] and m < pairs[-1][1])
        yes = {i for i, pts in points.items() if inside(pts, b)}
        assert all(possible(planes[i], *b, 0) for i in yes)
        assert n == len(yes & old) and m == len(yes - old)
        pairs.append((n, m))
        rows.append(
            {
                "retained": n,
                "lost": len(old) - n,
                "gained": m,
                "total": n + m,
                "real_tick": b[0],
                "imag_tick": b[1],
                "lost_indices": "|".join(map(str, sorted(old - yes))),
                "gained_indices": "|".join(map(str, sorted(yes - old))),
            }
        )
    assert pairs[-1][0] == len(old)
    nodes = dominate(planes, old, pairs)
    save("retention", rows[::-1], not write)
    print("Undominated counts", len(pairs), "boxes", nodes)
    print("Maximum gains", pairs[0], "no losses", pairs[-1])
    total = max(n + m for n, m in pairs)
    print("Best total", total, [(n, m) for n, m in pairs if n + m == total])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--write", action="store_true")
    main(cli.parse_args().write)
