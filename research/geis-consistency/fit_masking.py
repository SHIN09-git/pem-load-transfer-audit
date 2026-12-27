"""Find paired-frequency witnesses. masking.py verifies them without a solver."""

import csv
import json

import numpy as np

from fit import encode, rays, separate, solve_columns
from masking import ALL, CUT, N, can_explain, indices, masks, project, ruled_out
from proof import D, lower, upper
from spectra import RESULTS, C, T, read


def irredundant(masks):
    valid = []
    for b in sorted(set(masks), key=lambda v: (v.bit_count(), v)):
        if all((a & b) != a for a in valid):
            valid.append(b)
    return tuple(valid)


def hits(masks, upper_bound=N):
    """Enumerate minimum-cardinality hitting sets up to the given cap."""
    best = upper_bound
    answers = set()
    seen = set()

    def branch(chosen, remaining):
        nonlocal best
        if chosen in seen or chosen.bit_count() > best:
            return
        seen.add(chosen)
        if not remaining:
            if chosen.bit_count() < best:
                best = chosen.bit_count()
                answers.clear()
            answers.add(chosen)
            return
        used, bound = 0, chosen.bit_count()
        for m in remaining:
            if not (used & m):
                used |= m
                bound += 1
                if bound > best:
                    return
        options = [1 << i for i in indices(remaining[0])]
        options.sort(key=lambda b: -sum(bool(m & b) for m in remaining))
        for bit in options:
            branch(chosen | bit, [m for m in remaining if not m & bit])

    branch(0, irredundant(masks))
    return sorted(answers)


def decide(scan, keep):
    z = project(scan, keep)
    y = np.array(z.z) / T
    r = np.array(z.freq) / C
    n = len(r)
    for size in (101, 241, 481):
        u = np.geomspace(1e-4, 1e4, size)
        grid = np.r_[0.0, u / (1 + u), 1.0]
        for k in range(22):
            sol, w = solve_columns(y, r, grid)
            if sol[-1] <= 0.1:
                p = encode(z, sol, grid, w, 1e-8)["p"]
                if upper(z, p) <= CUT:
                    return True, p
            else:
                idx = np.flatnonzero((w[:n] != 0) | (w[n:] != 0))
                small = sum(1 << indices(keep)[j] for j in idx)
                sub = project(scan, small)
                vec = w[np.r_[idx, n + idx]]
                m = len(idx)
                for eps in (4e-5, 2e-6, 4e-7, 4e-8):
                    a = [round(float(v) * D) for v in vec]
                    step = round(eps * D)
                    a[0] -= 2 * step
                    a[m] += 2 * step
                    a[-1] -= step
                    try:
                        if lower(sub, a)[0] > CUT:
                            return False, (small, a)
                    except AssertionError:
                        pass
            test = np.linspace(0.0, 1.0, 1025)
            peaks = separate(w, r, test, rays(test, r), True)
            adds = [s for s, v in peaks if v > 2e-9 and np.min(abs(grid - s)) > 1e-10]
            if not adds:
                break
            grid = np.unique(np.r_[grid, adds])
    raise ArithmeticError(scan.meta(), keep, sol[-1])


def solve(scan):
    bad, good = {}, {}
    while True:
        options = hits(bad)
        assert options
        for s in options:
            if s in good:
                continue
            ok, ans = decide(scan, ALL ^ s)
            if ok:
                good[s] = ans
            else:
                h, w = ans
                assert not (h & s)
                bad[h] = w
                break
        else:
            return good, bad


def search(scans, keys):
    good, bad = {}, {}
    for j, i in enumerate(keys):
        good[i], bad[i] = solve(scans[i])
        if (j + 1) % 100 == 0:
            print("local", j + 1, flush=True)
    # The best known size-one schedule gives a starting cap for larger sets.
    keys = sorted(keys, key=lambda i: -min(x.bit_count() for x in good[i]))
    for k in range(1, 5):
        best = len(keys)
        choices = sorted(masks(k), key=lambda s: (-int(s >> 22), -int((s >> 21) % 2)))
        for s in choices:
            no, unsure = 0, []
            for i in keys:
                if can_explain(good[i], s):
                    continue
                if ruled_out(bad[i], s):
                    no += 1
                    if no > best:
                        break
                else:
                    unsure.append(i)
            if no > best:
                continue
            for i in unsure:
                ok, ans = decide(scans[i], ALL ^ s)
                if ok:
                    good[i][s] = ans
                else:
                    mask, w = ans
                    bad[i][mask] = w
                    no += 1
                    if no > best:
                        break
            best = min(best, no)
        print("shared", k, best, flush=True)
    records = [
        dict(
            index=i,
            **scans[i].meta(),
            p=sorted(good[i].items()),
            w=sorted(bad[i].items()),
        )
        for i in sorted(keys)
    ]
    return "\n".join(json.dumps(r, separators=(",", ":")) for r in records) + "\n"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    with (RESULTS / "distances.csv").open(encoding="utf8", newline="") as f:
        keys = [
            i for i, r in enumerate(csv.DictReader(f)) if float(r["lower_mohm"]) > 0.1
        ]
    evidence = search(read(), keys)
    (RESULTS / "mask_witnesses.jsonl").write_bytes(evidence.encode("utf8"))
