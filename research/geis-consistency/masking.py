"""Integer checks on paired-frequency exclusions and the exact hitting problem."""

import argparse
import json
from dataclasses import replace
from itertools import combinations

from proof import lower, upper
from spectra import RESULTS, T, read, save

N = 23
ALL = (1 << N) - 1
CUT = T // 10


def indices(bits):
    return [i for i in range(N) if (1 << i) & bits]


def project(scan, keep):
    assert type(keep) is int and 0 < keep <= ALL
    ids = indices(keep)
    return replace(
        scan,
        freq=tuple(scan.freq[i] for i in ids),
        z=tuple(scan.z[i + side] for side in (0, N) for i in ids),
    )


def masks(k):
    for subset in combinations(range(N), k):
        yield sum(1 << j for j in subset)


def can_explain(good, omitted):
    return any((v & omitted) == v for v in good)


def ruled_out(bad, omitted):
    return any((v & omitted) == 0 for v in bad)


def load():
    """Verify all original feasible scans and new paired exclusions."""
    scans = read()
    assert len({s.freq for s in scans}) == 1 and len(scans[0].freq) == N
    old = (RESULTS / "witnesses.jsonl").read_text("utf8").splitlines()
    data = (RESULTS / "mask_witnesses.jsonl").read_text("utf8").splitlines()
    rows = [json.loads(s) for s in data]
    assert all(type(r["index"]) is int for r in rows)
    assert [r["index"] for r in rows] == sorted({r["index"] for r in rows})
    assert 0 <= rows[0]["index"] <= rows[-1]["index"] < len(scans)
    keyed = {r["index"]: r for r in rows}
    good, bad = {}, {}
    for i, (scan, line) in enumerate(zip(scans, old, strict=True)):
        original = json.loads(line)
        assert all(original[k] == v for k, v in scan.meta().items())
        if i not in keyed:
            assert upper(scan, original["p"]) <= CUT
            good[i], bad[i] = {0: original["p"]}, {}
            continue
        rec = keyed[i]
        assert all(rec[k] == v for k, v in scan.meta().items())
        good[i], bad[i] = dict(rec["p"]), dict(rec["w"])
        assert 0 < len(good[i]) == len(rec["p"]) and 0 < len(bad[i]) == len(rec["w"])
        for drop, p in rec["p"]:
            assert type(drop) is int and 0 < drop < ALL
            assert upper(project(scan, ALL ^ drop), p) <= CUT
        for keep, w in rec["w"]:
            assert lower(project(scan, keep), w)[0] > CUT
    return scans, good, bad


def minimum(good, bad):
    """Direct enumeration, independent of the search algorithm."""
    degree = min(m.bit_count() for m in good)
    assert degree <= 2
    winners = []
    for k in range(degree + 1):
        for m in masks(k):
            ok = can_explain(good, m)
            excluded = ruled_out(bad, m)
            assert ok != excluded, (m, good.keys(), bad.keys())
            if ok:
                assert k == degree
                winners.append(m)
    assert winners
    return sorted(winners)


def label(freq, mask):
    return "+".join(f"{freq[j] // 100}.{freq[j] % 100:02d}" for j in indices(mask))


def frontier(scans, good, bad):
    """All shared sets through four omissions. Failure caps are verified below."""
    keys = [i for i in bad if bad[i]]
    keys.sort(key=lambda i: -min(m.bit_count() for m in good[i]))
    freq = scans[0].freq
    checked = 0
    winners = []
    for budget, cap in enumerate((526, 4, 2, 1, 0)):
        best = []
        for m in masks(budget):
            checked += 1
            no = []
            unknown = False
            for i in keys:
                if ruled_out(bad[i], m):
                    no.append(i)
                    if len(no) > cap:
                        break
                elif not can_explain(good[i], m):
                    unknown = True
            if len(no) <= cap:
                assert len(no) == cap and not unknown
                best.append((m, sorted(no)))
        assert best
        print("budget", budget, "covered", len(scans) - cap, "ties", len(best))
        for m, no in sorted(best):
            winners.append(
                {
                    "budget": budget,
                    "omit_hz": label(freq, m),
                    "feasible": len(scans) - cap,
                    "failed": cap,
                    "index_list": "|".join(map(str, no)),
                }
            )
    assert checked == 10903
    return winners


def main(write=False):
    scans, good, bad = load()
    table = []
    top = 1 << (N - 1)
    for i, scan in enumerate(scans):
        choices = minimum(good[i], bad[i])
        assert can_explain(good[i], top) != ruled_out(bad[i], top)
        table.append(
            dict(
                index=i,
                **scan.meta(),
                minimum=choices[0].bit_count(),
                ties=len(choices),
                minimum_sets_hz="|".join(label(scan.freq, m) for m in choices),
                feasible_without_top=int(can_explain(good[i], top)),
            )
        )
    save("mask_minimum", table, not write)
    save("mask_frontier", frontier(scans, good, bad), not write)
    for label_, key in [
        ("zero", lambda x: x["minimum"] == 0),
        ("one", lambda x: x["minimum"] == 1),
        ("two", lambda x: x["minimum"] == 2),
        ("top only optimum", lambda x: x["minimum_sets_hz"] == "10001.00"),
        ("feasible without top", lambda x: x["feasible_without_top"]),
    ]:
        print(label_, sum(key(row) for row in table))
    print(
        "new primal, dual",
        sum(len(good[i]) for i in bad if bad[i]),
        sum(map(len, bad.values())),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--write", action="store_true")
    main(cli.parse_args().write)
