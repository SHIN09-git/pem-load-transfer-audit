"""Changes over all tolerances and matched cycles, excluding exactly 10001 Hz."""

import argparse
import gzip
import json
from collections import Counter
from decimal import ROUND_CEILING, ROUND_FLOOR
from decimal import Decimal as D
from statistics import median

from masking import ALL, project
from proof import check
from spectra import RESULTS, read, save
from summary import CUTS
from summary import read as table

FILE = RESULTS / "prefix_witnesses.jsonl.gz"


def changes(write):
    old = [
        json.loads(r)
        for r in (RESULTS / "witnesses.jsonl").read_text("utf8").splitlines()
    ]
    with gzip.open(FILE, "rt", encoding="utf8") as fp:
        short = list(map(json.loads, fp))
    scans = read()
    out = []
    for s, of, sf in zip(scans, old, short, strict=True):
        sub = project(s, ALL >> 1)
        assert s.freq[-1] == 1000100 and len(sub.freq) == 22
        full = check(s, of)
        row = check(sub, sf)
        a, b = D(full["lower_mohm"]), D(full["upper_mohm"])
        c, d = D(row["lower_mohm"]), D(row["upper_mohm"])
        assert 0 < c <= d and c <= b and d - c <= D(".00001") and b < 1
        row.update(
            full_lower=a, full_upper=b, gain_lower=max(D(0), a - d), gain_upper=b - c
        )
        out.append(row)
    assert len(out) == 1104
    save("prefix", out, not write)
    return out


def pair(x, y):
    if x[0] > y[1]:
        return "higher"
    if x[1] < y[0]:
        return "lower"
    return "unresolved"


def bracket(row, target):
    if target == "short":
        return D(row["lower_mohm"]), D(row["upper_mohm"])
    return row[target + "_lower"], row[target + "_upper"]


def matched(rows, write):
    group = {}
    for r in rows:
        group.setdefault((r["mea"], r["cycle"]), {})[r["phase"]] = r
    assert len(group) == 552
    out = []
    for (mea, cycle), d in group.items():
        r = {"mea": mea, "cycle": cycle}
        for target in ("full", "short", "gain"):
            r[target] = pair(
                bracket(d["GEIS_12A"], target), bracket(d["GEIS_1A"], target)
            )
        out.append(r)
    save("prefix_pairs", out, not write)
    for mea in ["all"] + sorted({r["mea"] for r in out}):
        sub = [r for r in out if mea in (r["mea"], "all")]
        print(
            mea,
            Counter((r["full"], r["short"]) for r in sub),
            "gain",
            Counter(r["gain"] for r in sub),
            flush=True,
        )


def summaries(rows, write):
    out, counts = [], []
    for grouping in ("all", "phase", "mea"):
        labels = ["all"] if grouping == "all" else sorted({r[grouping] for r in rows})
        for label in labels:
            sub = (
                rows if grouping == "all" else [r for r in rows if r[grouping] == label]
            )
            item = {"group": label, "n": len(sub)}
            for target in ("full", "short", "gain"):
                parts = [bracket(r, target) for r in sub]
                for j, name in enumerate(("lo", "hi")):
                    x = [pair_[j] for pair_ in parts]
                    item[target + "_sum_" + name] = sum(x)
                    item[target + "_median_" + name] = median(x)
            # Integrated increase in compatibility, relative to integrated failure.
            item["fraction_lo"] = (item["gain_sum_lo"] / item["full_sum_hi"]).quantize(
                D(".00000001"), rounding=ROUND_FLOOR
            )
            item["fraction_hi"] = (item["gain_sum_hi"] / item["full_sum_lo"]).quantize(
                D(".00000001"), rounding=ROUND_CEILING
            )
            out.append(item)
            for raw in CUTS:
                delta = D(raw)
                line = {"group": label, "n": len(sub), "tolerance": delta}
                for target in ("full", "short"):
                    parts = [bracket(r, target) for r in sub]
                    yes = sum(b <= delta for a, b in parts)
                    no = sum(a > delta for a, b in parts)
                    line[target + "_fits"] = yes
                    line[target + "_unknown"] = len(parts) - yes - no
                counts.append(line)
    save("prefix_summary", out, not write)
    save("prefix_counts", counts, not write)
    print("max conditional width", max(D(r["width_mohm"]) for r in rows))
    print(
        "unresolved counts",
        sum(r["short_unknown"] for r in counts if r["group"] == "all"),
    )


def polar():
    from audit_roots import HERE, audit
    from audit_roots import table as readcsv

    source = readcsv(HERE / "data" / "geis.csv")
    groups = [source[i : i + 22] for i in range(0, len(source), 23)]
    with gzip.open(FILE, "rt", encoding="utf8") as fp:
        records = list(map(json.loads, fp))
    total = sum(
        audit(*args) for args in zip(groups, records, table("prefix"), strict=True)
    )
    print("All 22-pair certificates verified on original polar inputs, roots", total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    cli = argparse.ArgumentParser()
    group = cli.add_mutually_exclusive_group()
    group.add_argument("--write", action="store_true")
    group.add_argument("--polar", action="store_true")
    args = cli.parse_args()
    if args.polar:
        polar()
    else:
        rows = changes(args.write)
        matched(rows, args.write)
        summaries(rows, args.write)
