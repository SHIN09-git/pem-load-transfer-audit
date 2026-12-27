"""Continuous bounds on the complex last-frequency residual from the first 22 pairs."""

import argparse
import csv
import gzip
import json
from collections import Counter
from fractions import Fraction as Q

from masking import ALL, CUT, N, project
from proof import D, bernstein, positive, upper
from spectra import RESULTS, C, T, read, save

PAIR = (N - 1, 2 * N - 1)
KEEP = ALL >> 1
OBJECTIVES = ("re_lo", "re_hi", "im_lo", "im_hi", "joint")
WITNESSES = RESULTS / "top_witnesses.jsonl.gz"


def scans():
    with (RESULTS / "mask_minimum.csv").open(encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f))
    out = []
    for i, (s, row) in enumerate(zip(read(), rows, strict=True)):
        assert s.freq[-1] == 1000100 and len(s.freq) == N and int(row["index"]) == i
        assert all(row[k] == str(v) for k, v in s.meta().items())
        if int(row["feasible_without_top"]):
            out.append((i, s, int(row["minimum"]) == 0))
    assert len(out) == 1100
    return out


def ceil(q):
    return -(-q.numerator // q.denominator)


def offset(scan, p):
    """Exact predicted minus centre of converted observation in ticks."""
    ell, atoms = p
    k = scan.freq[-1]
    a, b = Q(-scan.z[N - 1]), Q(T * ell * k, C * D) - scan.z[-1]
    for s, mass in atoms:
        den = (C * (D - s)) ** 2 + (k * s) ** 2
        a += Q(T * mass * C * C * (D - s), den)
        b -= Q(T * mass * k * s * C, den)
    return a, b


def check(scan, objective, witness):
    p, w = witness
    assert objective in OBJECTIVES and len(w) == 2 * N
    assert upper(project(scan, KEEP), p) <= CUT
    assert sum(a * b for a, b in zip(scan.freq, w[N:], strict=True)) <= 0
    assert positive(bernstein(scan.freq, w))
    value = sum(x * y for x, y in zip(w, scan.z, strict=True))
    cost = sum(map(abs, w))
    last = sum(abs(w[k]) for k in PAIR)
    assert last > 0
    lb = (value - cost - CUT * (cost - last)) // last
    y = offset(scan, p)
    if objective == "joint":
        lb = max(0, lb)
        ub = ceil(max(map(abs, y))) + 1
    else:
        j = int(objective.startswith("im"))
        sign = 1 if objective.endswith("lo") else -1
        assert w[PAIR[j]] == -sign * D and last == D
        ub = ceil(sign * y[j]) + 1
    assert 0 <= ub - lb <= 50000, (objective, lb, ub)
    return (-ub, -lb) if objective.endswith("hi") else (lb, ub)


def kind(low, high):
    a, b = low
    c, d = high
    assert a <= b <= c <= d
    if a > CUT:
        return "increase"
    if d < -CUT:
        return "decrease"
    if b <= CUT and c >= -CUT:
        return "within"
    return "unresolved"


def show(x):
    return ("-" if x < 0 else "") + f"{abs(x) // T}.{abs(x) % T:09d}"


def row_for(i, scan, originally_ok, record):
    assert i == record["index"] and all(record[k] == v for k, v in scan.meta().items())
    results = {target: check(scan, target, record[target]) for target in OBJECTIVES}
    re = kind(results["re_lo"], results["re_hi"])
    im = kind(results["im_lo"], results["im_hi"])
    a, b = results["joint"]
    assert a > CUT if not originally_ok else b <= CUT
    assert "unresolved" not in (re, im)
    if originally_ok:
        assert re == im == "within"
    out = dict(index=i, **scan.meta(), real=re, imag=im, full=int(originally_ok))
    for key, vals in results.items():
        out[key + "_lb"] = show(vals[0])
        out[key + "_ub"] = show(vals[1])
    return out


def main(write):
    with gzip.open(WITNESSES, "rt", encoding="utf8") as f:
        rows = [
            row_for(*s, json.loads(line)) for s, line in zip(scans(), f, strict=True)
        ]
    save("top_residuals", rows, not write)
    print("Certified", len(rows), "conditional extrapolations")
    print(Counter((r["full"], r["real"], r["imag"]) for r in rows))
    print(
        "Largest numerical bracket (mOhm)",
        max(Q(r[key + "_ub"]) - Q(r[key + "_lb"]) for r in rows for key in OBJECTIVES),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--write", action="store_true")
    main(cli.parse_args().write)
