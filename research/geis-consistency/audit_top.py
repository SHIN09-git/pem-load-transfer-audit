"""Arb replay of conditional top residuals on the original polar readings."""

import gzip
import json

from flint import arb, fmpz_poly

from audit_masking import polar, primal
from audit_roots import HERE, RES, D, table


def recalc(data, p):
    ell, atoms = p
    primal(data, 1 << 22, p)
    k, x, y = data[-1]
    r = arb(k) / 100000
    a, b = -x, r * ell / D - y
    for s, m in atoms:
        t = r * s / (D - s)
        v = arb(m) / (D - s) / (1 + t * t)
        a += v
        b -= v * t
    return a, b


def separate(data, w):
    # Direct half-line test, using all numerator roots instead of subdivision.
    c = 100000
    f, g = fmpz_poly([]), fmpz_poly([1])
    val, slope = arb(0), 0
    for (k, x, y), a, b in zip(data, w[:23], w[23:], strict=True):
        val += a * x + b * y
        slope += k * b
        den = fmpz_poly([c * c, 0, k * k])
        f, g = f * den + g * fmpz_poly([-a * c * c, b * k * c]), g * den
    assert slope <= 0 and f(0) > 0
    roots = f.complex_roots()
    assert sum(m for z, m in roots) == f.degree()
    assert all(z.real < 0 or not z.imag.contains(0) for z, _ in roots)
    size = abs(w[22]) + abs(w[-1])
    assert size > 0
    return (val - arb("0.1") * (sum(map(abs, w)) - size)) / size, f.degree()


def audit():
    rows = table(HERE / "data" / "geis.csv")
    summary = table(RES / "top_residuals.csv")
    assert len(summary) == 1100
    total = 0
    with gzip.open(RES / "top_witnesses.jsonl.gz", "rt", encoding="utf8") as fp:
        for row, line in zip(summary, fp, strict=True):
            item = json.loads(line)
            i = item["index"]
            assert str(i) == row["index"]
            raw = rows[23 * i : 23 * i + 23]
            assert all(
                raw[0][k] == row[k] == str(item[k])
                for k in ("mea", "phase", "cycle", "segment")
            )
            data = polar(raw)
            for key in ("re_lo", "re_hi", "im_lo", "im_hi", "joint"):
                p, w = item[key]
                y = recalc(data, p)
                val, degree = separate(data, w)
                total += degree
                a, b = arb(row[key + "_lb"]), arb(row[key + "_ub"])
                if key == "joint":
                    assert a == 0 or val > a
                    assert abs(y[0]) < b and abs(y[1]) < b
                else:
                    j = int(key.startswith("im"))
                    direction = 1 if key.endswith("lo") else -1
                    assert w[22 + 23 * j] == -direction * D and w[45 - 23 * j] == 0
                    if direction == 1:
                        assert val > a and y[j] < b
                    else:
                        assert -val < b and y[j] > a
    print(len(summary), "scans,", 5 * len(summary), "brackets,", total, "roots")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    audit()
