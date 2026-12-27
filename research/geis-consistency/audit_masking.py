"""Independent polar checks and simultaneous enumeration by bit sets."""

import json
from decimal import Decimal
from itertools import combinations

from flint import arb, fmpz_poly

from audit_roots import HERE, RES, D, table


def polar(rows):
    data = []
    for row in rows:
        k = Decimal(row["freq_Hz"]) * 100
        assert k == int(k)
        mag = arb(row["abs_Z_ohm"]) * 1000
        sn, cs = (arb(row["angle_deg"]) / 180).sin_cos_pi()
        data.append((int(k), mag * cs, mag * sn))
    return data


def primal(data, omit, model):
    ell, atoms = model
    assert ell >= 0 and all(0 <= s < D and m > 0 for s, m in atoms)
    poles = [(arb(s) / (D - s), arb(m) / (D - s)) for s, m in atoms]
    for j, (k, a, b) in enumerate(data):
        if omit & (1 << j):
            continue
        f = arb(k) / 100000
        x, y = arb(0), f * ell / D
        for u, mass in poles:
            t = f * u
            amount = mass / (1 + t * t)
            x += amount
            y -= amount * t
        assert abs(x - a) < arb("0.1") and abs(y - b) < arb("0.1")


def conflict(data, keep, w):
    sub = [d for j, d in enumerate(data) if keep & (1 << j)]
    n = len(sub)
    c = 100000
    val, slope = arb(0), 0
    p, q = fmpz_poly([]), fmpz_poly([1])
    for (k, x, y), a, b in zip(sub, w[:n], w[n:], strict=True):
        val += a * x + b * y
        slope += k * b
        den = fmpz_poly([c * c, 0, k * k])
        p, q = p * den + q * fmpz_poly([-a * c * c, b * k * c]), q * den
    assert slope <= 0 and p(0) > 0 and 10 * val > sum(map(abs, w))
    roots = p.complex_roots()
    assert sum(m for z, m in roots) == p.degree()
    assert all(z.real < 0 or not z.imag.contains(0) for z, _ in roots)
    return p.degree()


def hz(freq, mask):
    return "+".join(f"{f / 100:.2f}" for j, f in enumerate(freq) if mask & (1 << j))


def audit():
    rows = table(HERE / "data" / "geis.csv")
    indiv = table(RES / "mask_minimum.csv")
    plans = table(RES / "mask_frontier.csv")
    extra = {
        z["index"]: z
        for z in map(
            json.loads, (RES / "mask_witnesses.jsonl").read_text("utf8").splitlines()
        )
    }
    all_records = list(
        map(json.loads, (RES / "witnesses.jsonl").read_text("utf8").splitlines())
    )
    assert len(all_records) == len(indiv) == 1104 and len(extra) == 526
    nroots = 0
    keys = sorted(extra)
    for i, orig in enumerate(all_records):
        group = rows[23 * i : 23 * i + 23]
        data = polar(group)
        freq = [k for k, a, b in data]
        assert all(
            str(orig[k]) == group[0][k] == indiv[i][k]
            for k in ("mea", "phase", "cycle", "segment")
        )
        if i not in extra:
            primal(data, 0, orig["p"])
            assert not indiv[i]["minimum_sets_hz"] and int(indiv[i]["minimum"]) == 0
        else:
            assert all(
                str(extra[i][k]) == group[0][k]
                for k in ("mea", "phase", "cycle", "segment")
            )
            for omit, p in extra[i]["p"]:
                primal(data, omit, p)
            for keep, w in extra[i]["w"]:
                nroots += conflict(data, keep, w)
    print("numerator roots", nroots, flush=True)

    # For each frequency, mark the conflicts that contain it.
    # Hit conflicts cannot rule out that scan under this choice.
    masks = [0] * 23
    covered = []
    count = 0
    for i in keys:
        row = extra[i]
        block = 0
        for keep, _ in row["w"]:
            block |= 1 << count
            for j in range(23):
                if keep & (1 << j):
                    masks[j] |= 1 << count
            count += 1
        covered.append(block)
    result = {i: [] for i in keys}
    for k in range(5):
        best = len(keys) + 1
        opts = {}
        for ids in combinations(range(23), k):
            hit = 0
            for j in ids:
                hit |= masks[j]
            omitted = sum(1 << j for j in ids)
            misses = [i for i, h in zip(keys, covered) if h & ~hit]
            if k <= 2:
                for i, h in zip(keys, covered):
                    if k <= int(indiv[i]["minimum"]) and not (h & ~hit):
                        result[i].append(omitted)
            if len(misses) < best:
                best, opts = len(misses), {}
            if len(misses) == best:
                opts[omitted] = misses
        expected = {
            r["omit_hz"]: r["index_list"] for r in plans if int(r["budget"]) == k
        }
        found = {hz(freq, z): "|".join(map(str, v)) for z, v in opts.items()}
        assert expected == found
        for z, excluded in opts.items():
            for i in set(keys) - set(excluded):
                assert any(a | z == z for a, _ in extra[i]["p"])
        print(k, "budget, best", 1104 - best, "ties", len(opts))
    for i, candidates in result.items():
        assert set(candidates) <= {a for a, _ in extra[i]["p"]}
        assert (
            "|".join(hz(freq, m) for m in sorted(candidates))
            == indiv[i]["minimum_sets_hz"]
        )
        assert all(m.bit_count() == int(indiv[i]["minimum"]) for m in candidates)
        assert len(candidates) == int(indiv[i]["ties"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    audit()
