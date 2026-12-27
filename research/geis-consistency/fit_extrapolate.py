"""Search for top-frequency bounds. All decisions are rechecked by extrapolate.py."""

import argparse
import gzip
import json

import numpy as np
from scipy.optimize import linprog

from extrapolate import CUT, KEEP, OBJECTIVES, PAIR, WITNESSES, check, row_for, scans
from fit import encode, rays, reference, separate
from masking import project
from proof import D
from spectra import T

RETAIN = np.delete(np.arange(46), PAIR)


def program(y, r, grid, objective, slack):
    A = np.column_stack([np.r_[np.zeros(len(r)), r], rays(grid, r).T])
    if objective == "joint":
        coeff = np.zeros(46)
        coeff[list(PAIR)] = 1.0
        cost = np.zeros(A.shape[1] + 1)
        cost[-1] = 1.0
        B = np.column_stack((np.vstack((A, -A)), -np.r_[coeff, coeff]))
        pad = (1 - coeff) * (CUT / T - slack)
        rhs = np.r_[y + pad, -y + pad]
    else:
        j = PAIR[int(objective.startswith("im"))]
        sign = 1 if objective.endswith("lo") else -1
        cost = sign * A[j]
        B = np.vstack([A[RETAIN], -A[RETAIN]])
        rhs = np.r_[y[RETAIN], -y[RETAIN]] + CUT / T - slack
    n = len(rhs) // 2
    for method, tol in [
        ("highs-ds", 1.0e-9),
        ("highs-ds", 1.0e-8),
        ("highs-ipm", 1.0e-9),
    ]:
        sol = linprog(
            cost,
            B,
            rhs,
            method=method,
            options={
                "primal_feasibility_tolerance": tol,
                "dual_feasibility_tolerance": tol,
            },
        )
        if sol.success:
            d = sol.ineqlin.marginals
            v = d[:n] - d[n:]
            if objective == "joint":
                if sol.x[-1] < 1.0e-10:
                    # For zero distance any strictly polar functional with nonzero final weight works.
                    v = np.zeros(46)
                    v[PAIR[0]] = -1.0
                return sol.x, v
            w = np.zeros(46)
            w[RETAIN] = v
            w[j] = -sign
            return np.r_[sol.x, 0.0], w
    return None


def find(s, objective):
    sub = project(s, KEEP)
    r, test, mat = reference(s.freq)
    y = np.array(s.z) / T
    for size, slack in [(101, 3e-8), (241, 1e-7), (501, 3e-9), (1201, 3e-9)]:
        u = np.geomspace(1e-4, 1e4, size)
        grid = np.unique(np.r_[0.0, u / (1 + u), np.linspace(0, 1, size), 1.0])
        for _ in range(30):
            result = program(y, r, grid, objective, slack)
            if result is None:
                break
            x, w = result
            peaks = separate(w, r, test, mat, all_peaks=np.linalg.norm(w, 1) > 10)
            extra = [
                z for z, v in peaks if v > 1.0e-8 and np.min(abs(grid - z)) > 1.0e-11
            ]
            if not extra:
                for eps in (2.0e-8, 7.0e-8, 2.0e-7, 5.0e-7):
                    entry = encode(sub, x, grid, w[RETAIN], eps)
                    a = [round(float(q) * D) for q in w]
                    for i, v in zip(RETAIN, entry["w"], strict=True):
                        a[i] = v
                    record = [entry["p"], a]
                    try:
                        check(s, objective, record)
                        return record
                    except AssertionError:
                        pass
                extra = [
                    z
                    for z, v in peaks
                    if v >= -1e-7 and np.min(abs(grid - z)) > 1.0e-11
                ]
            if not extra:
                break
            grid = np.unique(np.r_[grid, extra])
    raise ArithmeticError(s.meta(), objective)


def main(count):
    items = scans()
    if count:
        items = [items[i] for i in np.linspace(0, len(items) - 1, count, dtype=int)]
    lines = []
    for k, (i, s, ok) in enumerate(items, 1):
        record = dict(index=i, **s.meta())
        for target in OBJECTIVES:
            record[target] = find(s, target)
        row = row_for(i, s, ok, record)
        lines.append(json.dumps(record, separators=(",", ":")))
        if count or k % 50 == 0:
            print(k, i, row["real"], row["imag"], row["joint_lb"], flush=True)
    if not count:
        WITNESSES.write_bytes(
            gzip.compress(("\n".join(lines) + "\n").encode("utf8"), mtime=0)
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--sample", type=int, default=0)
    main(cli.parse_args().sample)
