"""Price missing cuts in a two-count relaxation. Verification uses pareto.py."""

import gzip
import json
from itertools import product

import numpy as np
from scipy.optimize import linprog

from fit_shift import oracle
from pareto import FILE, setup
from shift import LIMIT, T, center, inside, outer, possible


def front(keys, planes, old, previous):
    keys = sorted(keys, key=lambda i: i not in old)
    h = max(len(planes[i]) for i in keys)
    arr = np.zeros((len(keys), h, 3))
    for j, i in enumerate(keys):
        arr[j, : len(planes[i])] = planes[i]
    n = np.abs(arr[:, :, :2]).sum(axis=2)
    arr /= np.maximum(n, 1)[:, :, None]
    a, b, c = arr.transpose(2, 0, 1)
    c /= T

    def counts(ids):
        d = int(ids[: len(old)].sum())
        return d, int(ids.sum()) - d

    known = np.full(len(old) + 1, -1, int)
    picks = {}

    def consider(n, m, x, y):
        if known[n] < m:
            picks[n, m] = (x, y)
            known[: n + 1] = np.maximum(known[: n + 1], m)

    for (n, m), v in previous.items():
        consider(n, m, v[0] / T, v[1] / T)
    for x in np.arange(-0.2, 0.25, 0.025):
        for y in np.arange(-0.05, 0.46, 0.025):
            consider(*counts(np.max(a * x + b * y - c, axis=1) <= 0), x, y)
    stack = [(0.0, 0.0, LIMIT / T)]
    nodes = 0
    while stack:
        x, y, r = stack.pop()
        nodes += 1
        v = np.max(a * x + b * y - c, axis=1)
        n, m = counts(v <= r + 1e-12)
        if known[n] >= m:
            continue
        consider(*counts(v <= 0), x, y)
        if known[n] >= m or r < 1e-9:
            continue
        z = r / 2
        stack.extend((x + dx, y + dy, z) for dx, dy in product((-z, z), repeat=2))
    out = {}
    for (n, m), (x, y) in picks.items():
        if m < known[n] or (n < len(old) and known[n + 1] >= m):
            continue
        if (n, m) in previous:
            out[n, m] = previous[n, m]
            continue
        ids = np.max(a * x + b * y - c, axis=1) <= 0
        coeff = np.array([t[ids].ravel() for t in (a, b, c)]).T
        mat = np.column_stack([coeff[:, :2], np.abs(coeff[:, :2]).sum(axis=1)])
        good = mat[:, 2] > 0
        sol = linprog(
            [0.0, 0.0, -1.0],
            mat[good],
            coeff[good, 2],
            bounds=[(None, None)] * 3,
            options={
                "primal_feasibility_tolerance": 1e-10,
                "dual_feasibility_tolerance": 1e-10,
            },
        )
        if sol.success:
            x, y = sol.x[:2]
        out[n, m] = (round(float(x) * T), round(float(y) * T))
    return out, nodes


def run():
    data, planes, points, old = setup(False)
    record = {"p": [], "w": []}
    prev = {}
    for k in range(50):
        opts, nodes = front(list(data), planes, old, prev)
        print(
            "round",
            k,
            "nodes",
            nodes,
            "pairs",
            len(opts),
            "known",
            len(prev),
            flush=True,
        )
        queries = 0
        for pair, b in sorted(opts.items(), reverse=True):
            if pair in prev:
                continue
            hit = [i for i in data if possible(planes[i], *b, 0)]
            if (sum(i in old for i in hit), sum(i not in old for i in hit)) != pair:
                continue
            # If a cut invalidates this count, re-optimize the overlap.
            failed = False
            for i in hit:
                if inside(points[i], b):
                    continue
                queries += 1
                ok, item = oracle(data[i], b)
                if ok:
                    points[i].append(center(data[i], item))
                    record["p"].append((i, item))
                    assert inside(points[i], b)
                else:
                    planes[i].append(outer(data[i], item))
                    record["w"].append((i, item))
                    assert not possible(planes[i], *b, 0)
                    failed = True
            if not failed:
                prev[pair] = b
        print(
            "queries",
            queries,
            "primal",
            len(record["p"]),
            "dual",
            len(record["w"]),
            flush=True,
        )
        if set(opts) <= set(prev):
            record["achieved"] = [(n, m, prev[n, m]) for n, m in sorted(opts)]
            FILE.write_bytes(
                gzip.compress(
                    json.dumps(record, separators=(",", ":")).encode("utf8"), mtime=0
                )
            )
            return
        if not queries:
            raise ArithmeticError(set(opts) - set(prev))
    raise ArithmeticError("insufficient cuts")


if __name__ == "__main__":
    run()
