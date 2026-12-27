"""Search over the real correction plane. shift.py checks every decision."""

import gzip
import json
from itertools import product

import numpy as np
from scipy.optimize import linprog

from fit import encode, reference, separate, solve_columns
from fit_masking import decide
from masking import ALL, indices
from proof import lower, upper
from shift import (
    LIMIT,
    PROOF,
    T,
    center,
    groups,
    inside,
    load_records,
    outer,
    possible,
    shifted,
)


def deepest(keys, planes, hint):
    """Find high-depth points in an outer approximation, using doubles only to search."""
    h = max(len(planes[i]) for i in keys)
    arr = np.zeros((len(keys), h, 3))
    for j, i in enumerate(keys):
        arr[j, : len(planes[i])] = planes[i]
    n = np.abs(arr[:, :, :2]).sum(axis=2)
    arr /= np.maximum(n, 1)[:, :, None]
    a, b, c = arr.transpose(2, 0, 1)
    c /= T

    def margins(x, y):
        return np.max(a * x + b * y - c, axis=1)

    best = hint
    depth = int(np.sum(margins(*[v / T for v in hint]) <= 0))
    todo = [(0.0, 0.0, float(LIMIT) / T)]
    nodes = 0
    while todo:
        x, y, r = todo.pop()
        nodes += 1
        v = margins(x, y)
        if np.count_nonzero(v <= r + 1e-12) <= depth:
            continue
        current = np.count_nonzero(v <= 0)
        if current > depth:
            best, depth = (round(T * x), round(T * y)), int(current)
        if r < 1e-9:
            continue
        t = r / 2
        todo.extend((x + dx, y + dy, t) for dx, dy in product((-t, t), repeat=2))
    # Move into the interior of the current overlap before testing it.
    x, y = [v / T for v in best]
    hits = margins(x, y) <= 0
    if int(hits.sum()) == depth and depth:
        out = np.array([u[hits].ravel() for u in (a, b, c)]).T
        mat = np.column_stack((out[:, :2], np.abs(out[:, :2]).sum(axis=1)))
        good = mat[:, 2] > 0
        sol = linprog(
            [0.0, 0.0, -1.0], mat[good], out[good, 2], bounds=[(None, None)] * 3
        )
        if sol.success:
            proposal = tuple(round(float(v) * T) for v in sol.x[:2])
            if np.sum(margins(*[v / T for v in proposal]) <= 0) >= depth:
                best = proposal
    return best, depth, nodes


def refine(t):
    """Tighter pricing when a shifted scan lies very close to the cut."""
    r, test, mat = reference(t.freq)
    y = np.asarray(t.z) / T
    for size in (181, 401, 801):
        u = np.geomspace(1e-4, 1e4, size)
        grid = np.r_[0.0, u / (1 + u), 1.0]
        for _ in range(32):
            sol, w = solve_columns(y, r, grid)
            p = encode(t, sol, grid, w, 1e-8)["p"]
            if upper(t, p) <= T // 10 - 2:
                return True, p
            for eps in (2e-10, 1e-9, 3e-9, 1e-8):
                vec = encode(t, sol, grid, w, eps)["w"]
                try:
                    if lower(t, vec)[0] > T // 10:
                        return False, vec
                except AssertionError:
                    pass
            peaks = separate(w, r, test, mat, True)
            extra = [
                s for s, v in peaks if v > 1.0e-11 and np.min(abs(grid - s)) > 1.0e-12
            ]
            if not extra:
                break
            grid = np.unique(np.r_[grid, extra])
    raise ArithmeticError(t.meta(), sol[-1])


def oracle(s, b):
    t = shifted(s, b)
    try:
        ok, witness = decide(t, ALL)
        if ok:
            return True, witness
        mask, w = witness
        pad = [0] * 46
        js = indices(mask)
        for j, v in zip(js + [i + 23 for i in js], w, strict=True):
            pad[j] = v
        return False, pad
    except ArithmeticError:
        return refine(t)


def run():
    data, planes, points = load_records(False)
    record = {"p": [], "w": [], "centers": {}}
    for name, keys in groups(data).items():
        hint = (0, 0)
        for k in range(300):
            b, upper, nodes = deepest(keys, planes, hint)
            hit = [i for i in keys if possible(planes[i], *b, 0)]
            count = 0
            for i in hit:
                if inside(points[i], b):
                    count += 1
                    continue
                ok, item = oracle(data[i], b)
                if ok:
                    points[i].append(center(data[i], item))
                    record["p"].append((i, item))
                    assert inside(points[i], b)
                    count += 1
                else:
                    planes[i].append(outer(data[i], item))
                    record["w"].append((i, item))
                    assert not possible(planes[i], *b, 0)
            print(
                name,
                k,
                b,
                upper,
                count,
                nodes,
                len(record["p"]),
                len(record["w"]),
                flush=True,
            )
            if count >= upper:
                record["centers"][name] = b
                break
            hint = b
        else:
            raise ArithmeticError(name)
    PROOF.write_bytes(
        gzip.compress(json.dumps(record, separators=(",", ":")).encode("utf8"), mtime=0)
    )


if __name__ == "__main__":
    run()
