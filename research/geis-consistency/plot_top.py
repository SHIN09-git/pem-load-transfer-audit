"""Illustrate a certified joint obstruction and the distribution of required tolerances."""

import csv
import gzip
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle
from scipy.spatial import ConvexHull

from extrapolate import CUT, OBJECTIVES, PAIR, RESULTS, WITNESSES, T, offset, read


def main():
    with (RESULTS / "top_residuals.csv").open(encoding="utf8", newline="") as fp:
        rows = list(csv.DictReader(fp))
    with gzip.open(WITNESSES, "rt", encoding="utf8") as fp:
        rec = next(d for d in map(json.loads, fp) if d["index"] == 590)
    s = read()[590]
    assert (s.mea, s.phase, s.cycle) == ("PtNano", "GEIS_12A", 20)
    pts = np.array([offset(s, rec[k][0]) for k in OBJECTIVES], float) / T
    w = rec["joint"][1]
    a, b = [w[j] for j in PAIR]
    right = (
        (CUT + 1) * sum(map(abs, w))
        - CUT * (abs(a) + abs(b))
        - sum(x * y for x, y in zip(w, s.z))
    ) / T
    dark = "#173753"
    red = "#ab3c29"
    green = "#067468"
    fig, (ax, bx) = plt.subplots(
        1, 2, figsize=(11.6, 5.1), gridspec_kw={"width_ratios": [1.15, 1]}
    )
    fig.subplots_adjust(left=0.08, right=0.98, top=0.83, bottom=0.20, wspace=0.30)
    ax.set_title(
        "A    PtNano, 12 A, cycle 20", loc="left", weight="bold", fontsize=13, pad=12
    )
    ax.set(xlim=(-0.8, 0.145), ylim=(-0.65, 0.15))
    ax.add_patch(
        Rectangle(
            (-0.1, -0.1), 0.2, 0.2, facecolor="#ffe9df", edgecolor=red, lw=1.6, zorder=2
        )
    )
    ax.text(
        0,
        0.02,
        "Allowed\nbox",
        color=red,
        ha="center",
        va="center",
        size=9,
        weight="bold",
    )
    ax.fill(
        *pts[ConvexHull(pts).vertices].T, color="#cee9e3", ec=green, lw=1.3, zorder=2
    )
    ax.scatter(*pts.T, color=green, s=28, zorder=5)
    ax.text(
        -0.442, -0.309, "Feasible\nmixtures", ha="center", color=green, weight="bold"
    )
    x = np.array([-0.8, 0.15])
    ax.plot(x, (right - a * x) / b, ls="--", color=dark, lw=1.6, zorder=3)
    ax.text(-0.71, 0.117, "Separating line", color=dark, rotation=-18, va="center")
    ax.annotate(
        "Joint optimum\n≈ 0.13148 mΩ",
        pts[-1],
        xytext=(-0.245, -0.495),
        ha="left",
        color=dark,
        fontsize=9.5,
        arrowprops={"arrowstyle": "->", "lw": 1.1, "color": dark},
    )
    ax.set_xlabel("Real residual (mΩ)", labelpad=8)
    ax.set_ylabel("Imaginary residual (mΩ)", labelpad=7)
    ax.set_xticks([-0.8, -0.6, -0.4, -0.2, 0, 0.1])
    ax.set_yticks([-0.6, -0.4, -0.2, 0, 0.1])
    ax.set_aspect("equal", adjustable="box")
    bx.set_title(
        "B    Joint mismatch at 10,001 Hz",
        loc="left",
        weight="bold",
        fontsize=13,
        pad=12,
    )
    for phase, label, color, style in [
        ("GEIS_12A", "12 A", red, "-"),
        ("GEIS_1A", "1 A", dark, "--"),
    ]:
        v = sorted(float(q["joint_lb"]) for q in rows if q["phase"] == phase)
        n = len(v)
        bx.step(
            [0] + v + [2.6],
            np.r_[np.arange(n, -1, -1) * 100 / n, 0],
            where="post",
            color=color,
            lw=2.2,
            ls=style,
            label=f"{label}  (n = {n})",
        )
        bx.scatter(
            [0.1], [100 * sum(x > 0.1 for x in v) / n], color=color, s=36, zorder=4
        )
    bx.set(xlim=(0.005, 2.6), ylim=(-2, 102), xscale="log")
    bx.set_xticks(
        [0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1, 2],
        ["0.01", ".025", ".05", "0.1", ".25", "0.5", "1", "2"],
    )
    bx.axvline(0.1, color="#959eac", lw=1, zorder=0)
    bx.set_xlabel("Allowed deviation at the last frequency (mΩ)", labelpad=8)
    bx.set_ylabel("Scans above tolerance (%)", labelpad=7)
    bx.legend(loc="upper right", frameon=False)
    for a in (ax, bx):
        a.set_axisbelow(True)
        a.grid(color="#dfe6eb", lw=0.7)
        for spine in a.spines.values():
            spine.set_visible(False)
        a.tick_params(axis="both", which="both", length=0, pad=6, labelsize=9)
    fig.savefig(RESULTS / "top_extrapolation.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
