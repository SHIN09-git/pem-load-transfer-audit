"""Paired high-minus-low discrepancy by cycle and across tolerances."""

import csv
from collections import defaultdict

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from spectra import RESULTS


def main():
    with (RESULTS / "prefix.csv").open(encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f))
    pairs = defaultdict(dict)
    for r in rows:
        pairs[r["mea"], r["cycle"]][r["phase"]] = np.array(
            [
                (float(r["full_lower"]) + float(r["full_upper"])) / 2,
                (float(r["lower_mohm"]) + float(r["upper_mohm"])) / 2,
            ]
        )
    assert len(pairs) == 552
    colors = ["#26598b", "#a53f2d", "#007664", "#82508b"]
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(11.8, 5.1), gridspec_kw={"width_ratios": [1.12, 1]}
    )
    fig.subplots_adjust(left=0.078, bottom=0.255, right=0.975, top=0.83, wspace=0.32)
    for ax in (a, b):
        ax.set_axisbelow(True)
        ax.grid(color="#e0e7ed", lw=0.75)
        ax.tick_params(axis="both", which="both", length=0, pad=6, labelsize=9)
        for spine in ax.spines.values():
            spine.set_visible(False)
    a.set_title(
        "A    Paired mismatch, 12 A minus 1 A",
        loc="left",
        fontsize=13,
        weight="bold",
        pad=14,
    )
    a.set_xscale("asinh", linear_width=0.03)
    a.set_yscale("asinh", linear_width=0.008)
    a.axhline(0, color="#485d70", lw=1)
    a.axvline(0, color="#485d70", lw=1)
    groups = ["PtC", "PtBlack", "PtNano", "Reference"]
    vals = []
    for i, name in enumerate(groups):
        pts = np.array(
            [d["GEIS_12A"] - d["GEIS_1A"] for (m, c), d in pairs.items() if m == name]
        )
        vals.extend(pts)
        a.scatter(
            *pts.T,
            color=colors[i],
            s=14,
            edgecolors="none",
            alpha=0.78,
            label="Pt/C" if i == 0 else name,
        )
    x, y = np.array(vals).T
    print(min(x), max(x), min(y), max(y))
    for sx, sy, u, v in [
        (-1, 1, 0.09, 0.91),
        (1, 1, 0.91, 0.91),
        (-1, -1, 0.09, 0.08),
        (1, -1, 0.91, 0.08),
    ]:
        n = np.count_nonzero((sx * x > 0) & (sy * y > 0))
        a.text(
            u,
            v,
            str(n),
            transform=a.transAxes,
            weight="bold",
            fontsize=12,
            ha="center",
            va="center",
            bbox={
                "boxstyle": "round,pad=.22",
                "facecolor": "white",
                "alpha": 0.92,
                "edgecolor": "none",
            },
        )
    a.set_xticks(
        [-0.9, -0.2, -0.05, 0, 0.05, 0.2, 0.9],
        ["−0.9", "−0.2", "−0.05", "0", "0.05", "0.2", "0.9"],
    )
    a.set_yticks(
        [-0.1, -0.03, -0.01, 0, 0.01, 0.03, 0.1],
        ["−0.1", "−0.03", "−0.01", "0", "0.01", "0.03", "0.1"],
    )
    a.set_xlabel("All 23 frequencies (mΩ)", labelpad=8)
    a.set_ylabel("First 22 frequencies (mΩ)", labelpad=7)
    a.legend(
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.37),
        ncol=4,
        fontsize=8.7,
        columnspacing=1.0,
        handletextpad=0.15,
    )
    b.set_title(
        "B    Scans compatible at each tolerance",
        loc="left",
        weight="bold",
        fontsize=13,
        pad=14,
    )
    b.set(xscale="log", xlim=(0.004, 1.1), ylim=(-12, 1130))
    for k, label, c in [
        ("full_upper", "All 23", colors[0]),
        ("upper_mohm", "First 22", colors[2]),
    ]:
        z = sorted(float(r[k]) for r in rows)
        b.step(
            [0.0001] + z + [2],
            np.r_[0, np.arange(1, len(z) + 1), len(z)],
            where="post",
            color=c,
            lw=2,
            label=label,
        )
        b.scatter([0.1], [sum(v <= 0.1 for v in z)], s=35, color=c, zorder=4)
    b.axvline(0.1, lw=1, color="#7c8993", zorder=0)
    b.set_xticks(
        [0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1],
        [".005", ".01", ".025", ".05", "0.1", ".25", "0.5", "1"],
    )
    b.set_yticks(
        [0, 250, 500, 750, 1000, 1104], ["0", "250", "500", "750", "1,000", "1,104"]
    )
    b.set_xlabel("Allowed deviation per component (mΩ)", labelpad=8)
    b.set_ylabel("Scans with a feasible model", labelpad=8)
    b.legend(loc="lower right", frameon=False)
    fig.savefig(RESULTS / "prefix.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
