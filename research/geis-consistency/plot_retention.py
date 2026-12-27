"""Trade-off under one common offset and coverage with separate offsets."""

import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from spectra import RESULTS


def read(name):
    with (RESULTS / (name + ".csv")).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def main():
    rows = read("retention")
    x = np.array([int(r["lost"]) for r in rows])
    y = np.array([int(r["gained"]) for r in rows])
    assert len(x) == 79 and np.all(np.diff(x) > 0) and np.all(np.diff(y) > 0)
    dark = "#163958"
    green = "#007564"
    red = "#ab3c29"
    grey = "#dfe6eb"
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(11.7, 4.9), gridspec_kw={"width_ratios": [1.12, 1]}
    )
    fig.subplots_adjust(left=0.077, right=0.967, bottom=0.17, top=0.84, wspace=0.48)
    a.set_title(
        "A    One offset for all scans", fontsize=13, weight="bold", loc="left", pad=13
    )
    a.grid(color=grey, axis="y")
    a.set_axisbelow(True)
    a.set(xlim=(-4, 160), ylim=(-4, 221))
    a.step(x, y, where="post", lw=1.6, color=green)
    a.scatter(x, y, s=13, c=green, zorder=3)
    a.plot([0, 105], [110, 215], ls="--", color=dark, lw=1.25)
    a.scatter(x[y - x == 110], y[y - x == 110], s=33, c=red, zorder=4)
    a.text(24, 13, "No losses\n4 gains", color=green, fontsize=10)
    a.annotate(
        "Best net gain  +110",
        xy=(61, 171),
        xytext=(2, 205),
        arrowprops={"arrowstyle": "->", "lw": 1.1, "color": red},
        color=red,
        weight="bold",
    )
    a.text(154, 165, "199 gains\n154 losses", color=green, ha="right")
    a.set_xlabel("Allowed losses among 578 original fits", labelpad=9)
    a.set_ylabel("Maximum gains among 522 conflicts", labelpad=7)
    a.set_xticks([0, 30, 60, 90, 120, 150])
    a.set_yticks([0, 50, 100, 150, 200])
    b.set_title(
        "B    Coverage out of 1,104 scans",
        fontsize=13,
        weight="bold",
        loc="left",
        pad=13,
    )
    caps = {r["group"]: int(r["maximum"]) for r in read("offset")}
    labels = ["No offset", "All scans", "By load", "By MEA", "MEA × load", "Per scan"]
    values = [
        578,
        caps["all"],
        sum(v for k, v in caps.items() if k.startswith("GEIS_")),
        sum(v for k, v in caps.items() if "_" not in k and k != "all"),
        sum(v for k, v in caps.items() if "_GEIS_" in k),
        1100,
    ]
    assert values == [578, 688, 704, 721, 747, 1100]
    levels = np.arange(len(labels))[::-1]
    b.barh(levels, [1104] * 6, color="#edf2f5", height=0.55)
    b.barh(
        levels,
        values,
        height=0.55,
        color=["#708090", green, dark, dark, dark, "#708090"],
    )
    for z, v in zip(levels, values):
        b.text(
            v - 22, z, f"{v:,}", ha="right", va="center", weight="bold", color="white"
        )
    b.set_yticks(levels, labels)
    b.set_xlim(0, 1104)
    b.set_xticks([0, 250, 500, 750, 1000])
    b.set_xlabel("Compatible scans", labelpad=9)
    for ax in (a, b):
        ax.tick_params(axis="both", length=0, pad=7, labelsize=9.5)
        for spine in ax.spines.values():
            spine.set_visible(False)
    fig.savefig(RESULTS / "retention.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
