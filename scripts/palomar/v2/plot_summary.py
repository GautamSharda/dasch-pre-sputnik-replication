#!/usr/bin/env python3
"""Draw the revised figure from checked-in machine-readable results only."""

import json
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[3]
DATA = Path(os.environ.get("PALOMAR_OUTPUT", ROOT / "data/palomar/v2"))


def load(name):
    return json.loads((DATA / f"{name}.json").read_text())


def panel(ax, title, rows, limits, note):
    ax.set_title(title, loc="left", fontsize=15, fontweight="bold", pad=14)
    ax.axvline(1, color="#606875", lw=1, linestyle="--")
    for y, (name, r, bounds, colour) in zip(range(len(rows) - 1, -1, -1), rows):
        lo, hi = bounds
        ax.plot([lo, hi], [y, y], color=colour, lw=2, marker="|", markersize=9)
        ax.scatter(
            r, y, s=72, color=colour, zorder=2, edgecolors="white", linewidth=0.7
        )
        ax.annotate(
            f"{r:.2f}",
            (r, y),
            xytext=(8, 7),
            textcoords="offset points",
            fontsize=10,
            color=colour,
        )
    ax.set_yticks(range(len(rows) - 1, -1, -1), [x[0] for x in rows], fontsize=10)
    ax.set_ylim(-0.65, len(rows) - 0.25)
    ax.set_xlim(*limits)
    ax.set_xlabel(note, loc="left", fontsize=9, labelpad=8)
    ax.tick_params(axis="y", length=0, pad=7)
    ax.grid(axis="x", color="#e3e7ed", lw=0.75)
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#b0b7c1")


def main():
    shadow, density, nuc = (load(x) for x in ("shadow", "shadow_density", "nuclear"))
    geom = shadow["vasco_exposure_integrated"]["raw"]
    colors = ["#285b93", "#08796c", "#8a4b0e"]
    shape = [
        (name, val["ratio"], val["night_boot95"], color)
        for name, val, color in zip(
            (
                "Pooled",
                "Partly shadowed, same-plate controls",
                "Partly shadowed, density map",
            ),
            (geom["pooled"], geom["matched"], density["raw"]),
            colors,
        )
    ]
    test = nuc["us_hill_post"]
    nights = [
        (name, val["nb_rr"], val["nb_month_cluster95"], color)
        for name, val, color in zip(
            (
                "US day 0–2, all catalog plates",
                "US day 0–2, sunlit sensitivity",
                "US ±1 day, all catalog plates",
            ),
            (
                test["adj_raw"],
                test["sunlit_plate_sensitivity"]["adj_raw"],
                nuc["us_hill_symmetric"]["adj_raw"],
            ),
            colors,
        )
    ]
    fig, ax = plt.subplots(2, 1, figsize=(10.5, 6.3))
    fig.subplots_adjust(top=0.83, right=0.95, left=0.35, bottom=0.13, hspace=0.92)
    fig.text(
        0.065,
        0.952,
        "Palomar POSS-I: adjusted estimates and sensitivity",
        fontsize=21,
        fontweight="bold",
        color="#182338",
    )
    fig.text(
        0.067,
        0.905,
        "VASCO v2.0.0 red-plate catalog • 107,875 candidate positions, 635 released plates",
        fontsize=11,
        color="#475469",
    )
    panel(
        ax[0],
        "A. Candidate frequency in the modeled GEO shadow",
        shape,
        (0, 2),
        "Observed / expected  •  bars: exploratory 95% observing-night bootstrap",
    )
    panel(
        ax[1],
        "B. Candidate counts near US test dates",
        nights,
        (0.5, 1.6),
        "Adjusted count-rate ratio  •  bars: 95% intervals clustered by calendar month",
    )
    fig.text(
        0.065,
        0.025,
        "A: within-plate tests do not measure uniform whole-plate suppression; few nights support the shadow fits.",
        fontsize=8.8,
        color="#475469",
    )
    fig.savefig(ROOT / "figures" / "fig5_palomar_v2.png", dpi=190)


if __name__ == "__main__":
    main()
