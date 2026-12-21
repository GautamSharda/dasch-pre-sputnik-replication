"""Render the v2 figures from the archived tables and DSS red cutouts, offline."""
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from astropy.io import fits

matplotlib.use("Agg")
from matplotlib import pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
TABLES = ROOT / "data" / "v2"
FIGURES = ROOT / "figures" / "v2"
INK = "#172c3a"


def forest(axis, title, rows, color, limits, ticks):
    axis.axvline(1, ls="--", lw=1.2, color="#88959c")
    for y, (label, estimate, low, high) in enumerate(rows):
        axis.plot([low, high], [y, y], color=color, lw=2, solid_capstyle="round")
        axis.plot(estimate, y, "o", color=color, mec="white", ms=8)
        axis.text(1.025, y, f"{estimate:.2f}  ({low:.2f}–{high:.2f})", color=INK,
                  transform=axis.get_yaxis_transform(), va="center", fontsize=10)
    axis.set_yticks(range(len(rows)), [r[0] for r in rows])
    axis.set_ylim(len(rows) - 0.45, -0.6)
    axis.set_xscale("log")
    axis.set_xticks(ticks, [f"{t:g}" for t in ticks])
    axis.set_xlim(limits)
    axis.minorticks_off()
    axis.spines[:].set_visible(False)
    axis.grid(axis="x", color="#dde3e7", lw=0.6)
    axis.set_axisbelow(True)
    axis.tick_params(length=0, colors=INK, pad=8)
    axis.set_title(title, loc="left", color=INK, fontweight="bold", fontsize=12, pad=10)


def ratios():
    rates = pd.read_csv(TABLES / "rates.csv", index_col="window").loc["US_days_0_2"]
    models = pd.read_csv(TABLES / "models.csv").query("specification == 'year_factors' and family == 'NB2'")
    rows = [("US days 0–2, per plate", rates.per_plate, rates.plate_low, rates.plate_high),
            ("US days 0–2, per minute", rates.per_minute, rates.minute_low, rates.minute_high)]
    for label, name in [("US days 0–2, adjusted", "US_days_0_2"), ("US 0–72 h, adjusted", "US_hours_0_72"),
                        ("US ±1 day, adjusted", "US_days_pm1"), ("Worldwide ±1 day, adjusted", "published_pm1")]:
        row = models.set_index("window").loc[name]
        rows.append((label, row.adjusted, row.low, row.high))

    fig, axes = plt.subplots(2, 1, figsize=(9.2, 7.2), gridspec_kw={"height_ratios": [6, 7]})
    fig.subplots_adjust(left=0.32, right=0.77, hspace=0.43, top=0.925, bottom=0.06)
    forest(axes[0], "A   Nuclear windows · count ratios", rows, "#17598a", (0.62, 1.75), [0.7, 0.85, 1, 1.25, 1.5])

    shadow = pd.read_csv(TABLES / "shadow.csv").set_index(["sample", "contrast"])
    rows = []
    for label, sample, contrast in [
        ("Pooled, all plates", "integrated", "pooled"),
        ("Pooled, omit XE472 + XE532", "minus_XE472_XE532", "pooled"),
        ("Within, all partial plates", "integrated", "within"),
        ("Within, six plates", "resolved", "within"),
        ("Within, six minus XE415", "resolved_minus_XE415", "within"),
        ("Central crop, uniform grid", "central_flat", "within"),
        ("Central crop, density map", "central_density", "within"),
    ]:
        row = shadow.loc[sample, contrast]
        rows.append((label, row.ratio, row.low, row.high))
    forest(axes[1], "B   Earth shadow · observed / expected", rows, "#006c61",
           (0.10, 3.0), [0.125, 0.25, 0.5, 1, 2])
    fig.savefig(FIGURES / "palomar_ratios.png", dpi=180, facecolor="white")
    plt.close(fig)


def cutouts():
    audit = pd.read_csv(TABLES / "cutouts.csv", dtype={"plate": str})
    # One example per red plate. Preserve the historical misclassified field
    # and show two targets with zero modeled obscuration for comparison.
    targets = audit.drop_duplicates("plate")
    fig, axes = plt.subplots(1, len(targets), figsize=(9.2, 2.9))
    fig.subplots_adjust(left=0.02, right=0.98, wspace=0.1, top=0.72, bottom=0.02)
    for axis, target in zip(axes, targets.itertuples()):
        data = fits.getdata(ROOT / "data" / "palomar" / "dss_cutouts" / target.file)
        centre = np.median(data)
        scale = 1.4826 * np.median(abs(data - centre))
        axis.imshow(data, cmap="gray_r", origin="lower", interpolation="nearest",
                    vmin=centre - 1.5 * scale, vmax=centre + 8 * scale)
        axis.set_title(f"{target.plate} / {target.region}\n{target.obscuration:.1%} obscured",
                       fontsize=10, color=INK)
        axis.set_axis_off()
    fig.savefig(FIGURES / "red_targets.png", dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    FIGURES.mkdir(parents=True, exist_ok=True)
    ratios()
    cutouts()
