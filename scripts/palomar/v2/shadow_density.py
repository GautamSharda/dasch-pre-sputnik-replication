#!/usr/bin/env python3
"""Alternate null: train a plate-coordinate acceptance map on unshadowed plates."""

import json
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
import shadow_v2 as V
from geometry import tangent, deproject, unit


def run():
    v = pd.read_csv(V.DATA / "vasco_catalog_v2.0.0.csv")
    plate_counts = pd.read_csv(
        V.OUTPUT / "vasco_exposure_integrated_by_plate.csv", index_col=0
    )
    estimates = {}
    edges = np.linspace(-3, 3, 61)
    ctr = (edges[1:] + edges[:-1]) / 2
    x, y = np.meshgrid(ctr, ctr, indexing="ij")
    alldata = {}
    for i, g in v.groupby("Name"):
        p = V.TIM.loc[i]
        a, b = tangent(g.RA.to_numpy(), g.Dec.to_numpy(), p.ra_c, p.dec_c)
        ok = (np.abs(a) < 3) & (np.abs(b) < 3)
        ww = g.prob.to_numpy()[ok]
        a, b = a[ok], b[ok]
        hist = np.histogram2d(a, b, bins=[edges, edges])[0]
        whist = np.histogram2d(a, b, bins=[edges, edges], weights=ww)[0]
        alldata[i] = (hist, whist, ww, unit(*deproject(a, b, p.ra_c, p.dec_c)))
    safe = plate_counts[(plate_counts.O == 0) & (plate_counts.F == 0)].index
    for kind, k in [("raw", 0), ("weighted", 1)]:
        maps = np.array(
            [
                alldata[p][k] / alldata[p][k].sum()
                for p in safe
                if alldata[p][k].sum() > 0
            ]
        )
        m = gaussian_filter(maps.mean(axis=0), sigma=2)
        m /= m.sum()
        data = []
        for i in plate_counts[(plate_counts.O > 0) | (plate_counts.F > 0)].index:
            p = V.TIM.loc[i]
            hist, whist, w, d = alldata[i]
            W = w if k == 1 else np.ones(len(d))
            ds = V.sh.dark_dirs(d, p, V.sh.MAIN)
            gx = unit(*deproject(x.ravel(), y.ravel(), p.ra_c, p.dec_c))
            gs = V.sh.dark_dirs(gx, p, V.sh.MAIN)
            exp = (gs * m.ravel()).sum()
            np0 = (gs > 0).sum()
            data.append((i, ds @ W, W.sum(), exp, 1, np0))
        t = pd.DataFrame(
            data, columns=["plate", "O", "N", "F", "K", "support"]
        ).set_index("plate")
        e = V.summary(t[["O", "N", "F", "K"]], "matched", "density", V.TIM.ut)
        estimates[kind] = e
        print(
            kind,
            {
                n: e[n]
                for n in (
                    "observed",
                    "expected",
                    "ratio",
                    "shadow_support",
                    "night_boot95",
                    "loo_min",
                    "loo_max",
                    "top_shadow",
                )
            },
        )
        t.to_csv(V.OUTPUT / f"shadow_density_{kind}.csv")
    (V.OUTPUT / "shadow_density.json").write_text(json.dumps(estimates, indent=2))


if __name__ == "__main__":
    run()
