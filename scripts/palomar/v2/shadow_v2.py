#!/usr/bin/env python3
"""Independent read-only rerun using archived Set R and released VASCO plate IDs."""

import sys, json
from collections import defaultdict
import numpy as np
import pandas as pd
from inputs import audit as base, DATA, H, OUTPUT

sys.path.insert(0, str(H.parent / "analysis"))
import shadow as sh
from geometry import tangent, unit
from astropy.time import Time

SET = base.parse_setR()
P = pd.DataFrame(base.parse_plate_list()).set_index("plateID")
P["date"] = pd.to_datetime(P.date)
TIM = pd.read_csv(H / "plate_times_all.csv").set_index("plate")
TIM.ut = pd.to_datetime(TIM.ut, format="ISO8601")
NOM = pd.read_csv(H / "plate_times_nominal.csv").set_index("plate")
NOM.start = pd.to_datetime(NOM.start, format="ISO8601")
R = np.random.default_rng(10439)


def estimate(t, mode):
    Q = t.to_numpy(float)
    O, N, F, K = Q.T

    def div(a, b):
        with np.errstate(divide="ignore", invalid="ignore"):
            return a / b

    if mode == "pooled":
        E = N.sum(-1) * div(F.sum(-1), K.sum(-1))
    elif mode == "matched":
        E = (N * div(F, K)).sum(-1)
    return div(O.sum(-1), E), E


def summary(t, mode, time, plate_dates, with_intervals=True):
    o, n, f, k = t.columns
    if mode == "matched":
        t = t.loc[(t[n] > 0) & (t[f] / t[k] > 0.001) & (t[f] / t[k] < 0.98)]
    v, e = estimate(t, mode)
    q = t.to_numpy(float)
    out = {
        "observed": float(t[o].sum()),
        "N": float(t[n].sum()),
        "expected": float(e),
        "ratio": float(v),
        "plates": len(t),
        "control_dark": float(t[f].sum()),
        "controls": float(t[k].sum()),
        "shadow_support": int((t[f] > 0).sum()),
        "top_plate": str(t[o].idxmax()),
    }
    if not with_intervals:
        return out
    near = t[f].gt(0) | t[o].gt(0)
    out["top_shadow"] = {
        str(i): round(float(x), 4) for i, x in t[o].nlargest(6).items()
    }
    out["support_nights"] = int(plate_dates.reindex(t.index[near]).nunique())
    for label, index in [
        ("plate", t.index),
        ("night", plate_dates.reindex(t.index).dt.floor("D")),
    ]:
        labs = pd.Series(np.asarray(index), index=t.index)
        groups = list(labs.groupby(labs).groups.values())
        g = np.array([t.loc[i].to_numpy().sum(axis=0) for i in groups])
        bootidx = R.integers(len(g), size=(16000, len(g)))
        B = g[bootidx]
        if mode == "pooled":
            b = B.sum(axis=1)
            x = b[:, 0] * b[:, 3] / (b[:, 1] * np.maximum(b[:, 2], 1e-12))
            x[b[:, 2] == 0] = np.nan
        else:
            # Sum per-plate matched expectations within each resampled night, not a new pooled comparison.
            ee = np.array(
                [np.sum(t.loc[i, n] * t.loc[i, f] / t.loc[i, k]) for i in groups]
            )
            x = B[:, :, 0].sum(1) / ee[bootidx].sum(1)
        out[label + "_boot95"] = np.nanquantile(x, [0.025, 0.975]).tolist()
        out[label + "_valid"] = int(np.isfinite(x).sum())
    loo = {str(i): float(estimate(t.drop(i), mode)[0]) for i in t.index}
    out["loo_by_plate"] = loo
    out["loo_min"] = min(loo.items(), key=lambda x: x[1])
    out["loo_max"] = max(loo.items(), key=lambda x: x[1])
    for i in ("08L9", "XE422", out["top_plate"]):
        if i in loo:
            out["omit_" + i] = loo[i]
    return out


def sample_setr():
    pn = P[P.dec >= -4].copy()
    assigned = defaultdict(list)
    multi = 0
    for ra, dec in SET:
        dx = (ra - pn.ra.to_numpy() + 180) % 360 - 180
        dx *= np.cos(np.deg2rad(pn.dec.to_numpy()))
        dy = dec - pn.dec.to_numpy()
        ok = (np.abs(dx) <= 3.35) & (np.abs(dy) <= 3.35)
        multi += int(ok.sum() > 1)
        if ok.any():
            k = pn.index[ok][np.argmin(np.hypot(dx[ok], dy[ok]))]
            assigned[k].append((ra, dec, 1))
    print(
        "Set R matches:",
        sum(map(len, assigned.values())),
        "multiple footprint matches:",
        multi,
    )
    grid = {}
    for i, p in pn.iterrows():
        x, y = np.meshgrid(np.arange(-5, 6) * 0.6, np.arange(-5, 6) * 0.6)
        grid[i] = np.column_stack(
            (
                (p.ra + x.ravel() / max(0.05, np.cos(np.deg2rad(p.dec)))) % 360,
                np.clip(p.dec + y.ravel(), -89.9, 89.9),
            )
        )
    return pn, assigned, grid


def sharp(d, t, frame="geo", angle=8.69):
    t = np.datetime64(t, "ns")
    obs, sun, axis = sh._at(int(t.astype("int64")))
    s = sh.orbit_point(d, t, sh.Shadow(frame))
    return (s @ axis) / 42164 > np.cos(np.deg2rad(angle))


def row_eq(t, catalog, control):
    for k, a in catalog.items():
        if len(a):
            assert np.asarray(a).shape[1] == 3
    for k, a in control.items():
        assert a.shape[1] == 2


def calc(plates, catalog, controls, method):
    row_eq(plates, catalog, controls)
    rows = []
    for i, p in plates.iterrows():
        a = np.asarray(catalog.get(i, np.empty((0, 3))))
        c = np.asarray(controls[i])
        ts = p["ut"]
        nt = len(a)
        xyz = np.concatenate((a[:, :2], c))
        if method == "legacy":
            dark = np.array(
                [base.in_3d_geo_shadow(r, d, p["jd"]) for r, d in xyz], float
            )
        else:
            d = unit(xyz[:, 0], xyz[:, 1])
            if method == "integrated":
                # Conservative prefilter: GEO shadow radius <9.1 deg, topocentric
                # parallax <8.8 deg, time variation well below the remaining 7 deg.
                axis = sh._at(int(np.datetime64(ts, "ns").astype("int64")))[2]
                dark = (
                    sh.dark_dirs(d, p, sh.Shadow(nt=21))
                    if (d @ axis > np.cos(np.deg2rad(25))).any()
                    else np.zeros(len(d))
                )
            else:
                dark = sharp(d, ts, frame=method).astype(float)
        w = a[:, 2]
        D = dark[:nt]
        C = dark[nt:]
        rows.append((D.sum(), len(D), C.sum(), len(C), D @ w, w.sum()))
    return pd.DataFrame(
        rows, index=plates.index, columns=["O", "N", "F", "K", "Ow", "Nw"]
    )


def record(output, label, t, dates, weighted=True):
    t.to_csv(OUTPUT / f"{label}_by_plate.csv")
    print(label, flush=True)
    output[label] = {}
    for kind in ("raw", "weighted") if weighted else ("raw",):
        x = t[["O", "N", "F", "K"]] if kind == "raw" else t[["Ow", "Nw", "F", "K"]]
        d = {s: summary(x, s, label, dates) for s in ("pooled", "matched")}
        output[label][kind] = d
        for s in d:
            print(
                kind,
                s,
                {
                    k: d[s].get(k)
                    for k in (
                        "observed",
                        "expected",
                        "ratio",
                        "support_nights",
                        "shadow_support",
                        "night_boot95",
                        "omit_08L9",
                        "omit_XE422",
                        "loo_min",
                        "loo_max",
                    )
                },
                flush=True,
            )


def run():
    out = {}
    pn, assigned, grid = sample_setr()
    t = calc(pn, assigned, grid, "legacy")
    record(out, "setr_decimal_start", t, pn.date, False)
    part = pn[pn.region.isin(TIM.index)].copy()
    part = part.drop(columns="ut").join(TIM[["ut", "exp"]], on="region")
    assert part.ut.notna().all()
    print(
        "Set R Hill subset plates, objects:",
        len(part),
        sum(len(assigned.get(i, [])) for i in part.index),
    )
    t = calc(part, assigned, grid, "legacy")
    record(out, "setr_hill_subset_decimal_start", t, part.date, False)
    t = calc(part, assigned, grid, "integrated")
    record(out, "setr_hill_subset_integrated", t, part.ut, False)
    v = pd.read_csv(DATA / "vasco_catalog_v2.0.0.csv")
    c = pd.read_csv(DATA / "alina_control_sample_v2.0.0.csv")
    assert (
        len(v) == 107875
        and v.Name.nunique() == 635
        and c.Name.nunique() == 635
        and c.groupby("Name").size().eq(100).all()
    )
    vt = v.groupby("Name").NEW_UT.first()
    assert vt.eq(c.groupby("Name").true_ut.first()).all() and set(vt.index) == set(
        TIM.index
    )
    v["Weight"] = v.prob
    v["Top"] = v.prob >= v.prob.quantile(0.9)
    vp = TIM.copy()
    vp["ut"] = pd.to_datetime(vt, format="ISO8601")
    ctl = {i: p[["RA", "Dec"]].to_numpy() for i, p in c.groupby("Name")}
    for name, source, method in [
        ("vasco_geo_corrected_start", vp, "geo"),
        ("vasco_topo_corrected_start", vp, "topo"),
        ("vasco_exposure_integrated", TIM, "integrated"),
    ]:
        cats = {i: p[["RA", "Dec", "Weight"]].to_numpy() for i, p in v.groupby("Name")}
        t = calc(source, cats, ctl, method)
        record(out, name, t, source.ut)
    for name, sub in [
        ("vasco_central_integrated", v),
        ("vasco_top_decile_integrated", v[v.Top]),
    ]:
        ca = {}
        for i, p in sub.groupby("Name"):
            h = TIM.loc[i]
            xi, eta = tangent(p.RA.to_numpy(), p.Dec.to_numpy(), h.ra_c, h.dec_c)
            if name.startswith("vasco_central"):
                p = p[(np.abs(xi) < 3) & (np.abs(eta) < 3)]
            ca[i] = p[["RA", "Dec", "Weight"]].to_numpy()
        ct = (
            ctl
            if "central" not in name
            else {
                i: a[(np.abs(x) < 3) & (np.abs(y) < 3)]
                for i, a in ctl.items()
                for x, y in [
                    tangent(a[:, 0], a[:, 1], TIM.loc[i, "ra_c"], TIM.loc[i, "dec_c"])
                ]
            }
        )
        t = calc(TIM, ca, ct, "integrated")
        record(out, name, t, TIM.ut, False)
    (OUTPUT / "shadow.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    run()
