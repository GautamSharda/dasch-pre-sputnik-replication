#!/usr/bin/env python3
"""Schedule and count audits on independent analysis copies. UTC dates unless named otherwise."""

import json
import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency
import statsmodels.api as sm
from statsmodels.discrete.discrete_model import NegativeBinomial
from inputs import audit as base, DATA, H, OUTPUT
from shadow_v2 import sample_setr, TIM, NOM

START = pd.Timestamp("1949-11-19")
END = pd.Timestamp("1957-04-28")
DAYS = pd.date_range(START, END)
R = np.random.default_rng(10)


def exposed(d, tests, shifts):
    wd = np.unique(
        np.ravel(
            np.asarray(tests, dtype="datetime64[D]")[:, None]
            + np.array(shifts).astype("timedelta64[D]")
        )
    )
    return np.isin(np.asarray(d, dtype="datetime64[D]"), wd)


def ratio(y, n, m):
    return (y[m].sum() / n[m].sum()) / (y[~m].sum() / n[~m].sum())


def schedule(plates, tests, window):
    day = np.asarray(plates.time.dt.floor("D"))
    m = exposed(DAYS, tests, window)
    obs = np.isin(DAYS, day)
    a, b, c, d = int(obs[m].sum()), int(m.sum()), int(obs[~m].sum()), int((~m).sum())
    return dict(
        in_obs=a,
        in_days=b,
        out_obs=c,
        out_days=d,
        rr=ratio(obs, np.ones(len(obs)), m),
        p_pearson=chi2_contingency([[a, b - a], [c, d - c]], correction=False).pvalue,
    )


def count_table(grp, tests, shifts, col, date="time", unique_nights=None):
    dt = grp[date].dt.floor("D")
    m = exposed(dt, tests, shifts)
    y = grp[col].to_numpy(float)
    n = np.ones(len(y))
    near_day = exposed(
        pd.DatetimeIndex(unique_nights if unique_nights is not None else dt.unique()),
        tests,
        shifts,
    )
    tab = dict(
        in_candidates=y[m].sum(),
        out_candidates=y[~m].sum(),
        in_plates=int(m.sum()),
        out_plates=int((~m).sum()),
        in_nights=int(near_day.sum()),
        out_nights=int((~near_day).sum()),
        plate_ratio=ratio(y, n, m),
        night_ratio=(y[m].sum() / near_day.sum()) / (y[~m].sum() / (~near_day).sum()),
    )
    # Calendar month bootstrap keeps nights and plates together and retains within-month campaign bunching.
    mkey = dt.dt.to_period("M")
    block = (
        pd.DataFrame({"in_y": y * m, "out_y": y * ~m, "in_n": m, "out_n": ~m})
        .groupby(np.asarray(mkey))
        .sum()
        .to_numpy()
    )
    draws = block[R.integers(len(block), size=(20000, len(block)))].sum(1)
    valid = (draws[:, 2] > 0) & (draws[:, 3] > 0) & (draws[:, 1] > 0)
    draws = draws[valid]
    b = (draws[:, 0] / draws[:, 2]) / (draws[:, 1] / draws[:, 3])
    tab["per_plate_month_boot95"] = np.quantile(
        b[np.isfinite(b)], [0.025, 0.975]
    ).tolist()
    tab["valid_month_boot_draws"] = int(valid.sum())
    return tab


def get_gal(ra, dec):
    r, d = np.deg2rad(ra), np.deg2rad(dec)
    p, q = np.deg2rad(192.85948), np.deg2rad(27.12825)
    return np.rad2deg(
        np.arcsin(np.sin(d) * np.sin(q) + np.cos(d) * np.cos(q) * np.cos(r - p))
    )


def make_design(grp):
    day = grp.time.dt.floor("D")
    phi = 2 * np.pi * day.dt.dayofyear.to_numpy() / 365.25
    ra = np.deg2rad(grp.ra_c.to_numpy())
    dec = grp.dec_c.to_numpy() / 45
    gal = np.abs(get_gal(grp.ra_c, grp.dec_c).to_numpy()) / 45
    z = pd.DataFrame(
        {
            "sin_ra": np.sin(ra),
            "cos_ra": np.cos(ra),
            "dec": dec,
            "dec2": dec**2,
            "gal": gal,
            "gal2": gal**2,
            "season_sin": np.sin(phi),
            "season_cos": np.cos(phi),
            "completeness": grp.completeness.to_numpy(),
            "fwhm": np.log(grp.fwhm_arcsec.to_numpy()),
        }
    )
    yr = pd.get_dummies(
        day.dt.year, prefix="year", drop_first=True, dtype=float
    ).reset_index(drop=True)
    return sm.add_constant(pd.concat([z, yr], axis=1)).to_numpy()


def adjusted(grp, tests, shifts, col="n", date="time"):
    X = make_design(grp)
    y = grp[col].to_numpy()
    off = np.log(grp.exp.to_numpy() / 45)
    d = grp[date].dt.floor("D")
    m = exposed(d, tests, shifts)
    mo = d.dt.to_period("M").astype(str)
    full = np.column_stack([X, m.astype(float)])
    f = NegativeBinomial(y, full, offset=off).fit(
        method="bfgs",
        maxiter=600,
        disp=False,
        cov_type="cluster",
        cov_kwds={"groups": mo.to_numpy()},
    )
    theta = float(np.exp(f.params[-2]))
    ci = np.exp(f.conf_int()[-2]).tolist()
    a = NegativeBinomial(y, X, offset=off).fit(method="bfgs", maxiter=600, disp=False)
    E = a.predict()
    adj0 = ratio(y, E, m)
    clear = ~exposed(d, tests, range(-14, 15))
    options = []
    for year in (-5, -4, -3, -2, -1, 1, 2, 3, 4, 5):
        for days in range(-60, 61):
            zz = exposed(d, tests, np.array(shifts) + year * 365 + days) & clear
            if 0.7 * m.sum() <= zz.sum() <= 1.3 * m.sum():
                options.append(ratio(y, E, zz))
    ap = np.asarray(options)
    p = (1 + np.sum(ap >= adj0)) / (len(ap) + 1)
    return dict(
        nb_rr=theta,
        nb_month_cluster95=ci,
        nb_p=float(f.pvalues[-2]),
        nb_converged=bool(f.mle_retvals["converged"]),
        dispersion=f.params[-1],
        pointing_expected_rr=adj0,
        placebo_calendars=len(ap),
        placebo_p=float(p),
        placebo_median=float(np.median(ap)),
    )


def run():
    legacy = base.parse_plate_list()
    pl = pd.DataFrame(legacy)
    pl["time"] = pd.to_datetime(pl.dt).dt.tz_localize(None)
    pl["hill_time"] = pl.region.map(NOM.start).fillna(pl.time)
    pn, s, _ = sample_setr()
    pl["n"] = pl.plateID.map({j: len(a) for j, a in s.items()}).fillna(0)
    v = pd.read_csv(DATA / "vasco_catalog_v2.0.0.csv")
    agg = v.groupby("Name").agg(
        n=("RA", "size"), nw=("prob", "sum"), time=("NEW_UT", "first")
    )
    agg.time = pd.to_datetime(agg.time, format="ISO8601")
    ht = pd.read_csv(H / "plate_depth.csv").set_index("plate")
    agg = agg.join(TIM[["ra_c", "dec_c", "exp"]]).join(ht)
    print(agg.isna().sum().to_dict())
    for key in ["completeness", "fwhm_arcsec"]:
        agg[key] = agg[key].fillna(agg[key].median())
    print(
        "calibration scan",
        {
            "plate_archive_dates_changed": int(
                (pl.time.dt.floor("D") != pl.hill_time.dt.floor("D")).sum()
            ),
            "v2_start_vs_hill_mid_UTC_dates_different": int(
                (agg.time.dt.floor("D") != TIM.ut.dt.floor("D")).sum()
            ),
            "different_date_pal_log": int(
                (agg.time.dt.floor("D") != NOM.start.dt.floor("D")).sum()
            ),
        },
    )
    world = pd.to_datetime(base.load_nuke_dates())
    shots = pd.read_csv(H / "us_shot_times.csv")
    us = (
        pd.to_datetime(shots.ut_datetime, format="ISO8601", utc=True)
        .dt.tz_localize(None)
        .dt.floor("D")
        .unique()
    )
    tests_orig = pd.read_csv(DATA / "nuclear_tests_1949_1957.csv")
    us_old = pd.to_datetime(
        tests_orig.loc[tests_orig.Country.str.upper().eq("USA"), "Date"]
    ).unique()
    first = set(pd.read_csv(DATA / "poss_i_observing_dates_strict.csv").obs_date)
    print(
        "strict list",
        len(first),
        "corrected VASCO unique UTC nights",
        agg.time.dt.date.nunique(),
    )
    out = {}
    for n, grp in [("north", pl[pl.dec >= -3.5]), ("all", pl)]:
        for tag in ("time", "hill_time"):
            g = grp.copy()
            g["time"] = g[tag]
            g = g[g.time.dt.floor("D").between(START, END)]
            p0 = schedule(g, world, [-1, 0, 1])
            out[n + "_" + tag] = {
                "schedule": p0,
                "setR": count_table(g, world, [-1, 0, 1], "n"),
            }
    shadow = pd.read_csv(OUTPUT / "vasco_exposure_integrated_by_plate.csv", index_col=0)
    for nm, tests, win in [
        ("us_vasco_post", us_old, [0, 1, 2]),
        ("us_hill_post", us, [0, 1, 2]),
        ("us_hill_symmetric", us, [-1, 0, 1]),
        ("global_gautam_symmetric", world, [-1, 0, 1]),
    ]:
        out[nm] = {}
        g = agg[agg.time.dt.floor("D").between(START, END)]
        for cn in ("n", "nw"):
            out[nm][cn] = count_table(g, tests, win, cn)
        out[nm]["adj_raw"] = adjusted(g, tests, win)
        # This sensitivity drops whole plates with any sampled solar-disk obscuration
        # in the released controls or candidates; it is not the historical sunlit cut.
        sunlit = g.loc[
            g.index.intersection(shadow.index[(shadow.O == 0) & (shadow.F == 0)])
        ]
        out[nm]["sunlit_plate_sensitivity"] = {
            "excluded_plates": len(g) - len(sunlit),
            "raw": count_table(sunlit, tests, win, "n"),
            "adj_raw": adjusted(sunlit, tests, win),
        }
        if nm == "us_hill_post":
            # Local evening as a sensitivity check. Shift observing times to local Pacific,
            # and use the test source's local-at-site date, not the Pacific date of the shot.
            gg = g.copy()
            gg["local"] = (
                gg.time.dt.tz_localize("UTC")
                .dt.tz_convert("America/Los_Angeles")
                .dt.tz_localize(None)
            )
            tt = (
                pd.to_datetime(shots.local_date_as_listed.dropna())
                .dt.floor("D")
                .unique()
            )
            out[nm]["local_raw"] = count_table(gg, tt, win, "n", date="local")
            out[nm]["local_adj_raw"] = adjusted(gg, tt, win, date="local")
        print(nm, out[nm], flush=True)
    for k in ("north_time", "north_hill_time", "all_time", "all_hill_time"):
        print(k, out[k], flush=True)
    (OUTPUT / "nuclear.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    run()
