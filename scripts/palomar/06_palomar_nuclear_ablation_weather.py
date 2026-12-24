#!/usr/bin/env python3
"""
06_palomar_nuclear_ablation_weather.py
Single-covariate NB2/Poisson ablation, probability-weighted (score_sum)
quasi-Poisson models on actual Palomar observing dates, and within-month
depth/pointing/weather decomposition for the 633 pre-Sputnik POSS-I plates.

Inputs (SHA-256 verified against pinned upstream commits):
  - data/palomar/v2/plates.csv (archived 633-plate pre-Sputnik summary)
  - us_shot_times.csv (donalhill/poss-transients v1.4)
  - san_diego_daily_cloud_cover_1949_1957.csv (dca-doherty/VASCO-ML v2.0.0)

Outputs:
  - data/palomar/v2/nuclear_ablation.csv
  - data/palomar/v2/nuclear_ablation_weather.json
"""
import argparse
import csv
import hashlib
import importlib.util
import json
import math
import os
import sys
import urllib.request
from collections import defaultdict
from datetime import datetime

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_DIR = os.path.dirname(os.path.dirname(SCRIPT_DIR))
sys.path.insert(0, SCRIPT_DIR)

_spec = importlib.util.spec_from_file_location("palv2", os.path.join(SCRIPT_DIR, "04_palomar_v2_full_audit.py"))
palv2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(palv2)

CAL_ORD_START = datetime(1949, 11, 19).date().toordinal()
CAL_ORD_END = datetime(1957, 4, 28).date().toordinal()

EXTRA_SHA256 = {
    "us_shot_times.csv": "73f6572d1ab6b14f824a248fde97764a2a2e52751b9f0c552312568f0a46c056",
    "san_diego_daily_cloud_cover_1949_1957.csv": "f5ff246231f32c2b385e956abf42ffd4866a34840bf7a6f09032f960b8fb3590",
}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def locate_extra_inputs(vasco_dir, hill_dir, cache_dir, fetch=False):
    os.makedirs(cache_dir, exist_ok=True)
    specs = [
        (
            "us_shot_times.csv",
            ([os.path.join(hill_dir, "data", "us_shot_times.csv")] if hill_dir else [])
            + [os.path.join(cache_dir, "us_shot_times.csv")],
            f"https://raw.githubusercontent.com/{palv2.HILL_COMMIT}/data/us_shot_times.csv",
        ),
        (
            "san_diego_daily_cloud_cover_1949_1957.csv",
            ([os.path.join(vasco_dir, "data", "san_diego_daily_cloud_cover_1949_1957.csv")] if vasco_dir else [])
            + [os.path.join(cache_dir, "san_diego_daily_cloud_cover_1949_1957.csv")],
            f"https://raw.githubusercontent.com/{palv2.VASCO_COMMIT}/data/san_diego_daily_cloud_cover_1949_1957.csv",
        ),
    ]
    paths = {}
    for fname, candidates, url in specs:
        chosen = next((p for p in candidates if p and os.path.exists(p)), None)
        if chosen is None:
            if not fetch:
                raise FileNotFoundError(
                    f"Missing {fname}. Pass --fetch or --vasco-dir / --hill-dir."
                )
            chosen = os.path.join(cache_dir, fname)
            print(f"[fetch] {fname} <- {url}")
            urllib.request.urlretrieve(url, chosen)
        got = sha256_file(chosen)
        exp = EXTRA_SHA256[fname]
        if got != exp:
            raise ValueError(f"SHA-256 mismatch for {fname}: got {got}, expected {exp}")
        paths[fname] = chosen
    return paths


def zscore(vals):
    m = sum(vals) / len(vals)
    sd = math.sqrt(sum((v - m) ** 2 for v in vals) / (len(vals) - 1)) or 1.0
    return [(v - m) / sd for v in vals]


def pearson_r(xs, ys):
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
    return num / den if den > 0 else 0.0


def two_sided_norm_p(t_stat):
    return 2.0 * (1.0 - 0.5 * (1.0 + math.erf(abs(t_stat) / math.sqrt(2.0))))


def fe_ols_completeness(sub, group_key, cov_fns, y_key="comp"):
    """Fixed-effects OLS demeaning y and covariates within group_key."""
    by_g = defaultdict(list)
    for r in sub:
        if r[y_key] is not None:
            by_g[r[group_key]].append(r)
    X_dm, y_dm = [], []
    n_groups = 0
    shared_groups = 0
    for g, rs in by_g.items():
        if len(rs) < 2:
            continue
        n_groups += 1
        tr_sum = sum(cov_fns[0](r) for r in rs)
        if 0.0 < tr_sum < len(rs):
            shared_groups += 1
        ys = [float(r[y_key]) for r in rs]
        my = sum(ys) / len(ys)
        cols = [[fn(r) for r in rs] for fn in cov_fns]
        means = [sum(c) / len(c) for c in cols]
        for i in range(len(rs)):
            X_dm.append([cols[j][i] - means[j] for j in range(len(cols))])
            y_dm.append(ys[i] - my)
    p = len(cov_fns)
    n = len(y_dm)
    df = n - n_groups - p
    XtX = [[sum(X_dm[i][a] * X_dm[i][b] for i in range(n)) for b in range(p)] for a in range(p)]
    Xty = [sum(X_dm[i][a] * y_dm[i] for i in range(n)) for a in range(p)]
    beta = palv2.solve_linear(XtX, Xty)
    rss = sum((y_dm[i] - sum(X_dm[i][j] * beta[j] for j in range(p))) ** 2 for i in range(n))
    s2 = rss / df
    inv = []
    for k in range(p):
        e = [1.0 if j == k else 0.0 for j in range(p)]
        inv.append(palv2.solve_linear(XtX, e))
    se0 = math.sqrt(max(1e-18, s2 * inv[0][0]))
    t0 = beta[0] / se0
    return {
        "beta": round(beta[0], 4),
        "se": round(se0, 4),
        "t": round(t0, 3),
        "p_2sided": round(two_sided_norm_p(t0), 4),
        "df": df,
        "n_obs_in_multi_groups": n,
        "shared_groups": shared_groups,
    }


def main():
    ap = argparse.ArgumentParser(description="Palomar nuclear covariate ablation & within-month weather decomposition")
    ap.add_argument("--vasco-dir", default=None, help="Path to local dca-doherty/VASCO-ML checkout.")
    ap.add_argument("--hill-dir", default=None, help="Path to local donalhill/poss-transients checkout.")
    ap.add_argument("--cache-dir", default=os.path.join(REPO_DIR, "cache", "palomar_v2"), help="Cache dir for fetched inputs.")
    ap.add_argument("--fetch", action="store_true", help="Fetch missing inputs from pinned GitHub commits.")
    args = ap.parse_args()

    paths = locate_extra_inputs(args.vasco_dir, args.hill_dir, args.cache_dir, fetch=args.fetch)

    us_ords = set()
    with open(paths["us_shot_times.csv"], newline="") as f:
        for r in csv.DictReader(f):
            s = r["ut_datetime"].strip().rstrip("Z").split(".")[0].replace("T", " ")
            us_ords.add(datetime.strptime(s, "%Y-%m-%d %H:%M:%S").date().toordinal())

    clouds = {}
    with open(paths["san_diego_daily_cloud_cover_1949_1957.csv"], newline="") as f:
        for r in csv.DictReader(f):
            if r["cloud_cover"]:
                clouds[r["date"].strip()] = float(r["cloud_cover"])

    plates_path = os.path.join(REPO_DIR, "data", "palomar", "v2", "plates.csv")
    raw_rows = []
    with open(plates_path, newline="") as f:
        for r in csv.DictReader(f):
            if not r["vasco_start"]:
                continue
            dt = palv2.parse_iso_dt(r["vasco_start"])
            dord = dt.date().toordinal()
            if CAL_ORD_START <= dord <= CAL_ORD_END:
                raw_rows.append(r)
    assert len(raw_rows) == 633, f"Expected 633 pre-Sputnik plates, got {len(raw_rows)}"

    fwhms_ok = sorted(float(r["fwhm_arcsec"]) for r in raw_rows if r["fwhm_arcsec"])
    med_fwhm = fwhms_ok[len(fwhms_ok) // 2]

    surv = []
    for r in raw_rows:
        dt = palv2.parse_iso_dt(r["vasco_start"])
        dord = dt.date().toordinal()
        ra = float(r["ra_stsci"])
        dec = float(r["dec_stsci"])
        gb = abs(palv2.gal_b_deg(ra, dec))
        esin = abs(math.sin(palv2.ecl_lat_rad(ra, dec)))
        surv.append({
            "reg": r["region"],
            "date": dt.strftime("%Y-%m-%d"),
            "ord": dord,
            "yr": dt.year,
            "mo": dt.strftime("%Y-%m"),
            "cal_mo": dt.month,
            "doy": dt.timetuple().tm_yday,
            "ra": ra,
            "dec": dec,
            "gb": gb,
            "gsin": abs(math.sin(math.radians(gb))),
            "esin": esin,
            "exp": float(r["exp_min"]),
            "n": int(r["n_vasco"]),
            "score": float(r["score_sum"]),
            "comp": float(r["completeness"]),
            "fwhm": float(r["fwhm_arcsec"]) if r["fwhm_arcsec"] else med_fwhm,
            "fwhm_raw": float(r["fwhm_arcsec"]) if r["fwhm_arcsec"] else None,
            "ebv": float(r["ebv_plate"]),
            "cloud": clouds.get(dt.strftime("%Y-%m-%d")),
            "US_days_0_2": any((dord - k) in us_ords for k in (0, 1, 2)),
            "US_days_pm1": any((dord - k) in us_ords for k in (-1, 0, 1)),
        })

    # Precompute standardized covariates matching 04_palomar_v2_full_audit.py
    off = [math.log(r["exp"] / 45.0) for r in surv]
    zero_off = [0.0] * len(surv)
    grp = [r["mo"] for r in surv]
    y_cnt = [r["n"] for r in surv]
    y_score = [r["score"] for r in surv]

    feats = {
        "comp": zscore([r["comp"] for r in surv]),
        "gb": zscore([r["gb"] for r in surv]),
        "gb2": zscore([r["gb"] ** 2 for r in surv]),
        "gsin": zscore([r["gsin"] for r in surv]),
        "gsin2": zscore([r["gsin"] ** 2 for r in surv]),
        "esin": zscore([r["esin"] for r in surv]),
        "sin_dec": zscore([math.sin(math.radians(r["dec"])) for r in surv]),
        "dec": zscore([r["dec"] for r in surv]),
        "dec2": zscore([r["dec"] ** 2 for r in surv]),
        "sin_ra": zscore([math.sin(math.radians(r["ra"])) for r in surv]),
        "cos_ra": zscore([math.cos(math.radians(r["ra"])) for r in surv]),
        "log1p_ebv": zscore([math.log1p(r["ebv"]) for r in surv]),
        "log_ebv": zscore([math.log(max(r["ebv"], 1e-4)) for r in surv]),
        "fwhm": zscore([r["fwhm"] for r in surv]),
        "log_fwhm": zscore([math.log(r["fwhm"]) for r in surv]),
        "sin_doy": zscore([math.sin(2.0 * math.pi * (r["doy"] - 1) / 365.25) for r in surv]),
        "cos_doy": zscore([math.cos(2.0 * math.pi * (r["doy"] - 1) / 365.25) for r in surv]),
        "yr_lin": zscore([float(r["yr"]) for r in surv]),
    }
    yrs = sorted({r["yr"] for r in surv})[1:]
    yr_cols = [zscore([1.0 if r["yr"] == yy else 0.0 for r in surv]) for yy in yrs]

    full_yf_cols = [
        feats["comp"], feats["sin_doy"], feats["cos_doy"],
        feats["sin_ra"], feats["cos_ra"], feats["dec"], feats["dec2"],
        feats["gb"], feats["log_fwhm"], feats["gb2"],
    ] + yr_cols
    full_skydust_cols = [
        feats["comp"], feats["sin_doy"], feats["cos_doy"],
        feats["gsin"], feats["esin"], feats["sin_dec"],
        feats["log1p_ebv"], feats["yr_lin"], feats["fwhm"], feats["gsin2"],
    ]

    ablation_specs = [
        ("raw_no_offset", "Raw per-plate (no offset)", zero_off, []),
        ("offset_only", "Exposure offset only", off, []),
        ("plus_completeness", "+ Hill depth completeness alone", off, [feats["comp"]]),
        ("plus_abs_gal_b", "+ Galactic latitude |b| alone", off, [feats["gb"]]),
        ("plus_log1p_ebv", "+ Dust log(1 + E(B-V)) alone", off, [feats["log1p_ebv"]]),
        ("plus_log_ebv", "+ Dust log E(B-V) alone", off, [feats["log_ebv"]]),
        ("plus_log_fwhm", "+ Seeing log(FWHM) alone", off, [feats["log_fwhm"]]),
        ("plus_season", "+ Season (sin/cos DOY) alone", off, [feats["sin_doy"], feats["cos_doy"]]),
        ("plus_year_factors_only", "+ Year indicators alone", off, yr_cols),
        ("plus_4_phys_log1p_ebv", "+ Completeness + |b| + log(1+E(B-V)) + log(FWHM)", off,
         [feats["comp"], feats["gb"], feats["log1p_ebv"], feats["log_fwhm"]]),
        ("full_sky_dust", "Full sky_dust specification (10 covariates)", off, full_skydust_cols),
        ("full_year_factors", "Full year_factors specification (17 covariates)", off, full_yf_cols),
    ]

    csv_rows = []
    ablation_out = {}
    score_models_out = {}

    for win_key in ("US_days_0_2", "US_days_pm1"):
        tr = [1.0 if r[win_key] else 0.0 for r in surv]
        n_exp = int(sum(tr))
        ablation_out[win_key] = {"n_plates": len(surv), "n_exposed": n_exp, "models": []}
        score_models_out[win_key] = {"n_plates": len(surv), "n_exposed": n_exp, "models": []}

        for spec_id, label, o_vec, cols in ablation_specs:
            X = [[1.0] + [c[i] for c in cols] + [tr[i]] for i in range(len(surv))]
            nb = palv2.fit_count_model(y_cnt, X, o_vec, grp, "NB2")
            po = palv2.fit_count_model(y_cnt, X, o_vec, grp, "Poisson")
            entry = {
                "spec_id": spec_id,
                "label": label,
                "nb2_irr": round(nb["adjusted"], 4),
                "nb2_low": round(nb["low"], 4),
                "nb2_high": round(nb["high"], 4),
                "poisson_irr": round(po["adjusted"], 4),
                "poisson_low": round(po["low"], 4),
                "poisson_high": round(po["high"], 4),
            }
            ablation_out[win_key]["models"].append(entry)
            csv_rows.append({
                "window": win_key,
                "outcome": "n_vasco",
                "spec_id": spec_id,
                "label": label,
                "n_plates": len(surv),
                "n_exposed": n_exp,
                "nb2_irr": entry["nb2_irr"],
                "nb2_low": entry["nb2_low"],
                "nb2_high": entry["nb2_high"],
                "poisson_irr": entry["poisson_irr"],
                "poisson_low": entry["poisson_low"],
                "poisson_high": entry["poisson_high"],
            })

            if spec_id in ("raw_no_offset", "offset_only", "plus_completeness", "plus_4_phys_log1p_ebv", "full_sky_dust", "full_year_factors"):
                qp = palv2.fit_count_model(y_score, X, o_vec, grp, "Poisson")
                s_entry = {
                    "spec_id": spec_id,
                    "label": label,
                    "quasipoisson_irr": round(qp["adjusted"], 4),
                    "quasipoisson_low": round(qp["low"], 4),
                    "quasipoisson_high": round(qp["high"], 4),
                }
                score_models_out[win_key]["models"].append(s_entry)
                csv_rows.append({
                    "window": win_key,
                    "outcome": "score_sum_ml_prob_weighted",
                    "spec_id": spec_id,
                    "label": label,
                    "n_plates": len(surv),
                    "n_exposed": n_exp,
                    "nb2_irr": "",
                    "nb2_low": "",
                    "nb2_high": "",
                    "poisson_irr": s_entry["quasipoisson_irr"],
                    "poisson_low": s_entry["quasipoisson_low"],
                    "poisson_high": s_entry["quasipoisson_high"],
                })

    # Within-month completeness decomposition (US_days_0_2)
    c_in = [r["comp"] for r in surv if r["US_days_0_2"]]
    c_out = [r["comp"] for r in surv if not r["US_days_0_2"]]

    by_mo = defaultdict(list)
    for r in surv:
        by_mo[r["mo"]].append(r)

    shared_months_rows = []
    diffs_exposed_vs_month_unexp = []
    for mo in sorted(by_mo):
        in_m = [r for r in by_mo[mo] if r["US_days_0_2"]]
        out_m = [r for r in by_mo[mo] if not r["US_days_0_2"]]
        if in_m and out_m:
            m1 = sum(r["comp"] for r in in_m) / len(in_m)
            m0 = sum(r["comp"] for r in out_m) / len(out_m)
            gb1 = sum(r["gb"] for r in in_m) / len(in_m)
            gb0 = sum(r["gb"] for r in out_m) / len(out_m)
            ebv1 = sum(r["ebv"] for r in in_m) / len(in_m)
            ebv0 = sum(r["ebv"] for r in out_m) / len(out_m)
            cl1 = [r["cloud"] for r in in_m if r["cloud"] is not None]
            cl0 = [r["cloud"] for r in out_m if r["cloud"] is not None]
            fw1 = [r["fwhm_raw"] for r in in_m if r["fwhm_raw"] is not None]
            fw0 = [r["fwhm_raw"] for r in out_m if r["fwhm_raw"] is not None]
            for r in in_m:
                diffs_exposed_vs_month_unexp.append(r["comp"] - m0)
            shared_months_rows.append({
                "year_month": mo,
                "n_exposed": len(in_m),
                "n_unexposed": len(out_m),
                "comp_exposed": round(m1, 4),
                "comp_unexposed": round(m0, 4),
                "delta_comp": round(m1 - m0, 4),
                "abs_b_exposed": round(gb1, 2),
                "abs_b_unexposed": round(gb0, 2),
                "ebv_exposed": round(ebv1, 4),
                "ebv_unexposed": round(ebv0, 4),
                "cloud_exposed": round(sum(cl1) / len(cl1), 3) if cl1 else None,
                "cloud_unexposed": round(sum(cl0) / len(cl0), 3) if cl0 else None,
                "fwhm_exposed": round(sum(fw1) / len(fw1), 3) if fw1 else None,
                "fwhm_unexposed": round(sum(fw0) / len(fw0), 3) if fw0 else None,
            })

    month_deltas = sorted(x["delta_comp"] for x in shared_months_rows)
    md_exp = sum(diffs_exposed_vs_month_unexp) / len(diffs_exposed_vs_month_unexp)
    sd_exp = math.sqrt(sum((x - md_exp) ** 2 for x in diffs_exposed_vs_month_unexp) / (len(diffs_exposed_vs_month_unexp) - 1))
    se_exp = sd_exp / math.sqrt(len(diffs_exposed_vs_month_unexp))

    def night_breakdown(ym):
        by_d = defaultdict(list)
        for r in surv:
            if r["mo"] == ym:
                by_d[r["date"]].append(r)
        out = []
        for d in sorted(by_d):
            ps = by_d[d]
            out.append({
                "date": d,
                "us_0_2": ps[0]["US_days_0_2"],
                "n_plates": len(ps),
                "regions": [r["reg"] for r in ps],
                "mean_comp": round(sum(r["comp"] for r in ps) / len(ps), 4),
                "min_comp": round(min(r["comp"] for r in ps), 4),
                "mean_abs_b": round(sum(r["gb"] for r in ps) / len(ps), 2),
                "mean_ebv": round(sum(r["ebv"] for r in ps) / len(ps), 4),
                "mean_fwhm": round(sum(r["fwhm"] for r in ps) / len(ps), 3),
                "san_diego_cloud_pct": round(ps[0]["cloud"] * 100.0, 1) if ps[0]["cloud"] is not None else None,
                "mean_n_vasco": round(sum(r["n"] for r in ps) / len(ps), 1),
            })
        return out

    ok_fwhm = [r for r in surv if r["fwhm_raw"] is not None]
    ok_cloud = [r for r in surv if r["cloud"] is not None]

    within_month_out = {
        "raw_completeness": {
            "exposed_n": len(c_in),
            "exposed_mean": round(sum(c_in) / len(c_in), 4),
            "unexposed_n": len(c_out),
            "unexposed_mean": round(sum(c_out) / len(c_out), 4),
            "raw_diff": round(sum(c_in) / len(c_in) - sum(c_out) / len(c_out), 4),
        },
        "exposed_minus_same_month_unexposed_mean": {
            "n_exposed_in_shared_months": len(diffs_exposed_vs_month_unexp),
            "mean_diff": round(md_exp, 4),
            "se": round(se_exp, 4),
            "t": round(md_exp / se_exp, 3),
        },
        "shared_months_summary": {
            "n_shared_months": len(shared_months_rows),
            "n_positive": sum(1 for x in shared_months_rows if x["delta_comp"] > 0),
            "unweighted_mean_delta": round(sum(month_deltas) / len(month_deltas), 4),
            "median_delta": round(month_deltas[len(month_deltas) // 2], 4),
            "months": shared_months_rows,
        },
        "fixed_effects_ols": {
            "exact_ym_all633_unadjusted": fe_ols_completeness(surv, "mo", [lambda r: 1.0 if r["US_days_0_2"] else 0.0]),
            "exact_ym_all633_plus_galb_log1pebv": fe_ols_completeness(
                surv, "mo", [lambda r: 1.0 if r["US_days_0_2"] else 0.0, lambda r: r["gb"], lambda r: math.log1p(r["ebv"])]
            ),
            "exact_ym_all633_plus_galb_logebv_fwhm_cloud": fe_ols_completeness(
                surv, "mo",
                [lambda r: 1.0 if r["US_days_0_2"] else 0.0, lambda r: r["gb"],
                 lambda r: math.log(max(r["ebv"], 1e-4)), lambda r: r["fwhm"], lambda r: r["cloud"] or 0.0]
            ),
            "exact_ym_excl_195503": fe_ols_completeness(
                [r for r in surv if r["mo"] != "1955-03"], "mo", [lambda r: 1.0 if r["US_days_0_2"] else 0.0]
            ),
            "exact_ym_excl_195503_and_195111": fe_ols_completeness(
                [r for r in surv if r["mo"] not in ("1955-03", "1951-11")], "mo", [lambda r: 1.0 if r["US_days_0_2"] else 0.0]
            ),
            "calendar_month_all633_unadjusted": fe_ols_completeness(surv, "cal_mo", [lambda r: 1.0 if r["US_days_0_2"] else 0.0]),
            "exact_ym_cloud_cover_all633": fe_ols_completeness(surv, "mo", [lambda r: 1.0 if r["US_days_0_2"] else 0.0], y_key="cloud"),
            "exact_ym_cloud_cover_excl_195503": fe_ols_completeness(
                [r for r in surv if r["mo"] != "1955-03"], "mo", [lambda r: 1.0 if r["US_days_0_2"] else 0.0], y_key="cloud"
            ),
        },
        "survey_wide_completeness_correlations": {
            "r_abs_b": round(pearson_r([r["comp"] for r in surv], [r["gb"] for r in surv]), 4),
            "r_log1p_ebv": round(pearson_r([r["comp"] for r in surv], [math.log1p(r["ebv"]) for r in surv]), 4),
            "r_fwhm": round(pearson_r([r["comp"] for r in ok_fwhm], [r["fwhm_raw"] for r in ok_fwhm]), 4),
            "r_exp_min": round(pearson_r([r["comp"] for r in surv], [r["exp"] for r in surv]), 4),
            "r_san_diego_cloud": round(pearson_r([r["comp"] for r in ok_cloud], [r["cloud"] for r in ok_cloud]), 4),
        },
        "night_breakdowns": {
            "1951-11": night_breakdown("1951-11"),
            "1955-03": night_breakdown("1955-03"),
        },
    }

    out_dir = os.path.join(REPO_DIR, "data", "palomar", "v2")
    csv_out = os.path.join(out_dir, "nuclear_ablation.csv")
    with open(csv_out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=[
            "window", "outcome", "spec_id", "label", "n_plates", "n_exposed",
            "nb2_irr", "nb2_low", "nb2_high", "poisson_irr", "poisson_low", "poisson_high",
        ])
        w.writeheader()
        w.writerows(csv_rows)

    json_out = os.path.join(out_dir, "nuclear_ablation_weather.json")
    payload = {
        "provenance": {
            "vasco_commit": palv2.VASCO_COMMIT,
            "hill_commit": palv2.HILL_COMMIT,
            "sha256_verified": EXTRA_SHA256,
            "n_pre_sputnik_plates": len(surv),
        },
        "ablation_n_vasco": ablation_out,
        "ml_probability_weighted_score_sum": score_models_out,
        "within_month_completeness_and_weather": within_month_out,
    }
    with open(json_out, "w") as f:
        json.dump(payload, f, indent=2)

    print(f"Wrote {csv_out} ({len(csv_rows)} rows)")
    print(f"Wrote {json_out}")
    for wk in ("US_days_0_2", "US_days_pm1"):
        print(f"\n[{wk}] Key ablation rows:")
        for m in ablation_out[wk]["models"]:
            if m["spec_id"] in ("raw_no_offset", "offset_only", "plus_completeness", "plus_abs_gal_b", "plus_log1p_ebv", "plus_log_ebv", "plus_log_fwhm", "plus_4_phys_log1p_ebv", "full_year_factors"):
                print(f"  {m['label']:48s} NB2={m['nb2_irr']:.4f} [{m['nb2_low']:.4f}, {m['nb2_high']:.4f}]")
        print(f"[{wk}] Probability-weighted (score_sum) quasi-Poisson:")
        for m in score_models_out[wk]["models"]:
            print(f"  {m['label']:48s} QP ={m['quasipoisson_irr']:.4f} [{m['quasipoisson_low']:.4f}, {m['quasipoisson_high']:.4f}]")


if __name__ == "__main__":
    main()
