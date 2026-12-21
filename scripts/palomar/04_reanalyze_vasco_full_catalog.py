#!/usr/bin/env python3
"""
04_reanalyze_vasco_full_catalog.py
Independent v2 exploratory reanalysis of the full ~107,875-object POSS-I VASCO
catalog using public upstream releases:
  - dca-doherty/VASCO-ML v2.0.0 (107,875 candidates with corrected start times,
    plate IDs, ML scores, 63,500 plate-aware controls, and 1949-1957 nuclear
    test list)
  - donalhill/poss-transients (asteroid-calibrated plate midpoints, exposure
    durations, plate depth/completeness/FWHM, and U.S. shot UTC/local times)

Separates:
  1. Palomar Earth's-shadow pooled estimand vs. within-plate (partly shadowed)
     estimand, with plate- and night-clustered bootstraps, leave-one-plate-out
     checks, tangent-plane density-matched controls (plus placebo-shadow
     cross-validation and smoothing sensitivity), and ML-weighted / top-decile
     sensitivities.
  2. Palomar nuclear-window analysis restricted to surveyed plates (with
     exposure offset, observing covariates, month-clustered SEs, shifted-calendar
     placebos, no-year-dummy sensitivity, and sunlit-only sensitivity), plus
     comparison of STScI raw vs. calibrated observing-schedule dates.

Requires: numpy, pandas, scipy, statsmodels.
"""

import argparse
import hashlib
import json
import math
import os
import subprocess
from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.ndimage import gaussian_filter

REPO_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DEFAULT_OUT = os.path.join(REPO_DIR, "data", "palomar", "palomar_v2_full_catalog_results.json")

# Palomar Observatory (MPC 675)
PAL_LAT_DEG = 33.3563
PAL_LON_DEG = -116.8650
PAL_ALT_KM = 1.712
R_EARTH_KM = 6371.0
R_GEO_KM = 42164.0
R_SUN_KM = 695700.0
AU_KM = 149597870.7


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git_head(repo_dir):
    try:
        return subprocess.check_output(
            ["git", "-C", repo_dir, "rev-parse", "HEAD"],
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
    except Exception:
        return "unknown"


def series_to_jd(dt_series):
    """Unit-safe conversion of a UTC pandas datetime Series to Julian Date."""
    epoch = pd.Timestamp("1970-01-01", tz="UTC")
    return ((dt_series - epoch) / pd.Timedelta(days=1)).to_numpy(dtype=float) + 2440587.5


def sun_unit_vec_and_dist_au(jd):
    """Vectorized Meeus solar unit vector (ECI) and Earth-Sun distance in AU."""
    n = jd - 2451545.0
    L = np.radians((280.460 + 0.9856474 * n) % 360.0)
    g = np.radians((357.528 + 0.9856003 * n) % 360.0)
    lam = L + np.radians(1.915 * np.sin(g) + 0.020 * np.sin(2.0 * g))
    eps = np.radians(23.439 - 0.0000004 * n)
    s = np.stack([np.cos(lam), np.cos(eps) * np.sin(lam), np.sin(eps) * np.sin(lam)], axis=-1)
    r_au = 1.00014 - 0.01671 * np.cos(g) - 0.00014 * np.cos(2.0 * g)
    return s, r_au


def gmst_rad(jd):
    T = (jd - 2451545.0) / 36525.0
    deg = (
        280.46061837
        + 360.98564736629 * (jd - 2451545.0)
        + 0.000387933 * T * T
        - (T**3) / 38710000.0
    ) % 360.0
    return np.radians(deg)


def palomar_eci_km(jd):
    lat = math.radians(PAL_LAT_DEG)
    lst = gmst_rad(jd) + math.radians(PAL_LON_DEG)
    r = R_EARTH_KM + PAL_ALT_KM
    return np.stack([r * math.cos(lat) * np.cos(lst), r * math.cos(lat) * np.sin(lst), np.full_like(lst, r * math.sin(lat))], axis=-1)


def in_geo_shadow_vec(ra_deg, dec_deg, jd, topocentric=True, conical=True):
    """Vectorized 3D GEO shadow indicator for arrays of (ra_deg, dec_deg, jd)."""
    ra = np.radians(ra_deg)
    dec = np.radians(dec_deg)
    u = np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=-1)
    s, r_au = sun_unit_vec_and_dist_au(jd)
    anti_s = -s

    if topocentric:
        r0 = palomar_eci_km(jd)
        b = 2.0 * np.sum(r0 * u, axis=-1)
        c = np.sum(r0 * r0, axis=-1) - R_GEO_KM**2
        disc = np.maximum(0.0, b * b - 4.0 * c)
        t_hit = 0.5 * (-b + np.sqrt(disc))
        p = r0 + t_hit[..., None] * u
    else:
        p = R_GEO_KM * u

    along = np.sum(p * anti_s, axis=-1)
    perp2 = np.maximum(0.0, np.sum(p * p, axis=-1) - along * along)
    perp = np.sqrt(perp2)
    if conical:
        d_sun = r_au * AU_KM
        r_umbra = np.maximum(0.0, R_EARTH_KM - along * (R_SUN_KM - R_EARTH_KM) / d_sun)
    else:
        r_umbra = R_EARTH_KM
    return (along > 0.0) & (perp < r_umbra)


def exposure_shadow_fraction(ra_deg, dec_deg, jd_mid, exp_min, n_steps=9, topocentric=True, conical=True):
    """Average GEO shadow indicator across n_steps spanning [mid - exp/2, mid + exp/2]."""
    if n_steps <= 1:
        return in_geo_shadow_vec(ra_deg, dec_deg, jd_mid, topocentric=topocentric, conical=conical).astype(float)
    offsets_days = np.linspace(-0.5, 0.5, n_steps) * (exp_min[:, None] / 1440.0)
    jds = jd_mid[:, None] + offsets_days
    ra_b = np.broadcast_to(ra_deg[:, None], jds.shape)
    dec_b = np.broadcast_to(dec_deg[:, None], jds.shape)
    hits = in_geo_shadow_vec(ra_b.ravel(), dec_b.ravel(), jds.ravel(), topocentric=topocentric, conical=conical)
    return hits.reshape(jds.shape).mean(axis=1)


def compute_shadow_estimands(plate_df, mode="pooled"):
    """Compute shadow ratio for 'pooled' or 'matched' (within-plate) estimands.

    plate_df must have columns: O (observed shadow-weighted count), N (total count),
    F (control shadow-weighted count), K (total controls).
    """
    if mode == "matched":
        frac = plate_df["F"] / plate_df["K"].replace(0, np.nan)
        sub = plate_df[(frac > 0.001) & (frac < 0.98)].copy()
    elif mode == "pooled":
        sub = plate_df.copy()
    else:
        raise ValueError(f"Unknown mode: {mode!r}")

    O = sub["O"].to_numpy(float)
    N = sub["N"].to_numpy(float)
    F = sub["F"].to_numpy(float)
    K = sub["K"].to_numpy(float)
    obs = float(O.sum())
    if mode == "pooled":
        exp = float(N.sum() * (F.sum() / K.sum())) if K.sum() > 0 else 0.0
    else:
        exp = float(np.sum(N * (F / K)))
    ratio = obs / exp if exp > 0 else float("nan")
    return {"observed": obs, "N": float(N.sum()), "expected": exp, "ratio": ratio, "plates": int(len(sub)), "sub": sub}


def summarize_shadow_mode(plate_df, mode="pooled", n_boot=8000, seed=42):
    base = compute_shadow_estimands(plate_df, mode=mode)
    sub = base["sub"]
    support_mask = sub["F"] > 0
    support_plates = int(support_mask.sum())
    support_nights = int(sub.loc[support_mask, "night"].nunique())

    def boot_ci(cluster_col):
        rng = np.random.default_rng(seed)
        grp = sub.groupby(cluster_col, sort=True)[["O", "N", "F", "K"]].sum().to_numpy(float)
        n_cl = len(grp)
        if n_cl == 0:
            return [float("nan"), float("nan")], 0
        idx = rng.integers(0, n_cl, size=(n_boot, n_cl))
        draws = grp[idx]  # (n_boot, n_cl, 4)
        O_b, N_b, F_b, K_b = draws[:, :, 0], draws[:, :, 1], draws[:, :, 2], draws[:, :, 3]
        obs_b = O_b.sum(axis=1)
        if mode == "pooled":
            f_sum = F_b.sum(axis=1)
            k_sum = K_b.sum(axis=1)
            exp_b = np.where(k_sum > 0, N_b.sum(axis=1) * (f_sum / k_sum), 0.0)
        else:
            exp_b = np.sum(np.where(K_b > 0, N_b * (F_b / K_b), 0.0), axis=1)
        valid = exp_b > 1e-12
        ratios = obs_b[valid] / exp_b[valid]
        if len(ratios) < 10:
            return [float("nan"), float("nan")], int(valid.sum())
        lo, hi = np.quantile(ratios, [0.025, 0.975])
        return [float(lo), float(hi)], int(valid.sum())

    plate_ci, plate_valid = boot_ci("plate")
    night_ci, night_valid = boot_ci("night")

    # Leave-one-plate-out across shadow-supporting plates
    loo = {}
    for pid in sub.loc[support_mask, "plate"]:
        r = compute_shadow_estimands(sub[sub["plate"] != pid], mode=mode)["ratio"]
        if math.isfinite(r):
            loo[pid] = float(r)
    loo_min = min(loo.items(), key=lambda kv: kv[1]) if loo else (None, float("nan"))
    loo_max = max(loo.items(), key=lambda kv: kv[1]) if loo else (None, float("nan"))

    top_sh = (
        sub.loc[support_mask, ["plate", "O"]]
        .sort_values("O", ascending=False)
        .head(6)
    )
    return {
        "observed": round(base["observed"], 4),
        "N": round(base["N"], 4),
        "expected": round(base["expected"], 4),
        "ratio": round(base["ratio"], 4),
        "plates": base["plates"],
        "shadow_support_plates": support_plates,
        "shadow_support_nights": support_nights,
        "plate_boot95": [round(plate_ci[0], 4), round(plate_ci[1], 4)],
        "plate_boot_valid": plate_valid,
        "night_boot95": [round(night_ci[0], 4), round(night_ci[1], 4)],
        "night_boot_valid": night_valid,
        "loo_min": [loo_min[0], round(loo_min[1], 4)],
        "loo_max": [loo_max[0], round(loo_max[1], 4)],
        "omit_XE415": round(loo["XE415"], 4) if "XE415" in loo else None,
        "omit_XE422": round(loo["XE422"], 4) if "XE422" in loo else None,
        "top_shadow_plates": {r.plate: round(float(r.O), 4) for r in top_sh.itertuples()},
    }


def tangent_xy_deg(ra_deg, dec_deg, ra0_deg, dec0_deg):
    dra = ((ra_deg - ra0_deg + 180.0) % 360.0) - 180.0
    dx = dra * np.cos(np.radians(dec0_deg))
    dy = dec_deg - dec0_deg
    return dx, dy


def run_density_matched_shadow(cand_df, ctrl_df, plate_meta, sigma_bins=2.0, n_boot=8000, seed=42):
    """Build empirical tangent-plane density map from unshadowed plates and test
    within-plate shadow ratio + placebo-shadow cross-validation on unshadowed plates.
    """
    edges = np.linspace(-3.5, 3.5, 71)  # 0.1 deg bins
    n_bins = len(edges) - 1

    # Identify unshadowed plates (control F == 0)
    ctrl_f = ctrl_df.groupby("plate")["sh"].sum()
    safe_plates = set(ctrl_f[ctrl_f == 0].index)
    sh_plates = set(ctrl_f[ctrl_f > 0].index)

    # Equal-plate-averaged candidate density map across unshadowed plates
    c_safe = cand_df[cand_df["plate"].isin(safe_plates)].copy()
    acc = np.zeros((n_bins, n_bins), dtype=float)
    n_used = 0
    for pid, grp in c_safe.groupby("plate"):
        if len(grp) == 0:
            continue
        H, _, _ = np.histogram2d(grp["dx"], grp["dy"], bins=[edges, edges])
        s = H.sum()
        if s > 0:
            acc += H / s
            n_used += 1
    acc /= max(1, n_used)
    density_map = gaussian_filter(acc, sigma=sigma_bins, mode="nearest")
    density_map = np.maximum(density_map, 1e-12)

    def lookup_weight(dx, dy):
        ix = np.clip(np.searchsorted(edges, dx, side="right") - 1, 0, n_bins - 1)
        iy = np.clip(np.searchsorted(edges, dy, side="right") - 1, 0, n_bins - 1)
        return density_map[ix, iy]

    ctrl_w = ctrl_df.copy()
    ctrl_w["w"] = lookup_weight(ctrl_w["dx"].to_numpy(), ctrl_w["dy"].to_numpy())

    # Build weighted plate table for raw and ML-weighted candidates
    results = {}
    for label, weight_col in [("raw", None), ("ml_weighted", "prob")]:
        c_tmp = cand_df.copy()
        c_tmp["cw"] = 1.0 if weight_col is None else c_tmp[weight_col].to_numpy(float)
        c_tmp["O"] = c_tmp["cw"] * c_tmp["sh"]
        c_agg = c_tmp.groupby("plate").agg(O=("O", "sum"), N=("cw", "sum"))
        k_agg = ctrl_w.groupby("plate").apply(
            lambda g: pd.Series({"F": float((g["w"] * g["sh"]).sum()), "K": float(g["w"].sum())}),
            include_groups=False,
        )
        pt = plate_meta[["plate", "night"]].merge(c_agg, on="plate", how="left").merge(k_agg, on="plate", how="left")
        pt[["O", "N", "F", "K"]] = pt[["O", "N", "F", "K"]].fillna(0.0)
        results[label] = summarize_shadow_mode(pt, mode="matched", n_boot=n_boot, seed=seed)

    # Placebo-shadow cross-validation: apply the partly-shadowed plates' (dx, dy) shadow masks
    # to random sets of unshadowed plates to verify the density-matched null centers near 1.0
    rng = np.random.default_rng(seed + 101)
    ctrl_frac = ctrl_w.groupby("plate").apply(
        lambda g: float((g["w"] * g["sh"]).sum() / g["w"].sum()), include_groups=False
    )
    partly_pids = sorted([p for p in sh_plates if 0.001 < ctrl_frac.get(p, 0.0) < 0.98])
    # Build 2D shadow mask per partly-shadowed plate from its controls
    masks = []
    for pid in partly_pids:
        g = ctrl_w[ctrl_w["plate"] == pid]
        H_sh, _, _ = np.histogram2d(g["dx"], g["dy"], bins=[edges, edges], weights=g["sh"])
        H_all, _, _ = np.histogram2d(g["dx"], g["dy"], bins=[edges, edges])
        M = np.divide(H_sh, H_all, out=np.zeros_like(H_sh, dtype=float), where=H_all > 0)
        M = gaussian_filter(M, sigma=1.0, mode="nearest")
        masks.append(M)

    safe_list = sorted(safe_plates)
    c_by_plate = {}
    for pid, grp in c_safe.groupby("plate"):
        ix = np.clip(np.searchsorted(edges, grp["dx"].to_numpy(), side="right") - 1, 0, n_bins - 1)
        iy = np.clip(np.searchsorted(edges, grp["dy"].to_numpy(), side="right") - 1, 0, n_bins - 1)
        c_by_plate[pid] = (ix, iy, len(grp))
    # Expected fraction under density_map for each mask
    mask_exp_fracs = [float((M * density_map).sum() / density_map.sum()) for M in masks]

    placebo_ratios = []
    for _ in range(1000):
        chosen = rng.choice(safe_list, size=len(masks), replace=False)
        obs_p, exp_p = 0.0, 0.0
        for pid, M, ef in zip(chosen, masks, mask_exp_fracs):
            if pid not in c_by_plate:
                continue
            ix, iy, n_c = c_by_plate[pid]
            obs_p += float(M[ix, iy].sum())
            exp_p += n_c * ef
        if exp_p > 0:
            placebo_ratios.append(obs_p / exp_p)

    results["placebo_shadow_cv"] = {
        "n_draws": len(placebo_ratios),
        "n_partly_shadowed_masks": len(masks),
        "median_ratio": round(float(np.median(placebo_ratios)), 4),
        "iqr": [round(float(np.quantile(placebo_ratios, 0.25)), 4), round(float(np.quantile(placebo_ratios, 0.75)), 4)],
        "p95_band": [round(float(np.quantile(placebo_ratios, 0.025)), 4), round(float(np.quantile(placebo_ratios, 0.975)), 4)],
    }
    return results


def two_by_two_schedule(cal_days, obs_days, win_days):
    a = sum(1 for d in cal_days if d in win_days and d in obs_days)
    b = sum(1 for d in cal_days if d in win_days and d not in obs_days)
    c = sum(1 for d in cal_days if d not in win_days and d in obs_days)
    dd = sum(1 for d in cal_days if d not in win_days and d not in obs_days)
    r1 = a / (a + b)
    r0 = c / (c + dd)
    rr = r1 / r0
    n = a + b + c + dd
    z = (a * dd - b * c) * math.sqrt(n) / math.sqrt((a + b) * (c + dd) * (a + c) * (b + dd))
    p2 = math.erfc(abs(z) / math.sqrt(2.0))
    return {"in": a, "in_total": a + b, "out": c, "out_total": c + dd, "rr": round(rr, 4), "z": round(z, 3), "p": round(p2, 4)}


def galactic_lat_deg(ra_deg, dec_deg):
    ra = np.radians(ra_deg)
    dec = np.radians(dec_deg)
    ra_gp = math.radians(192.85948)
    dec_gp = math.radians(27.12825)
    sin_b = np.sin(dec) * math.sin(dec_gp) + np.cos(dec) * math.cos(dec_gp) * np.cos(ra - ra_gp)
    return np.degrees(np.arcsin(np.clip(sin_b, -1.0, 1.0)))


def fit_nb_nuclear(df, treat_col, include_year=True):
    """Negative-binomial GLM with exposure offset and month-clustered SEs."""
    d = df.copy()
    ra_r = np.radians(d["ra_c"].to_numpy(float))
    doy = d["ut_dt"].dt.day_of_year.to_numpy(float)
    ang = 2.0 * math.pi * doy / 365.25

    X_dict = {
        "const": np.ones(len(d)),
        "treat": d[treat_col].to_numpy(float),
        "cos_ra": np.cos(ra_r),
        "sin_ra": np.sin(ra_r),
        "dec_z": (d["dec_c"].to_numpy(float) - d["dec_c"].mean()) / d["dec_c"].std(),
        "abs_b_z": (d["abs_b"].to_numpy(float) - d["abs_b"].mean()) / d["abs_b"].std(),
        "cos_yr": np.cos(ang),
        "sin_yr": np.sin(ang),
        "comp_z": (d["completeness"].to_numpy(float) - d["completeness"].mean()) / d["completeness"].std(),
        "fwhm_z": (d["fwhm_arcsec"].to_numpy(float) - d["fwhm_arcsec"].mean()) / d["fwhm_arcsec"].std(),
    }
    if include_year:
        yrs = sorted(d["year"].unique())[1:]
        for y in yrs:
            X_dict[f"yr_{y}"] = (d["year"] == y).astype(float).to_numpy()
    X = pd.DataFrame(X_dict, index=d.index)
    y = d["N"].to_numpy(float)
    offset = np.log(np.maximum(d["exp"].to_numpy(float), 1.0) / 45.0)
    groups = d["month"].to_numpy()

    # Estimate NB dispersion alpha via MLE, then fit GLM with cluster-robust SEs
    nb_mle = sm.NegativeBinomial(y, X, offset=offset).fit(disp=False, maxiter=200)
    alpha = float(np.clip(nb_mle.params.iloc[-1], 1e-4, 20.0))
    glm = sm.GLM(y, X, family=sm.families.NegativeBinomial(alpha=alpha), offset=offset).fit(
        cov_type="cluster", cov_kwds={"groups": groups}
    )
    b = float(glm.params["treat"])
    se = float(glm.bse["treat"])
    p = float(glm.pvalues["treat"])
    irr = math.exp(b)
    ci = [math.exp(b - 1.96 * se), math.exp(b + 1.96 * se)]

    # Raw per-plate ratio (exposure-weighted)
    in_m = d[treat_col] == 1
    raw_in = float(d.loc[in_m, "N"].sum() / (d.loc[in_m, "exp"].sum() / 45.0))
    raw_out = float(d.loc[~in_m, "N"].sum() / (d.loc[~in_m, "exp"].sum() / 45.0))
    return {
        "n_plates": int(len(d)),
        "in_plates": int(in_m.sum()),
        "in_nights": int(d.loc[in_m, "night"].nunique()),
        "raw_rate_ratio": round(raw_in / raw_out, 4),
        "adjusted_irr": round(irr, 4),
        "month_cluster_ci95": [round(ci[0], 4), round(ci[1], 4)],
        "p_value": round(p, 4),
        "alpha": round(alpha, 4),
        "n_params": int(X.shape[1]),
    }


def shifted_placebo_p(df, shot_dates, offsets, date_col, obs_irr, include_year=True, shifts=range(-60, 61, 4)):
    """Shifted-calendar placebo test excluding near-zero shifts (|shift| <= 7 d)."""
    vals = []
    for sh in shifts:
        if abs(sh) <= 7:
            continue
        win = set()
        for sd in shot_dates:
            for off in offsets:
                win.add((sd + timedelta(days=sh + off)).strftime("%Y-%m-%d"))
        tmp = df.copy()
        tmp["pl_treat"] = tmp[date_col].isin(win).astype(int)
        if tmp["pl_treat"].sum() < 5:
            continue
        try:
            r = fit_nb_nuclear(tmp, "pl_treat", include_year=include_year)["adjusted_irr"]
            vals.append(r)
        except Exception:
            continue
    if not vals:
        return None
    ge = sum(1 for v in vals if v >= obs_irr - 1e-12)
    return {"n_shifts": len(vals), "p_one_sided_exc": round((ge + 1) / (len(vals) + 1), 4)}


def main():
    parser = argparse.ArgumentParser(description="Independent full-catalog Palomar POSS-I v2 reanalysis.")
    parser.add_argument("--vasco-dir", required=True, help="Path to public dca-doherty/VASCO-ML checkout.")
    parser.add_argument("--hill-dir", required=True, help="Path to public donalhill/poss-transients checkout.")
    parser.add_argument("--out", default=DEFAULT_OUT, help="Output JSON path.")
    parser.add_argument("--n-boot", type=int, default=8000, help="Bootstrap iterations (default 8000).")
    args = parser.parse_args()

    v_cat_path = os.path.join(args.vasco_dir, "data", "vasco_catalog_v2.0.0.csv")
    v_ctrl_path = os.path.join(args.vasco_dir, "data", "brian_plate_aware_control_sample.csv")
    v_nuke_path = os.path.join(args.vasco_dir, "data", "nuclear_tests_1949_1957.csv")
    h_times_path = os.path.join(args.hill_dir, "data", "plate_times_all.csv")
    h_depth_path = os.path.join(args.hill_dir, "data", "plate_depth.csv")
    h_shots_path = os.path.join(args.hill_dir, "data", "us_shot_times.csv")

    provenance = {
        "vasco_ml_repo": "https://github.com/dca-doherty/VASCO-ML",
        "vasco_ml_commit": git_head(args.vasco_dir),
        "hill_repo": "https://github.com/donalhill/poss-transients",
        "hill_commit": git_head(args.hill_dir),
        "input_sha256": {
            "vasco_catalog_v2.0.0.csv": sha256_file(v_cat_path),
            "brian_plate_aware_control_sample.csv": sha256_file(v_ctrl_path),
            "nuclear_tests_1949_1957.csv": sha256_file(v_nuke_path),
            "plate_times_all.csv": sha256_file(h_times_path),
            "plate_depth.csv": sha256_file(h_depth_path),
            "us_shot_times.csv": sha256_file(h_shots_path),
        },
    }

    print("Loading public VASCO-ML v2.0.0 and donalhill/poss-transients tables...")
    cand = pd.read_csv(v_cat_path)
    ctrl = pd.read_csv(v_ctrl_path)
    nuke_all = pd.read_csv(v_nuke_path)
    h_times = pd.read_csv(h_times_path)
    h_depth = pd.read_csv(h_depth_path)
    h_shots = pd.read_csv(h_shots_path)

    # Map STScI plateID (e.g. 06CO) -> Region (e.g. XE002) using data/palomar/possi_e_plates.csv
    stsci_csv = os.path.join(REPO_DIR, "data", "palomar", "possi_e_plates.csv")
    stsci_df = pd.read_csv(stsci_csv)
    id_to_region = dict(zip(stsci_df["plateID"].astype(str), stsci_df["Region"].astype(str)))

    cand["plate"] = cand["Name"].astype(str)
    ctrl["plate"] = ctrl["plateID"].astype(str).map(id_to_region)
    if ctrl["plate"].isna().any():
        raise ValueError(f"Unmapped control plateIDs: {ctrl.loc[ctrl['plate'].isna(), 'plateID'].unique()[:5]}")
    h_times["plate"] = h_times["plate"].astype(str)
    h_depth["plate"] = h_depth["plate"].astype(str)

    # Parse timestamps (ISO8601 handles mixed HH:MM and HH:MM:SS)
    cand["vasco_dt"] = pd.to_datetime(cand["NEW_UT"], utc=True, format="ISO8601")
    ctrl["vasco_dt"] = pd.to_datetime(ctrl["UTobservation"], utc=True, format="ISO8601")
    h_times["hill_dt"] = pd.to_datetime(h_times["ut"], utc=True, format="ISO8601")
    h_times["hill_jd"] = series_to_jd(h_times["hill_dt"])

    # Plate metadata for the 635 VASCO plates (use candidate NEW_UT as authoritative VASCO v2.0.0 start time)
    vasco_plates = sorted(set(ctrl["plate"].unique()) | set(cand["plate"].unique()))
    plate_meta = pd.DataFrame({"plate": vasco_plates})
    vasco_plate_ut = cand.groupby("plate")["vasco_dt"].first().reset_index()
    plate_meta = plate_meta.merge(vasco_plate_ut, on="plate", how="left")
    plate_meta = plate_meta.merge(h_times[["plate", "hill_dt", "hill_jd", "ra_c", "dec_c", "exp"]], on="plate", how="left")
    plate_meta = plate_meta.merge(h_depth[["plate", "completeness", "fwhm_arcsec"]], on="plate", how="left")
    plate_meta["vasco_jd"] = series_to_jd(plate_meta["vasco_dt"])
    plate_meta["night"] = (plate_meta["hill_dt"] - pd.Timedelta(hours=12)).dt.strftime("%Y-%m-%d")

    cand = cand.merge(plate_meta[["plate", "vasco_jd", "hill_jd", "ra_c", "dec_c", "exp"]], on="plate", how="left")
    ctrl = ctrl.merge(plate_meta[["plate", "vasco_jd", "hill_jd", "ra_c", "dec_c", "exp"]], on="plate", how="left")
    cand["dx"], cand["dy"] = tangent_xy_deg(cand["RA"].to_numpy(), cand["Dec"].to_numpy(), cand["ra_c"].to_numpy(), cand["dec_c"].to_numpy())
    ctrl["dx"], ctrl["dy"] = tangent_xy_deg(ctrl["RA"].to_numpy(), ctrl["Dec"].to_numpy(), ctrl["ra_c"].to_numpy(), ctrl["dec_c"].to_numpy())

    # -------------------------------------------------------------------------
    # PART 1: EARTH'S SHADOW (POOLED vs WITHIN-PLATE + DENSITY + ML SENSITIVITY)
    # -------------------------------------------------------------------------
    print("Computing full-catalog shadow estimands...")
    # 1a. Geocentric corrected start (VASCO NEW_UT, cylindrical umbra R_E = 6371 km)
    cand["sh_geo"] = in_geo_shadow_vec(cand["RA"].to_numpy(), cand["Dec"].to_numpy(), cand["vasco_jd"].to_numpy(), topocentric=False, conical=False).astype(float)
    ctrl["sh_geo"] = in_geo_shadow_vec(ctrl["RA"].to_numpy(), ctrl["Dec"].to_numpy(), ctrl["vasco_jd"].to_numpy(), topocentric=False, conical=False).astype(float)

    # 1b. Topocentric exposure-integrated (Hill calibrated midpoint + duration, cylindrical umbra)
    cand["sh_int"] = exposure_shadow_fraction(cand["RA"].to_numpy(), cand["Dec"].to_numpy(), cand["hill_jd"].to_numpy(), cand["exp"].fillna(45.0).to_numpy(), n_steps=9, topocentric=True, conical=False)
    ctrl["sh_int"] = exposure_shadow_fraction(ctrl["RA"].to_numpy(), ctrl["Dec"].to_numpy(), ctrl["hill_jd"].to_numpy(), ctrl["exp"].fillna(45.0).to_numpy(), n_steps=9, topocentric=True, conical=False)

    # 1c. Conical umbra sensitivity (solar angular radius ~0.267 deg)
    cand["sh_int_conical"] = exposure_shadow_fraction(cand["RA"].to_numpy(), cand["Dec"].to_numpy(), cand["hill_jd"].to_numpy(), cand["exp"].fillna(45.0).to_numpy(), n_steps=9, topocentric=True, conical=True)
    ctrl["sh_int_conical"] = exposure_shadow_fraction(ctrl["RA"].to_numpy(), ctrl["Dec"].to_numpy(), ctrl["hill_jd"].to_numpy(), ctrl["exp"].fillna(45.0).to_numpy(), n_steps=9, topocentric=True, conical=True)

    def make_plate_table(c_sub, sh_col_c, sh_col_k, weight_col=None):
        ct = c_sub.copy()
        ct["w"] = 1.0 if weight_col is None else ct[weight_col].to_numpy(float)
        ct["O"] = ct["w"] * ct[sh_col_c]
        c_agg = ct.groupby("plate").agg(O=("O", "sum"), N=("w", "sum"))
        k_agg = ctrl.groupby("plate").agg(F=(sh_col_k, "sum"), K=(sh_col_k, "count"))
        pt = plate_meta[["plate", "night"]].merge(c_agg, on="plate", how="left").merge(k_agg, on="plate", how="left")
        pt[["O", "N", "F", "K"]] = pt[["O", "N", "F", "K"]].fillna(0.0)
        return pt

    pt_geo = make_plate_table(cand, "sh_geo", "sh_geo")
    pt_int_raw = make_plate_table(cand, "sh_int", "sh_int")
    pt_int_conical = make_plate_table(cand, "sh_int_conical", "sh_int_conical")
    pt_int_ml = make_plate_table(cand, "sh_int", "sh_int", weight_col="prob")
    q90 = float(cand["prob"].quantile(0.90))
    cand_top10 = cand[cand["prob"] >= q90].copy()
    pt_int_top10 = make_plate_table(cand_top10, "sh_int", "sh_int")

    shadow_out = {
        "catalog_counts": {
            "candidates": int(len(cand)),
            "controls": int(len(ctrl)),
            "plates": int(len(plate_meta)),
            "top_decile_prob_threshold": round(q90, 6),
            "top_decile_candidates": int(len(cand_top10)),
        },
        "geocentric_corrected_start": {
            "pooled": summarize_shadow_mode(pt_geo, mode="pooled", n_boot=args.n_boot),
            "matched_within_plate": summarize_shadow_mode(pt_geo, mode="matched", n_boot=args.n_boot),
        },
        "topocentric_exposure_integrated_raw": {
            "pooled": summarize_shadow_mode(pt_int_raw, mode="pooled", n_boot=args.n_boot),
            "matched_within_plate": summarize_shadow_mode(pt_int_raw, mode="matched", n_boot=args.n_boot),
        },
        "topocentric_exposure_integrated_conical_sensitivity": {
            "pooled": summarize_shadow_mode(pt_int_conical, mode="pooled", n_boot=args.n_boot),
            "matched_within_plate": summarize_shadow_mode(pt_int_conical, mode="matched", n_boot=args.n_boot),
        },
        "topocentric_exposure_integrated_ml_weighted": {
            "pooled": summarize_shadow_mode(pt_int_ml, mode="pooled", n_boot=args.n_boot),
            "matched_within_plate": summarize_shadow_mode(pt_int_ml, mode="matched", n_boot=args.n_boot),
        },
        "topocentric_exposure_integrated_top_decile_ml": {
            "pooled": summarize_shadow_mode(pt_int_top10, mode="pooled", n_boot=args.n_boot),
            "matched_within_plate": summarize_shadow_mode(pt_int_top10, mode="matched", n_boot=args.n_boot),
        },
    }

    print("Running tangent-plane density-matched shadow analysis + placebo-shadow CV...")
    cand_for_dens = cand[["plate", "dx", "dy", "prob"]].copy()
    cand_for_dens["sh"] = cand["sh_int"]
    ctrl_for_dens = ctrl[["plate", "dx", "dy"]].copy()
    ctrl_for_dens["sh"] = ctrl["sh_int"]
    dens_sigma2 = run_density_matched_shadow(cand_for_dens, ctrl_for_dens, plate_meta, sigma_bins=2.0, n_boot=args.n_boot)
    dens_sigma1 = run_density_matched_shadow(cand_for_dens, ctrl_for_dens, plate_meta, sigma_bins=1.0, n_boot=2000)
    dens_sigma3 = run_density_matched_shadow(cand_for_dens, ctrl_for_dens, plate_meta, sigma_bins=3.0, n_boot=2000)
    shadow_out["density_matched_within_plate"] = {
        "sigma_2_bins_0p2deg": dens_sigma2,
        "bandwidth_sensitivity": {
            "sigma_1_bin_0p1deg_raw_ratio": dens_sigma1["raw"]["ratio"],
            "sigma_2_bins_0p2deg_raw_ratio": dens_sigma2["raw"]["ratio"],
            "sigma_3_bins_0p3deg_raw_ratio": dens_sigma3["raw"]["ratio"],
        },
    }

    # -------------------------------------------------------------------------
    # PART 2: NUCLEAR-WINDOW ANALYSIS (SCHEDULE CALIBRATION + SURVEYED NB)
    # -------------------------------------------------------------------------
    print("Running nuclear-window schedule calibration and surveyed-plate NB models...")
    d_start = datetime(1949, 11, 19, tzinfo=timezone.utc)
    d_end = datetime(1957, 4, 28, tzinfo=timezone.utc)
    cal_days = [(d_start + timedelta(days=i)).strftime("%Y-%m-%d") for i in range((d_end - d_start).days + 1)]

    # Schedule comparison using the v1.0.2 nuclear calendar (326 window days) vs Hill calibrated dates
    from importlib.util import spec_from_file_location, module_from_spec
    spec = spec_from_file_location("audit_setR", os.path.join(REPO_DIR, "scripts", "palomar", "02_audit_palomar_setR.py"))
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    v1_nuke_dates = [datetime.strptime(s, "%Y-%m-%d").replace(tzinfo=timezone.utc) for s in mod.load_nuke_dates()]
    v1_nuke_win = {(nd + timedelta(days=off)).strftime("%Y-%m-%d") for nd in v1_nuke_dates for off in (-1, 0, 1)}

    stsci_plates = mod.parse_plate_list(clock_mode="decimal_hour")
    stsci_in_win = [p for p in stsci_plates if d_start <= p["dt"] <= d_end + timedelta(days=1)]
    stsci_north_days = {p["date"] for p in stsci_in_win if p["dec"] >= -3.5}
    stsci_all_days = {p["date"] for p in stsci_in_win}

    h_in_win = h_times[(h_times["hill_dt"] >= d_start) & (h_times["hill_dt"] <= d_end + timedelta(days=1))]
    hill_north_days = set(h_in_win.loc[h_in_win["dec_c"] >= -3.5, "hill_dt"].dt.strftime("%Y-%m-%d"))
    hill_all_days = set(h_in_win["hill_dt"].dt.strftime("%Y-%m-%d"))

    schedule_comp = {
        "stsci_raw_north": two_by_two_schedule(cal_days, stsci_north_days, v1_nuke_win),
        "hill_calibrated_north": two_by_two_schedule(cal_days, hill_north_days, v1_nuke_win),
        "stsci_raw_all_dec": two_by_two_schedule(cal_days, stsci_all_days, v1_nuke_win),
        "hill_calibrated_all_dec": two_by_two_schedule(cal_days, hill_all_days, v1_nuke_win),
    }

    # Surveyed-plate NB dataset (plates inside the 2,718-day UTC window)
    c_cnt = cand.groupby("plate").size().rename("N").reset_index()
    sh_flag = ctrl.groupby("plate")["sh_int"].sum().gt(0).rename("has_shadow").reset_index()
    nb_df = plate_meta.merge(c_cnt, on="plate", how="left").merge(sh_flag, on="plate", how="left")
    nb_df["N"] = nb_df["N"].fillna(0).astype(int)
    nb_df["has_shadow"] = nb_df["has_shadow"].fillna(False)
    nb_df["ut_dt"] = nb_df["hill_dt"]
    nb_df["utc_date"] = nb_df["hill_dt"].dt.strftime("%Y-%m-%d")
    nb_df["vasco_utc_date"] = nb_df["vasco_dt"].dt.strftime("%Y-%m-%d")
    nb_df["local_date"] = (nb_df["hill_dt"] - pd.Timedelta(hours=8)).dt.strftime("%Y-%m-%d")
    nb_df["year"] = nb_df["hill_dt"].dt.year
    nb_df["month"] = nb_df["hill_dt"].dt.strftime("%Y-%m")
    nb_df["abs_b"] = np.abs(galactic_lat_deg(nb_df["ra_c"].to_numpy(float), nb_df["dec_c"].to_numpy(float)))
    nb_df["exp"] = nb_df["exp"].fillna(45.0)
    nb_df["completeness"] = nb_df["completeness"].fillna(nb_df["completeness"].median())
    nb_df["fwhm_arcsec"] = nb_df["fwhm_arcsec"].fillna(nb_df["fwhm_arcsec"].median())

    nb_win = nb_df[(nb_df["hill_dt"] >= d_start) & (nb_df["hill_dt"] < d_end + timedelta(days=1))].copy()

    us_utc_dates = sorted({datetime.strptime(s[:10], "%Y-%m-%d") for s in h_shots["ut_datetime"].dropna().astype(str)})
    us_local_dates = sorted({datetime.strptime(s[:10], "%Y-%m-%d") for s in h_shots["local_date_as_listed"].dropna().astype(str)})
    ww_utc_dates = sorted({datetime.strptime(s[:10], "%Y-%m-%d") for s in nuke_all["Date"].dropna().astype(str)})

    def build_win(dates, offsets):
        return {(d + timedelta(days=o)).strftime("%Y-%m-%d") for d in dates for o in offsets}

    specs = [
        ("us_post_0_1_2_vasco_dates", us_utc_dates, (0, 1, 2), "vasco_utc_date"),
        ("us_post_0_1_2_hill_dates", us_utc_dates, (0, 1, 2), "utc_date"),
        ("us_symmetric_m1_0_p1_utc", us_utc_dates, (-1, 0, 1), "utc_date"),
        ("us_symmetric_m1_0_p1_local", us_local_dates, (-1, 0, 1), "local_date"),
        ("worldwide_symmetric_m1_0_p1_utc", ww_utc_dates, (-1, 0, 1), "utc_date"),
    ]

    nb_results = {}
    for name, s_dates, offs, dcol in specs:
        win_set = build_win(s_dates, offs)
        tmp = nb_win.copy()
        tmp["treat"] = tmp[dcol].isin(win_set).astype(int)
        res_full = fit_nb_nuclear(tmp, "treat", include_year=True)
        res_full["placebo"] = shifted_placebo_p(tmp, s_dates, offs, dcol, res_full["adjusted_irr"], include_year=True)
        res_noyr = fit_nb_nuclear(tmp, "treat", include_year=False)
        res_sunlit = fit_nb_nuclear(tmp[~tmp["has_shadow"]].copy(), "treat", include_year=True)
        nb_results[name] = {
            "primary_with_year_dummies": res_full,
            "sensitivity_no_year_dummies": res_noyr,
            "sensitivity_sunlit_only": res_sunlit,
        }

    out = {
        "provenance": provenance,
        "notes": {
            "status": "Exploratory full-catalog reanalysis from public upstream releases (not a preregistered protocol).",
            "cluster_bootstrap_caveat": "Shadow support spans only 6-8 nights (3 nights in top-decile matched), so percentile bootstrap CIs are finite-sample approximations.",
            "estimand_distinction": "Pooled compares total shadow-weighted counts across all 635 plates; matched_within_plate conditions on each partly-shadowed plate's own total (excluding 100%-shadowed XE422) and cannot detect a uniform whole-plate deficit.",
        },
        "shadow": shadow_out,
        "nuclear": {
            "schedule_date_calibration_comparison": schedule_comp,
            "surveyed_plates_nb_models": nb_results,
        },
    }

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote full-catalog Palomar v2 results to {args.out}")


if __name__ == "__main__":
    main()
