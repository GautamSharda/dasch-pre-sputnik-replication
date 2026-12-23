#!/usr/bin/env python3
"""
05_palomar_v21_beatriz_tests.py
Direct empirical tests addressing Beatriz Villarroel's review of v2.0.1:
  - Point (1): All-635-plate NB2 shadow regression adjusting a priori for independent
               physical covariates (dust E(B-V), completeness, FWHM, |b|, |beta|, exp)
               with ZERO plates selectively removed.
  - Point (2): Exact unattenuated within-plate Conditional-Poisson MLE (rho_MLE) comparing
               inside-shadow vs. outside-shadow density on the 6 resolved partial plates
               (eliminates the 1/[1 - f(1 - rho)] conditioning-on-total attenuation).
  - Point (3): Exact a priori Villarroel et al. (2025) sky footprint
               (100 <= RA <= 250 deg, Dec > 3 deg), avoiding Taurus-Perseus without
               removing plates based on transient counts.
  - Point (6): Palomar shadow deficit stratified by relative PSF width across all
               107,848 candidates in scored_catalog.zip (both relative to Hill's plate
               Gaia stellar FWHM and relative to each plate's median candidate FWHM).
  - Point (7): Full ML score decile curve (D0 -> D9) across all 635 plates and inside
               RA in [100, 250], Dec > 3, plus plate-permutation p-value, SHAP/plate-quality
               driver audit, and plate-covariate correlations for D9.

Outputs: data/palomar/v2/v21_beatriz_tests.json
"""
import argparse
import csv
import io
import json
import math
import os
import random
import statistics
import sys
import zipfile
from collections import Counter, defaultdict

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_DIR = os.path.dirname(os.path.dirname(SCRIPT_DIR))
sys.path.insert(0, SCRIPT_DIR)

import importlib.util
_spec = importlib.util.spec_from_file_location("palv2", os.path.join(SCRIPT_DIR, "04_palomar_v2_full_audit.py"))
palv2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(palv2)


def solve_cond_poisson_mle(plates_list):
    """
    Exact unattenuated Conditional-Poisson MLE for rho = lambda_dark / lambda_sun.
    Given (k_i = obs_dark_i, n_i = total_i, f_i = dark_weight_frac_i) on partial plates:
        k_i | n_i ~ Binomial(n_i, p_i(rho)),   p_i(rho) = (rho * f_i) / (rho * f_i + (1 - f_i))
    Solves sum_i k_i = sum_i n_i * p_i(rho) by monotone bisection, plus profile-likelihood 95% CI.
    Invariant to arbitrary per-plate rate nuisance parameters mu_i, and free of conditioning attenuation.
    """
    valid = [(k, n, f) for (k, n, f) in plates_list if n > 0 and 1e-6 < f < 1.0 - 1e-6]
    if not valid:
        return {"n_plates": 0, "rho_mle_unattenuated": None, "ci95_profile_likelihood": [None, None], "naive_within_ratio": None}
    tot_k = sum(k for k, _, _ in valid)
    tot_n = sum(n for _, n, _ in valid)
    naive_exp = sum(n * f for _, n, f in valid)
    naive_within = tot_k / naive_exp if naive_exp > 0 else None

    def exp_k(rho):
        return sum(n * (rho * f) / (rho * f + (1.0 - f)) for _, n, f in valid)

    def loglik(rho):
        if rho <= 0:
            return -1e30
        ll = 0.0
        for k, n, f in valid:
            p = (rho * f) / (rho * f + (1.0 - f))
            p = min(1.0 - 1e-15, max(1e-15, p))
            ll += k * math.log(p) + (n - k) * math.log(1.0 - p)
        return ll

    if tot_k <= 1e-9:
        rho_hat = 0.0
    elif tot_k >= tot_n - 1e-9:
        rho_hat = 1e6
    else:
        lo, hi = 1e-6, 100.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if exp_k(mid) < tot_k:
                lo = mid
            else:
                hi = mid
        rho_hat = 0.5 * (lo + hi)

    ll_max = loglik(max(rho_hat, 1e-9))
    target_ll = ll_max - 1.92072941  # 0.5 * chi2_1(0.95)
    if rho_hat <= 1e-6 or loglik(1e-6) >= target_ll:
        ci_lo = 0.0
    else:
        a, b = 1e-6, rho_hat
        for _ in range(60):
            m = 0.5 * (a + b)
            if loglik(m) < target_ll:
                a = m
            else:
                b = m
        ci_lo = 0.5 * (a + b)

    a, b = max(rho_hat, 1e-6), max(rho_hat * 20.0, 20.0)
    while loglik(b) > target_ll and b < 1e4:
        b *= 2.0
    for _ in range(60):
        m = 0.5 * (a + b)
        if loglik(m) > target_ll:
            a = m
        else:
            b = m
    ci_hi = 0.5 * (a + b)

    f_eff = sum(n * f for _, n, f in valid) / tot_n
    atten_at_035 = 0.35 / (1.0 - f_eff * (1.0 - 0.35))
    return {
        "n_plates": len(valid),
        "obs_dark": round(tot_k, 3),
        "total_n": round(tot_n, 3),
        "naive_within_ratio": round(naive_within, 4) if naive_within is not None else None,
        "rho_mle_unattenuated": round(rho_hat, 4),
        "ci95_profile_likelihood": [round(ci_lo, 4), round(ci_hi, 4)],
        "weighted_mean_shadow_frac_f": round(f_eff, 4),
        "naive_within_if_true_rho_0p35": round(atten_at_035, 4),
    }


def night_boot_pooled(plate_recs, n_boot=10000, seed=2026):
    """Exact UT-night block bootstrap for pooled Obs/Exp shadow ratio."""
    by_night = defaultdict(list)
    for r in plate_recs:
        by_night[r["night"]].append(r)
    nights = sorted(by_night.keys())
    n_nights = len(nights)
    obs = sum(r["obs_dark"] for r in plate_recs)
    tot_n = sum(r["n_cand"] for r in plate_recs)
    tot_ctrl = sum(r["n_ctrl"] for r in plate_recs)
    tot_dark_ctrl = sum(r["dark_ctrl"] for r in plate_recs)
    exp = tot_n * (tot_dark_ctrl / tot_ctrl) if tot_ctrl > 0 else 0.0
    ratio = obs / exp if exp > 0 else None

    rng = random.Random(seed)
    n_stats = [(
        sum(r["obs_dark"] for r in by_night[k]),
        sum(r["n_cand"] for r in by_night[k]),
        sum(r["dark_ctrl"] for r in by_night[k]),
        sum(r["n_ctrl"] for r in by_night[k]),
    ) for k in nights]

    boots = []
    undef = 0
    for _ in range(n_boot):
        bo = bn = bd = bc = 0.0
        for _ in range(n_nights):
            o, n, d, c = n_stats[rng.randrange(n_nights)]
            bo += o; bn += n; bd += d; bc += c
        if bc > 0 and bn > 0 and bd > 0:
            boots.append(bo / (bn * (bd / bc)))
        else:
            undef += 1
    boots.sort()
    lo = boots[int(0.025 * len(boots))] if boots else None
    hi = boots[min(len(boots) - 1, int(0.975 * len(boots)))] if boots else None
    n_sup = sum(1 for r in plate_recs if r["dark_ctrl"] > 0)
    return {
        "plates": len(plate_recs),
        "support_plates": n_sup,
        "nights": n_nights,
        "n_cand": round(tot_n, 2),
        "dark_ctrl": round(tot_dark_ctrl, 3),
        "total_ctrl": round(tot_ctrl, 1),
        "obs_dark": round(obs, 3),
        "exp_dark": round(exp, 3),
        "ratio": round(ratio, 4) if ratio is not None else None,
        "ci95_night_boot": [round(lo, 4) if lo is not None else None, round(hi, 4) if hi is not None else None],
        "undef_boots": undef,
    }


def night_boot_cond_mle(partial_recs, n_boot=5000, seed=2027):
    """UT-night block bootstrap for unattenuated Conditional-Poisson MLE on partial-shadow plates."""
    base = solve_cond_poisson_mle([(r["obs_dark"], r["n_cand"], r["f_dark"]) for r in partial_recs])
    by_night = defaultdict(list)
    for r in partial_recs:
        by_night[r["night"]].append(r)
    nights = sorted(by_night.keys())
    if not nights:
        base["ci95_night_boot"] = [None, None]
        return base
    rng = random.Random(seed)
    boots = []
    for _ in range(n_boot):
        sample = []
        for _ in range(len(nights)):
            sample.extend(by_night[nights[rng.randrange(len(nights))]])
        res = solve_cond_poisson_mle([(r["obs_dark"], r["n_cand"], r["f_dark"]) for r in sample])
        if res["rho_mle_unattenuated"] is not None:
            boots.append(res["rho_mle_unattenuated"])
    boots.sort()
    lo = boots[int(0.025 * len(boots))] if boots else None
    hi = boots[min(len(boots) - 1, int(0.975 * len(boots)))] if boots else None
    base["ci95_night_boot"] = [round(lo, 4) if lo is not None else None, round(hi, 4) if hi is not None else None]
    return base


def pearson_r(xs, ys):
    n = len(xs)
    if n < 5:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    dx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    dy = math.sqrt(sum((y - my) ** 2 for y in ys))
    if dx < 1e-12 or dy < 1e-12:
        return None
    r = num / (dx * dy)
    t = r * math.sqrt((n - 2) / max(1e-12, 1.0 - r * r))
    p = math.erfc(abs(t) / math.sqrt(2.0))
    return {"n": n, "r": round(r, 4), "t": round(t, 3), "p_approx": float(f"{p:.3e}")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vasco-dir", default="")
    ap.add_argument("--hill-dir", default="")
    ap.add_argument("--cache-dir", default=os.path.join(REPO_DIR, "cache", "palomar_v2"))
    ap.add_argument("--fetch", action="store_true")
    args = ap.parse_args()

    paths = palv2.locate_inputs(args.vasco_dir, args.hill_dir, args.cache_dir, fetch=args.fetch)

    # Load Hill plate calibration (midpoints, exp_min, dust, depth, fwhm)
    hill_times = {}
    with open(paths["plate_times_all.csv"]) as f:
        for row in csv.DictReader(f):
            hill_times[row["plate"].strip()] = row
    hill_depth = {}
    with open(paths["plate_depth.csv"]) as f:
        for row in csv.DictReader(f):
            hill_depth[row["plate"].strip()] = row
    hill_dust = {}
    with open(paths["plate_dust.csv"]) as f:
        for row in csv.DictReader(f):
            hill_dust[row["plate"].strip()] = row

    # Load plates.csv from our v2 output for STScI RA/Dec centers
    plate_meta = {}
    with open(os.path.join(REPO_DIR, "data", "palomar", "v2", "plates.csv")) as f:
        for row in csv.DictReader(f):
            plate_meta[row["region"].strip()] = row

    # Load scored_catalog.zip (all 107,875 rows: red_fits_fwhm, plate_quality, shap_top1_name, etc.)
    # Match to vasco_catalog_v2.0.0.csv by exact rounded (ra, dec) key (bijective 1-mas match verified in v2.0.1!)
    sc_by_coord = {}
    with zipfile.ZipFile(paths["scored_catalog.zip"]) as z:
        with z.open("scored_catalog.csv") as f:
            for row in csv.DictReader(io.TextIOWrapper(f, "utf-8")):
                ra = float(row["ra"]); dec = float(row["dec"])
                key = (round(ra, 5), round(dec, 5))
                fw = float(row["red_fits_fwhm"]) if row["red_fits_fwhm"].strip() else None
                snr = float(row["red_fits_snr"]) if row["red_fits_snr"].strip() else None
                ell = float(row["red_ellipticity"]) if row["red_ellipticity"].strip() else None
                sc_by_coord[key] = {
                    "red_fwhm_px": fw,
                    "red_snr": snr,
                    "red_ell": ell,
                    "plate_quality": row["plate_quality"].strip(),
                    "shap_top1": row["shap_top1_name"].strip(),
                }

    # Load VASCO-ML v2.0.0 catalog (107,875 rows) and controls (63,500 rows)
    cands_by_plate = defaultdict(list)
    all_probs = []
    matched_sc = 0
    for row in csv.DictReader(open(paths["vasco_catalog_v2.0.0.csv"])):
        reg = row["Name"].strip()
        ra = float(row["RA"]); dec = float(row["Dec"]); prob = float(row["prob"])
        key = (round(ra, 5), round(dec, 5))
        sc = sc_by_coord.get(key)
        if sc:
            matched_sc += 1
        cands_by_plate[reg].append({
            "ra": ra, "dec": dec, "prob": prob,
            "red_fwhm_px": sc["red_fwhm_px"] if sc else None,
            "red_snr": sc["red_snr"] if sc else None,
            "red_ell": sc["red_ell"] if sc else None,
            "plate_quality": sc["plate_quality"] if sc else "UNKNOWN",
            "shap_top1": sc["shap_top1"] if sc else "UNKNOWN",
        })
        all_probs.append(prob)
    print(f"Matched scored_catalog.zip features for {matched_sc}/{len(all_probs)} Palomar candidates.", flush=True)

    ctrls_by_plate = defaultdict(list)
    with open(paths["alina_control_sample_v2.0.0.csv"]) as f:
        for row in csv.DictReader(f):
            reg = row["Name"].strip()
            ctrls_by_plate[reg].append((float(row["RA"]), float(row["Dec"])))

    # Compute exact J2000 21-bin solar-disc obscuration fraction for every candidate & control
    plates = sorted(cands_by_plate.keys())
    jobs = []
    job_keys = []
    for reg in plates:
        ht = hill_times.get(reg)
        if not ht or not ht.get("ut"):
            continue
        jd_mid = palv2.dt_to_jd(palv2.parse_iso_dt(ht["ut"]))
        exp_min = float(ht["exp"])
        cpts = [(c["ra"], c["dec"]) for c in cands_by_plate[reg]]
        kpts = ctrls_by_plate[reg]
        jobs.append((jd_mid, exp_min, 21, 1, 0, cpts + kpts))
        job_keys.append((reg, len(cpts), len(kpts), ht["ut"][:10], exp_min))

    print(f"Running J2000 21-bin shadow geometry on {len(jobs)} plates...", flush=True)
    res_all = palv2.run_shadow_batch(jobs)

    # Attach obscuration fraction + both relative FWHM metrics to every candidate
    dark_by_plate = {}
    for (reg, nc, nk, night, exp_min), vals in zip(job_keys, res_all):
        c_obs = vals[:nc]
        k_obs = vals[nc:]
        # Plate-median red_fits_fwhm and Hill stellar fwhm_arcsec
        fws = [c["red_fwhm_px"] for c in cands_by_plate[reg] if c["red_fwhm_px"] is not None]
        med_fw_px = statistics.median(fws) if fws else None
        hd = hill_depth.get(reg)
        star_fwhm_arcsec = float(hd["fwhm_arcsec"]) if (hd and hd.get("fwhm_arcsec")) else None
        # Plate quality majority
        pq_counts = Counter(c["plate_quality"] for c in cands_by_plate[reg])
        pq_mode = pq_counts.most_common(1)[0][0] if pq_counts else "UNKNOWN"

        for c, ob in zip(cands_by_plate[reg], c_obs):
            c["obsc"] = ob
            if c["red_fwhm_px"] is not None and med_fw_px:
                c["rel_fwhm_plate"] = c["red_fwhm_px"] / med_fw_px
            else:
                c["rel_fwhm_plate"] = None
            if c["red_fwhm_px"] is not None and star_fwhm_arcsec:
                # DSS1 red plate pixel scale = 1.70 arcsec/pixel
                c["rel_fwhm_star"] = (c["red_fwhm_px"] * 1.70) / star_fwhm_arcsec
            else:
                c["rel_fwhm_star"] = None

        dark_by_plate[reg] = {
            "reg": reg,
            "night": night,
            "exp_min": exp_min,
            "ra0": float(plate_meta[reg]["ra_stsci"]),
            "dec0": float(plate_meta[reg]["dec_stsci"]),
            "plate_quality": pq_mode,
            "n_cand": nc,
            "obs_dark": sum(c_obs),
            "n_ctrl": nk,
            "dark_ctrl": sum(k_obs),
            "c_obs": c_obs,
            "k_obs": k_obs,
            "k_pts": ctrls_by_plate[reg],
        }

    # =========================================================================
    # TEST A (Point 3): Exact a priori Villarroel et al. (2025) footprint
    #   100 <= RA <= 250 deg AND Dec > 3 deg (object-level AND plate-center-level)
    # =========================================================================
    def run_footprint_cut(label, plate_filter_fn, obj_filter_fn):
        recs = []
        partial = []
        shadow_plates_detail = []
        for reg in plates:
            d = dark_by_plate[reg]
            if not plate_filter_fn(d):
                continue
            cs = [c for c in cands_by_plate[reg] if obj_filter_fn(c["ra"], c["dec"])]
            ks = [(pt, ob) for pt, ob in zip(d["k_pts"], d["k_obs"]) if obj_filter_fn(pt[0], pt[1])]
            if not ks:
                continue
            od = sum(c["obsc"] for c in cs)
            dk = sum(ob for _, ob in ks)
            rec = {
                "reg": reg, "night": d["night"], "n_cand": len(cs), "obs_dark": od,
                "n_ctrl": len(ks), "dark_ctrl": dk, "f_dark": dk / len(ks),
            }
            recs.append(rec)
            if dk > 0:
                ebv_val = float(hill_dust[reg]["ebv_plate"]) if (reg in hill_dust and hill_dust[reg].get("ebv_plate")) else None
                shadow_plates_detail.append({
                    "reg": reg, "night": d["night"], "ra0": round(d["ra0"], 2), "dec0": round(d["dec0"], 2),
                    "plate_quality": d["plate_quality"],
                    "n_cand": len(cs), "obs_dark": round(od, 2), "n_ctrl": len(ks), "dark_ctrl": round(dk, 2),
                    "f_dark": round(dk / len(ks), 4),
                    "ebv_plate": round(ebv_val, 4) if ebv_val is not None else None,
                })
            if 0 < dk < len(ks) and len(cs) > 0:
                partial.append(rec)
        pooled = night_boot_pooled(recs, n_boot=10000, seed=301)
        mle = night_boot_cond_mle(partial, n_boot=5000, seed=302) if partial else None
        return {
            "label": label,
            "pooled": pooled,
            "within_unattenuated_mle": mle,
            "shadow_supporting_plates": shadow_plates_detail,
        }

    in_v25 = lambda ra, dec: (100.0 <= ra <= 250.0) and (dec > 3.0)
    point3_all_sky = run_footprint_cut("All 635 northern plates (no plates removed)", lambda d: True, lambda ra, dec: True)
    point3_obj_cut = run_footprint_cut("Object-level RA in [100,250], Dec > 3", lambda d: True, in_v25)
    point3_plate_cut = run_footprint_cut("Plate-center RA in [100,250], Dec > 3", lambda d: in_v25(d["ra0"], d["dec0"]), lambda ra, dec: True)

    sorted_p = sorted(all_probs)
    decile_edges = [sorted_p[int(len(sorted_p) * q / 10.0)] for q in range(10)] + [1.01]
    d9_thresh = decile_edges[9]

    def run_d9_cut(label, plate_filter_fn, obj_filter_fn):
        recs = []
        partial = []
        for reg in plates:
            d = dark_by_plate[reg]
            if not plate_filter_fn(d):
                continue
            cs = [c for c in cands_by_plate[reg] if c["prob"] >= d9_thresh and obj_filter_fn(c["ra"], c["dec"])]
            ks = [(pt, ob) for pt, ob in zip(d["k_pts"], d["k_obs"]) if obj_filter_fn(pt[0], pt[1])]
            if not ks:
                continue
            od = sum(c["obsc"] for c in cs)
            dk = sum(ob for _, ob in ks)
            rec = {"reg": reg, "night": d["night"], "n_cand": len(cs), "obs_dark": od,
                   "n_ctrl": len(ks), "dark_ctrl": dk, "f_dark": dk / len(ks)}
            recs.append(rec)
            if 0 < dk < len(ks) and len(cs) > 0:
                partial.append(rec)
        return {
            "label": label,
            "pooled": night_boot_pooled(recs, n_boot=10000, seed=303),
            "within_unattenuated_mle": night_boot_cond_mle(partial, n_boot=5000, seed=304) if partial else None,
        }

    point3_d9_v25 = run_d9_cut("D9 inside RA in [100,250], Dec > 3", lambda d: True, in_v25)
    point3_d9_good_only = run_d9_cut("D9 on plate_quality == GOOD plates only", lambda d: d["plate_quality"] == "GOOD", lambda ra, dec: True)

    # =========================================================================
    # TEST B (Point 2): Unattenuated Conditional-Poisson MLE on 6 resolved partial plates
    # =========================================================================
    unshadowed_regs = [reg for reg in plates if dark_by_plate[reg]["dark_ctrl"] == 0]
    grid = [[0.0] * 60 for _ in range(60)]
    for reg in unshadowed_regs:
        d = dark_by_plate[reg]
        basis = palv2.tangent_basis(d["ra0"], d["dec0"])
        for c in cands_by_plate[reg]:
            xi, eta = palv2.gnomonic_project(c["ra"], c["dec"], basis)
            if -3.0 <= xi < 3.0 and -3.0 <= eta < 3.0:
                grid[int((eta + 3.0) * 10.0)][int((xi + 3.0) * 10.0)] += 1.0
    sm = palv2.gaussian_smooth_2d(grid, sigma=2.0)

    partial_emp_recs = []
    partial_unif_recs = []
    partial_ctrl_recs = []
    resolved_6 = ["XE356", "XE369", "XE413", "XE415", "XE472", "XE532"]
    for reg in resolved_6:
        d = dark_by_plate[reg]
        basis = palv2.tangent_basis(d["ra0"], d["dec0"])
        bin_pts = []
        bin_w = []
        for iy in range(60):
            eta_d = -2.95 + iy * 0.1
            for ix in range(60):
                xi_d = -2.95 + ix * 0.1
                ra, dec = palv2.gnomonic_deproject(xi_d, eta_d, basis)
                bin_pts.append((ra, dec))
                bin_w.append(sm[iy][ix])
        ht = hill_times[reg]
        jd_mid = palv2.dt_to_jd(palv2.parse_iso_dt(ht["ut"]))
        ob_grid = palv2.run_shadow_batch([(jd_mid, float(ht["exp"]), 21, 1, 0, bin_pts)])[0]
        f_unif = sum(ob_grid) / len(ob_grid)
        f_emp = sum(ob * w for ob, w in zip(ob_grid, bin_w)) / sum(bin_w)

        c_in = []
        for c in cands_by_plate[reg]:
            xi, eta = palv2.gnomonic_project(c["ra"], c["dec"], basis)
            if -3.0 <= xi < 3.0 and -3.0 <= eta < 3.0:
                c_in.append(c)
        n_c = len(c_in)
        o_c = sum(c["obsc"] for c in c_in)
        partial_ctrl_recs.append({"reg": reg, "night": d["night"], "n_cand": d["n_cand"], "obs_dark": d["obs_dark"], "f_dark": d["dark_ctrl"] / d["n_ctrl"]})
        partial_unif_recs.append({"reg": reg, "night": d["night"], "n_cand": n_c, "obs_dark": o_c, "f_dark": f_unif})
        partial_emp_recs.append({"reg": reg, "night": d["night"], "n_cand": n_c, "obs_dark": o_c, "f_dark": f_emp})

    point2_mle = {
        "resolved_6_raw_controls": night_boot_cond_mle(partial_ctrl_recs, n_boot=5000, seed=201),
        "resolved_6_central_uniform_grid": night_boot_cond_mle(partial_unif_recs, n_boot=5000, seed=202),
        "resolved_6_central_empirical_density": night_boot_cond_mle(partial_emp_recs, n_boot=5000, seed=203),
        "resolved_5_no_XE415_empirical_density": night_boot_cond_mle([r for r in partial_emp_recs if r["reg"] != "XE415"], n_boot=5000, seed=204),
        "per_plate_details": [
            {
                "reg": r["reg"], "n_central": r["n_cand"], "obs_dark": round(r["obs_dark"], 2),
                "f_unif": round(u["f_dark"], 4), "f_emp": round(r["f_dark"], 4),
                "plate_direct_odds_rho": round((r["obs_dark"] / r["f_dark"]) / max(1e-6, (r["n_cand"] - r["obs_dark"]) / (1.0 - r["f_dark"])), 3),
            }
            for r, u in zip(partial_emp_recs, partial_unif_recs)
        ],
    }

    # =========================================================================
    # TEST C (Point 1): All-635-Plate NB2 Shadow Regression (ZERO Plates Removed!)
    #   Note: palv2.fit_count_model extracts treatment coefficient from the LAST column of X!
    # =========================================================================
    nb_rows = []
    for reg in plates:
        d = dark_by_plate[reg]
        hd = hill_depth.get(reg)
        hu = hill_dust.get(reg)
        if not hd or not hu:
            continue
        try:
            comp = float(hd["completeness"])
            fwhm = float(hd["fwhm_arcsec"])
            ebv = float(hu["ebv_plate"])
        except (ValueError, KeyError, TypeError):
            continue
        b_abs = abs(palv2.gal_b_deg(d["ra0"], d["dec0"]))
        ecl_abs = abs(math.degrees(palv2.ecl_lat_rad(d["ra0"], d["dec0"])))
        nb_rows.append({
            "reg": reg, "y": float(d["n_cand"]), "off": math.log(d["exp_min"] / 45.0),
            "f_dark": d["dark_ctrl"] / d["n_ctrl"],
            "ebv": ebv, "log_ebv": math.log(max(0.005, ebv)),
            "comp": comp, "fwhm": fwhm, "b_abs": b_abs, "ecl_abs": ecl_abs,
            "month": d["night"][:7], "in_v25": in_v25(d["ra0"], d["dec0"]),
        })

    def fit_shadow_nb(label, predictor_key, covar_names, subset_rows):
        ys = [r["y"] for r in subset_rows]
        offs = [r["off"] for r in subset_rows]
        clusters = [r["month"] for r in subset_rows]
        # Predictor MUST be the LAST column of X for palv2.fit_count_model!
        X = [[1.0] + [r[c] for c in covar_names] + [r[predictor_key]] for r in subset_rows]
        res = palv2.fit_count_model(ys, X, offs, clusters, family="NB2")
        irr = res["adjusted"]
        lo, hi = res["low"], res["high"]
        beta = math.log(irr)
        tc = palv2.t_crit_975(res["months"] - 1)
        se = (math.log(hi) - beta) / tc if tc > 0 else 0.0
        tstat = beta / se if se > 0 else 0.0
        p2 = math.erfc(abs(tstat) / math.sqrt(2.0))
        return {
            "label": label, "n_plates": len(subset_rows), "n_clusters": res["months"],
            "predictor": predictor_key, "covariates": covar_names,
            "beta": round(beta, 4), "se_cr1": round(se, 4), "t_stat": round(tstat, 3),
            "p_approx_2sided": round(p2, 4), "irr_full_shadow": round(irr, 4),
            "ci95": [round(lo, 4), round(hi, 4)], "alpha_nb2": round(res["alpha"], 4),
        }

    v25_nb_rows = [r for r in nb_rows if r["in_v25"]]
    point1_nb2 = {
        "all_plates_unadjusted": fit_shadow_nb("All 635 plates (exposure offset only)", "f_dark", [], nb_rows),
        "all_plates_dust_comp_sky": fit_shadow_nb("All 635 plates (dust + completeness + FWHM + |b| + |beta|)", "f_dark", ["log_ebv", "comp", "fwhm", "b_abs", "ecl_abs"], nb_rows),
        "v25_footprint_unadjusted": fit_shadow_nb("RA [100,250], Dec > 3 (exposure offset only)", "f_dark", [], v25_nb_rows),
        "v25_footprint_dust_comp_sky": fit_shadow_nb("RA [100,250], Dec > 3 (dust + comp + FWHM + |b| + |beta|)", "f_dark", ["log_ebv", "comp", "fwhm", "b_abs", "ecl_abs"], v25_nb_rows),
    }

    # =========================================================================
    # TEST D (Point 7): Full ML Decile Curve (D0 -> D9) + D9 Forensic Audit
    # =========================================================================
    decile_curve_all = []
    decile_curve_v25 = []
    for dec_i in range(10):
        lo_p = decile_edges[dec_i]
        hi_p = decile_edges[dec_i + 1]
        recs_all = []
        recs_v25 = []
        partial_all = []
        for reg in plates:
            d = dark_by_plate[reg]
            cs = [c for c in cands_by_plate[reg] if lo_p <= c["prob"] < hi_p]
            od = sum(c["obsc"] for c in cs)
            rec = {"reg": reg, "night": d["night"], "n_cand": len(cs), "obs_dark": od,
                   "n_ctrl": d["n_ctrl"], "dark_ctrl": d["dark_ctrl"], "f_dark": d["dark_ctrl"] / d["n_ctrl"]}
            recs_all.append(rec)
            if 0 < d["dark_ctrl"] < d["n_ctrl"] and len(cs) > 0:
                partial_all.append(rec)
            cs_v = [c for c in cs if in_v25(c["ra"], c["dec"])]
            ks_v = [(pt, ob) for pt, ob in zip(d["k_pts"], d["k_obs"]) if in_v25(pt[0], pt[1])]
            if ks_v:
                recs_v25.append({
                    "reg": reg, "night": d["night"], "n_cand": len(cs_v),
                    "obs_dark": sum(c["obsc"] for c in cs_v),
                    "n_ctrl": len(ks_v), "dark_ctrl": sum(ob for _, ob in ks_v),
                    "f_dark": sum(ob for _, ob in ks_v) / len(ks_v),
                })
        cnts = [r["n_cand"] for r in recs_all]
        mu = statistics.mean(cnts)
        fano = statistics.variance(cnts) / mu if mu > 0 else 0.0
        zero_frac = sum(1 for x in cnts if x == 0) / len(cnts)
        p_all = night_boot_pooled(recs_all, n_boot=5000, seed=700 + dec_i)
        p_all["decile"] = f"D{dec_i}"
        p_all["prob_range"] = [round(lo_p, 4), round(min(1.0, hi_p), 4)]
        p_all["plate_fano"] = round(fano, 2)
        p_all["zero_plate_frac"] = round(zero_frac, 3)
        p_all["within_mle"] = solve_cond_poisson_mle([(r["obs_dark"], r["n_cand"], r["f_dark"]) for r in partial_all])
        decile_curve_all.append(p_all)

        p_v25 = night_boot_pooled(recs_v25, n_boot=5000, seed=800 + dec_i)
        p_v25["decile"] = f"D{dec_i}"
        decile_curve_v25.append(p_v25)

    # D9 breakdown on the 8 shadowed plates + plate_quality distribution + covariate correlations
    d9_shadow_plates = []
    d9_fracs, p_n, p_ebv, p_comp, p_fwhm, p_babs = [], [], [], [], [], []
    pq_d9_totals = Counter()
    pq_plate_totals = Counter()
    d9_shap_counter = Counter()
    for reg in plates:
        d = dark_by_plate[reg]
        d9_c = [c for c in cands_by_plate[reg] if c["prob"] >= d9_thresh]
        pq_plate_totals[d["plate_quality"]] += 1
        pq_d9_totals[d["plate_quality"]] += len(d9_c)
        for c in d9_c:
            d9_shap_counter[c["shap_top1"]] += 1
        frac = len(d9_c) / max(1, d["n_cand"])
        if d["dark_ctrl"] > 0:
            d9_shadow_plates.append({
                "reg": reg, "night": d["night"], "ra0": round(d["ra0"], 2), "dec0": round(d["dec0"], 2),
                "in_v25": in_v25(d["ra0"], d["dec0"]), "plate_quality": d["plate_quality"],
                "n_all": d["n_cand"], "n_d9": len(d9_c), "d9_frac": round(frac, 4),
                "d9_obs_dark": round(sum(c["obsc"] for c in d9_c), 2),
                "dark_ctrl_frac": round(d["dark_ctrl"] / d["n_ctrl"], 4),
            })
        if reg in hill_depth and reg in hill_dust:
            try:
                p_n.append(math.log1p(d["n_cand"]))
                p_ebv.append(float(hill_dust[reg]["ebv_plate"]))
                p_comp.append(float(hill_depth[reg]["completeness"]))
                p_fwhm.append(float(hill_depth[reg]["fwhm_arcsec"]))
                p_babs.append(abs(palv2.gal_b_deg(d["ra0"], d["dec0"])))
                d9_fracs.append(frac)
            except (ValueError, KeyError, TypeError):
                pass

    # Exact plate-permutation p-value of D9 pooled ratio (20,000 random assignments of the 8 real shadow masks)
    f_masks = [dark_by_plate[r]["dark_ctrl"] / dark_by_plate[r]["n_ctrl"] for r in plates if dark_by_plate[r]["dark_ctrl"] > 0]
    d9_counts_all = [sum(1 for c in cands_by_plate[r] if c["prob"] >= d9_thresh) for r in plates]
    obs_d9_ratio = decile_curve_all[9]["ratio"]
    rng_p = random.Random(2029)
    n_perm = 20000
    le_cnt = 0
    sum_f = sum(f_masks)
    tot_d9 = sum(d9_counts_all)
    exp_d9 = tot_d9 * (sum_f / len(plates))
    for _ in range(n_perm):
        picked = rng_p.sample(d9_counts_all, len(f_masks))
        sim_obs = sum(c * f for c, f in zip(picked, f_masks))
        if (sim_obs / exp_d9) <= obs_d9_ratio + 1e-12:
            le_cnt += 1
    d9_perm_p_one_sided = (le_cnt + 1) / (n_perm + 1)

    # =========================================================================
    # TEST E (Point 6): Palomar Shadow Ratio Stratified by Relative FWHM
    #   (1) Relative to each plate's median candidate red_fits_fwhm (pure internal!)
    #   (2) Relative to Hill's plate Gaia stellar fwhm_arcsec (red_fits_fwhm * 1.70 / star_fwhm)
    # =========================================================================
    def run_fwhm_strata(field_key, bins):
        out_bins = []
        for blab, lo_f, hi_f in bins:
            recs_all = []
            recs_v25 = []
            partial_all = []
            for reg in plates:
                d = dark_by_plate[reg]
                cs = [c for c in cands_by_plate[reg] if c[field_key] is not None and lo_f <= c[field_key] < hi_f]
                od = sum(c["obsc"] for c in cs)
                rec = {"reg": reg, "night": d["night"], "n_cand": len(cs), "obs_dark": od,
                       "n_ctrl": d["n_ctrl"], "dark_ctrl": d["dark_ctrl"], "f_dark": d["dark_ctrl"] / d["n_ctrl"]}
                recs_all.append(rec)
                if 0 < d["dark_ctrl"] < d["n_ctrl"] and len(cs) > 0:
                    partial_all.append(rec)
                cs_v = [c for c in cs if in_v25(c["ra"], c["dec"])]
                ks_v = [(pt, ob) for pt, ob in zip(d["k_pts"], d["k_obs"]) if in_v25(pt[0], pt[1])]
                if ks_v:
                    recs_v25.append({
                        "reg": reg, "night": d["night"], "n_cand": len(cs_v),
                        "obs_dark": sum(c["obsc"] for c in cs_v),
                        "n_ctrl": len(ks_v), "dark_ctrl": sum(ob for _, ob in ks_v),
                    })
            out_bins.append({
                "bin": blab, "range": [lo_f, hi_f],
                "all_sky": night_boot_pooled(recs_all, n_boot=5000, seed=900 + len(out_bins)),
                "v25_footprint": night_boot_pooled(recs_v25, n_boot=5000, seed=950 + len(out_bins)),
                "within_mle": solve_cond_poisson_mle([(r["obs_dark"], r["n_cand"], r["f_dark"]) for r in partial_all]),
            })
        return out_bins

    fwhm_plate_bins = [
        ("very_narrow_lt_0p70", 0.0, 0.70),
        ("slight_narrow_070_090", 0.70, 0.90),
        ("median_090_115", 0.90, 1.15),
        ("broad_115_150", 1.15, 1.50),
        ("very_broad_ge_150", 1.50, 999.0),
    ]
    fwhm_star_bins = [
        ("sub_stellar_lt_1p00", 0.0, 1.00),
        ("narrow_1p00_1p35", 1.00, 1.35),
        ("typical_1p35_1p75", 1.35, 1.75),
        ("broad_1p75_2p25", 1.75, 2.25),
        ("very_broad_ge_2p25", 2.25, 999.0),
    ]
    palomar_fwhm_plate = run_fwhm_strata("rel_fwhm_plate", fwhm_plate_bins)
    palomar_fwhm_star = run_fwhm_strata("rel_fwhm_star", fwhm_star_bins)

    # Exact plate-permutation p-values inside RA [100,250], Dec > 3 (N_sup = 2 plates: XE369, XE422)
    v25_plates_list = [r for r in plates if in_v25(dark_by_plate[r]["ra0"], dark_by_plate[r]["dec0"])]
    v25_f_masks = [dark_by_plate[r]["dark_ctrl"] / dark_by_plate[r]["n_ctrl"] for r in v25_plates_list if dark_by_plate[r]["dark_ctrl"] > 0]
    v25_cnt_all = [dark_by_plate[r]["n_cand"] for r in v25_plates_list]
    v25_cnt_d9 = [sum(1 for c in cands_by_plate[r] if c["prob"] >= d9_thresh) for r in v25_plates_list]
    v25_exp_all = sum(v25_cnt_all) * (sum(v25_f_masks) / len(v25_plates_list))
    v25_exp_d9 = sum(v25_cnt_d9) * (sum(v25_f_masks) / len(v25_plates_list))
    obs_v25_all = point3_plate_cut["pooled"]["ratio"]
    obs_v25_d9 = point3_d9_v25["pooled"]["ratio"]
    rng_v = random.Random(2030)
    n_perm_v = 50000
    le_va = sum(1 for _ in range(n_perm_v) if (sum(c * f for c, f in zip(rng_v.sample(v25_cnt_all, len(v25_f_masks)), v25_f_masks)) / v25_exp_all) <= obs_v25_all + 1e-12)
    le_vd = sum(1 for _ in range(n_perm_v) if (sum(c * f for c, f in zip(rng_v.sample(v25_cnt_d9, len(v25_f_masks)), v25_f_masks)) / v25_exp_d9) <= obs_v25_d9 + 1e-12)
    v25_perm_p_all = (le_va + 1) / (n_perm_v + 1)
    v25_perm_p_d9 = (le_vd + 1) / (n_perm_v + 1)

    # Bin-specific empirical 60x60 gnomonic density MLE on 6 resolved partial plates (D9 & rel_fwhm_star)
    unsh_proj = []
    for reg in unshadowed_regs:
        d = dark_by_plate[reg]
        basis = palv2.tangent_basis(d["ra0"], d["dec0"])
        for c in cands_by_plate[reg]:
            xi, eta = palv2.gnomonic_project(c["ra"], c["dec"], basis)
            if -3.0 <= xi < 3.0 and -3.0 <= eta < 3.0:
                unsh_proj.append((int((xi + 3.0) * 10.0), int((eta + 3.0) * 10.0), c))
    # Precompute 60x60 shadow grid and central candidates for the 6 resolved partial plates
    p6_grid_ob = {}
    p6_cands_in = {}
    for reg in resolved_6:
        d = dark_by_plate[reg]
        basis = palv2.tangent_basis(d["ra0"], d["dec0"])
        pts = [palv2.gnomonic_deproject(-2.95 + ix * 0.1, -2.95 + iy * 0.1, basis) for iy in range(60) for ix in range(60)]
        ht = hill_times[reg]
        jd_mid = palv2.dt_to_jd(palv2.parse_iso_dt(ht["ut"]))
        p6_grid_ob[reg] = palv2.run_shadow_batch([(jd_mid, float(ht["exp"]), 21, 1, 0, pts)])[0]
        p6_cands_in[reg] = [c for c in cands_by_plate[reg] if -3.0 <= palv2.gnomonic_project(c["ra"], c["dec"], basis)[0] < 3.0 and -3.0 <= palv2.gnomonic_project(c["ra"], c["dec"], basis)[1] < 3.0]

    def emp_mle_for_subset(pred_fn):
        g = [[0.0] * 60 for _ in range(60)]
        for ix, iy, c in unsh_proj:
            if pred_fn(c):
                g[iy][ix] += 1.0
        sm_sub = palv2.gaussian_smooth_2d(g, sigma=2.0)
        fw = [sm_sub[iy][ix] for iy in range(60) for ix in range(60)]
        sw = sum(fw)
        plist = []
        for reg in resolved_6:
            f_emp = sum(o * w for o, w in zip(p6_grid_ob[reg], fw)) / sw
            sub = [c for c in p6_cands_in[reg] if pred_fn(c)]
            plist.append((sum(c["obsc"] for c in sub), len(sub), f_emp))
        return solve_cond_poisson_mle(plist)

    d9_emp_mle = emp_mle_for_subset(lambda c: c["prob"] >= d9_thresh)
    fwhm_star_emp_mle = {}
    for blab, lo_f, hi_f in fwhm_star_bins:
        fwhm_star_emp_mle[blab] = emp_mle_for_subset(lambda c, lo=lo_f, hi=hi_f: c["rel_fwhm_star"] is not None and lo <= c["rel_fwhm_star"] < hi)
    # XE415 per-bin breakdown (demonstrating cross-plate PSF width gradient: deficit at narrow + excess at broad!)
    xe415_fwhm_gradient = []
    f_emp_415 = next(r["f_emp"] for r in point2_mle["per_plate_details"] if r["reg"] == "XE415")
    for blab, lo_f, hi_f in fwhm_star_bins:
        sub = [c for c in p6_cands_in["XE415"] if c["rel_fwhm_star"] is not None and lo_f <= c["rel_fwhm_star"] < hi_f]
        dk = sum(c["obsc"] for c in sub)
        sn = sum(1.0 - c["obsc"] for c in sub)
        rho = (dk / f_emp_415) / max(1e-6, sn / (1.0 - f_emp_415))
        xe415_fwhm_gradient.append({"bin": blab, "n_central": len(sub), "dark": round(dk, 2), "sunlit": round(sn, 2), "direct_rho": round(rho, 3)})

    out = {
        "point1_all635_nb2_no_removal": point1_nb2,
        "point2_unattenuated_within_mle": point2_mle,
        "point3_v25_footprint_RA100_250_Decgt3": {
            "all_sky_635": point3_all_sky,
            "v25_object_level": point3_obj_cut,
            "v25_plate_center_level": point3_plate_cut,
            "v25_d9_object_level": point3_d9_v25,
            "d9_good_quality_plates_only": point3_d9_good_only,
            "v25_2plate_permutation_p_all": round(v25_perm_p_all, 5),
            "v25_2plate_permutation_p_d9": round(v25_perm_p_d9, 5),
        },
        "point6_palomar_rel_fwhm_strata": {
            "relative_to_plate_median_cand_fwhm": palomar_fwhm_plate,
            "relative_to_hill_gaia_stellar_fwhm": palomar_fwhm_star,
            "empirical_density_within_mle_by_rel_star": fwhm_star_emp_mle,
            "xe415_cross_plate_fwhm_gradient": xe415_fwhm_gradient,
        },
        "point7_ml_decile_audit": {
            "d9_prob_threshold": round(d9_thresh, 5),
            "d9_plate_permutation_p_one_sided": round(d9_perm_p_one_sided, 5),
            "d9_empirical_density_within_mle": d9_emp_mle,
            "d9_by_plate_quality": {k: {"plates": pq_plate_totals[k], "d9_count": pq_d9_totals[k], "d9_per_plate": round(pq_d9_totals[k] / max(1, pq_plate_totals[k]), 2)} for k in sorted(pq_plate_totals)},
            "d9_top1_shap_features": dict(d9_shap_counter.most_common(8)),
            "deciles_all_sky": decile_curve_all,
            "deciles_v25_footprint": decile_curve_v25,
            "d9_on_8_shadowed_plates": d9_shadow_plates,
            "d9_frac_plate_covariate_correlations": {
                "vs_log_n_vasco": pearson_r(p_n, d9_fracs),
                "vs_ebv_dust": pearson_r(p_ebv, d9_fracs),
                "vs_completeness": pearson_r(p_comp, d9_fracs),
                "vs_fwhm_arcsec": pearson_r(p_fwhm, d9_fracs),
                "vs_abs_gal_b": pearson_r(p_babs, d9_fracs),
            },
        },
    }
    out_path = os.path.join(REPO_DIR, "data", "palomar", "v2", "v21_beatriz_tests.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}\n")

    print("=== POINT 3: Villarroel (2025) Footprint RA [100,250], Dec > 3 ===")
    for k in ("all_sky_635", "v25_object_level", "v25_plate_center_level", "v25_d9_object_level", "d9_good_quality_plates_only"):
        r = out["point3_v25_footprint_RA100_250_Decgt3"][k]
        p = r["pooled"]
        m = r["within_unattenuated_mle"]
        m_str = f"MLE={m['rho_mle_unattenuated']} {m['ci95_profile_likelihood']}" if m else "MLE=None"
        print(f"  {r['label']:44s}: plates={p['plates']:3d} (sup={p['support_plates']}) obs={p['obs_dark']:6.1f} exp={p['exp_dark']:6.1f} ratio={p['ratio']} CI={p['ci95_night_boot']} | {m_str}")

    print("\n=== POINT 1: All-Plates NB2 Shadow Regression (ZERO Plates Removed!) ===")
    for k, v in point1_nb2.items():
        print(f"  {v['label']:58s}: IRR={v['irr_full_shadow']:.3f} {v['ci95']} (t={v['t_stat']:+.2f}, p={v['p_approx_2sided']:.4f})")

    print("\n=== POINT 2: Unattenuated Within-Plate Conditional-Poisson MLE (6 Partial Plates) ===")
    for k in ("resolved_6_raw_controls", "resolved_6_central_uniform_grid", "resolved_6_central_empirical_density", "resolved_5_no_XE415_empirical_density"):
        v = point2_mle[k]
        print(f"  {k:40s}: naive={v['naive_within_ratio']} -> unattenuated_MLE={v['rho_mle_unattenuated']} (prof95={v['ci95_profile_likelihood']}, boot95={v['ci95_night_boot']})")
    for pd_row in point2_mle["per_plate_details"]:
        print(f"    {pd_row['reg']}: n_cen={pd_row['n_central']:3d} obs={pd_row['obs_dark']:5.1f} f_unif={pd_row['f_unif']:.3f} f_emp={pd_row['f_emp']:.3f} direct_rho={pd_row['plate_direct_odds_rho']}")

    print("\n=== POINT 7: Full ML Decile Profile (D0 -> D9) All-Sky vs RA [100,250], Dec > 3 ===")
    print(f"  D9 plate-permutation p (one-sided, 20k shuffles): {d9_perm_p_one_sided:.4f}")
    print(f"  D9 by plate_quality: {out['point7_ml_decile_audit']['d9_by_plate_quality']}")
    print(f"  D9 top-1 SHAP features: {out['point7_ml_decile_audit']['d9_top1_shap_features']}")
    print("  D9 on the 8 shadowed plates:")
    for sp in d9_shadow_plates:
        print(f"    {sp['reg']} ({sp['night']}, RA={sp['ra0']:5.1f}, Dec={sp['dec0']:+5.1f}, v25={sp['in_v25']}, qual={sp['plate_quality']:8s}): n_all={sp['n_all']:3d}, n_d9={sp['n_d9']:2d}, obs_dark_d9={sp['d9_obs_dark']:4.1f}, f_dark={sp['dark_ctrl_frac']:.3f}")
    for a, b in zip(decile_curve_all, decile_curve_v25):
        print(f"  {a['decile']}: All-Sky={a['ratio']} {a['ci95_night_boot']} (Fano={a['plate_fano']:5.1f}, MLE={a['within_mle']['rho_mle_unattenuated']}) | RA100-250={b['ratio']} {b['ci95_night_boot']}")

    print("\n=== POINT 6: Palomar Shadow Ratio by Relative FWHM (vs Plate Median Cand FWHM) ===")
    for s in palomar_fwhm_plate:
        a, b, m = s["all_sky"], s["v25_footprint"], s["within_mle"]
        print(f"  {s['bin']:24s}: All-Sky N={int(a['n_cand']):6d} ratio={a['ratio']} {a['ci95_night_boot']} MLE={m['rho_mle_unattenuated']} | RA100-250 N={int(b['n_cand']):5d} ratio={b['ratio']} {b['ci95_night_boot']}")

    print("\n=== POINT 6b: Palomar Shadow Ratio by Relative FWHM (vs Hill Gaia Stellar FWHM) ===")
    for s in palomar_fwhm_star:
        a, b, m = s["all_sky"], s["v25_footprint"], s["within_mle"]
        print(f"  {s['bin']:24s}: All-Sky N={int(a['n_cand']):6d} ratio={a['ratio']} {a['ci95_night_boot']} MLE={m['rho_mle_unattenuated']} | RA100-250 N={int(b['n_cand']):5d} ratio={b['ratio']} {b['ci95_night_boot']}")


if __name__ == "__main__":
    main()
