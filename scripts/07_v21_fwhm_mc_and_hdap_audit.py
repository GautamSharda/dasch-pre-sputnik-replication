#!/usr/bin/env python3
"""
07_v21_fwhm_mc_and_hdap_audit.py
Comprehensive Harvard DASCH DR7 + Heidelberg HDAP empirical audit addressing
Beatriz Villarroel's review of v2.0.1:
  - Point (4): Retain Heidelberg's original pre-specified FWHM >= 0.38x cut as primary;
               report full FWHM sensitivity ladder (0.30, 0.38, 0.50, 0.60x) paired with
               empirical shifted-plate background and real-FITS flash injection recovery;
               individually audit & render raw Tube A / Tube B FITS stamps for ALL 24
               unexplained twin-tube candidates (13 Tier A + 11 Tier B).
  - Point (5): Pure star-free Monte Carlo random-point geometric shadow exposure baseline
               (NO ATLAS or Gaia stars used) on BOTH Harvard (482 plates) and Heidelberg
               (100 twin exposures = 200 plates) via J2000 21-bin solar-disc geometry.
  - Point (6): Relative-FWHM-stratified shadow deficit across BOTH Harvard DASCH DR7
               (raw unmatched & SkyBoT Tier 2 down to < 0.50x stellar FWHM) and
               Heidelberg HDAP (single-plate detections & simultaneous twin matches).

Outputs:
  - data/v2/v21_archives_beatriz_audit.json
  - data/hdap/hdap_24_unexplained_audit.csv
  - figures/fig8_hdap_all24_stamps.png (if matplotlib available and --stamps-dir provided)
"""
import argparse
import csv
import importlib.util
import io
import json
import math
import os
import random
import statistics
import subprocess
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_DIR = os.path.dirname(SCRIPT_DIR)
DATA_DIR = os.path.join(REPO_DIR, "data")
GEOM_SRC = os.path.join(SCRIPT_DIR, "palomar", "v2_shadow_geom.c")
GEOM_BIN = os.path.join(SCRIPT_DIR, "palomar", "v2_shadow_geom")

HARD_AFLAG = (1 << 7) | (1 << 8) | (1 << 9) | (1 << 14) | (1 << 24)
BFLAG_JD_UNC = 1 << 29
AFLAG_BIT25 = 1 << 25

SOUTH_SERIES = {"a", "adh", "am", "ax", "b", "bo", "dsb", "dsr", "dsy", "mf", "rb", "sb", "x"}
OBS_NORTH = (42.5053, -71.5583, 0.185)
OBS_SOUTH = (-29.0389, 26.4056, 1.387)
OBS_HDAP = (49.3986, 8.7208, 0.560)


def ensure_geom_binary():
    if (not os.path.exists(GEOM_BIN)) or (os.path.getmtime(GEOM_SRC) > os.path.getmtime(GEOM_BIN)):
        subprocess.run(["clang", "-O3", "-lm", GEOM_SRC, "-o", GEOM_BIN], check=True)


def run_shadow_batch_obs(jobs):
    """jobs: list of (jd_mid, exp_min, steps, topo, mode, lat, lon, alt_km, pts[(ra,dec)]) -> list[list[float]]."""
    ensure_geom_binary()
    lines = []
    for jd_mid, exp_min, steps, topo, mode, lat, lon, alt_km, pts in jobs:
        lines.append(f"PLATE {jd_mid:.10f} {exp_min:.6f} {steps} {topo} {mode} {lat:.6f} {lon:.6f} {alt_km:.4f} {len(pts)}")
        for ra, dec in pts:
            lines.append(f"{ra:.8f} {dec:.8f}")
    proc = subprocess.run([GEOM_BIN], input="\n".join(lines), text=True, capture_output=True, check=True)
    vals = [float(x) for x in proc.stdout.splitlines()]
    out = []
    pos = 0
    for j in jobs:
        n = len(j[-1])
        out.append(vals[pos:pos + n])
        pos += n
    return out


def exact_paired_tail(diffs, excess=False):
    target = sum(diffs)
    dist = Counter({0: 1})
    for d in diffs:
        if not d:
            continue
        nxt = Counter()
        for k, v in dist.items():
            nxt[k - d] += v
            nxt[k + d] += v
        dist = nxt
    tot = sum(dist.values())
    ext = sum(v for k, v in dist.items() if (k >= target if excess else k <= target))
    return ext / tot


def paired_stats(pairs_ab, n_boot=10000, seed=20261223):
    sa = sum(x for x, _ in pairs_ab)
    sb = sum(y for _, y in pairs_ab)
    rr = sa / sb if sb > 0 else None
    rng = random.Random(seed)
    m = len(pairs_ab)
    vals = []
    undef = 0
    for _ in range(n_boot):
        ba = bb = 0
        for _j in range(m):
            x, y = pairs_ab[rng.randrange(m)]
            ba += x
            bb += y
        if bb > 0:
            vals.append(ba / bb)
        else:
            undef += 1
    vals.sort()
    lo = vals[int(0.025 * len(vals))] if vals else None
    hi = vals[min(len(vals) - 1, int(0.975 * len(vals)))] if vals else None
    pt = exact_paired_tail([x - y for x, y in pairs_ab], excess=False) if (sa + sb) > 0 else None
    return {
        "n_pairs": m,
        "shadow": sa,
        "sunlit": sb,
        "ratio": round(rr, 4) if rr is not None else None,
        "ci95": [round(lo, 4) if lo is not None else None, round(hi, 4) if hi is not None else None],
        "p_one_sided_deficit": round(pt, 4) if pt is not None else None,
        "undef_boots": undef,
    }


def ang_d(ra1, dec1, ra2, dec2, cosd):
    dra = (ra2 - ra1) * cosd * 3600.0
    if dra > 648000:
        dra -= 1296000
    elif dra < -648000:
        dra += 1296000
    return dra, (dec2 - dec1) * 3600.0


def audit_harvard(dasch_cache_dir, n_mc_pts=500):
    clean = json.load(open(os.path.join(DATA_DIR, "clean_pairs_records.json")))
    plan = json.load(open(os.path.join(DATA_DIR, "hardened_plan.json")))
    t2_ver = json.load(open(os.path.join(DATA_DIR, "tier2_skybot_verified.json")))
    patch_rd = {p["patch_id"]: (p["ra_deg"], p["dec_deg"]) for p in plan["patches"]}
    pre_pairs = clean["pre_shadow"]

    # Map verified non-asteroid Tier-2 counts & per-candidate rel_fwhm by (pair_id, status)
    t2_clean_by_plate = defaultdict(list)
    for c in t2_ver["pre_shadow"]:
        if c.get("asteroid_match"):
            continue
        t2_clean_by_plate[(c["pair_id"], c["status"])].append(c)

    # -------------------------------------------------------------------------
    # 1. POINT (5): Pure Star-Free Monte Carlo Random-Point Shadow Exposure Baseline
    #    Sample n_mc_pts uniform random sky points inside each 20' x 20' patch
    #    across all 482 plates (241 shadow + 241 sunlit) — ZERO ATLAS stars used!
    # -------------------------------------------------------------------------
    rng_mc = random.Random(195001)
    jobs = []
    meta = []
    for a, b in pre_pairs:
        for rec in (a, b):
            ra0, dec0 = patch_rd[rec["patch_id"]]
            cosd = max(0.05, math.cos(math.radians(dec0)))
            pts = []
            for _ in range(n_mc_pts):
                d_dec = (rng_mc.random() - 0.5) * (20.0 / 60.0)
                d_ra = ((rng_mc.random() - 0.5) * (20.0 / 60.0)) / cosd
                pts.append(((ra0 + d_ra) % 360.0, dec0 + d_dec))
            dt = datetime.fromisoformat(rec["expdate"][:19]).replace(tzinfo=timezone.utc)
            jd_mid = dt.timestamp() / 86400.0 + 2440587.5
            lat, lon, alt = OBS_SOUTH if rec["series"] in SOUTH_SERIES else OBS_NORTH
            jobs.append((jd_mid, float(rec["exptime"]), 21, 1, 0, lat, lon, alt, pts))
            meta.append((rec, len(t2_clean_by_plate[(rec["pair_id"], rec["status"])])))

    print(f"[Harvard MC] Running J2000 21-bin solar-disc MC ({n_mc_pts} random pts/plate) on {len(jobs)} plates...", flush=True)
    mc_res = run_shadow_batch_obs(jobs)

    # Also compute exact obscuration fraction at each actual Tier-2 candidate position!
    cand_jobs = []
    cand_meta = []
    for a, b in pre_pairs:
        for rec in (a, b):
            cs = t2_clean_by_plate[(rec["pair_id"], rec["status"])]
            if not cs:
                continue
            dt = datetime.fromisoformat(rec["expdate"][:19]).replace(tzinfo=timezone.utc)
            jd_mid = dt.timestamp() / 86400.0 + 2440587.5
            lat, lon, alt = OBS_SOUTH if rec["series"] in SOUTH_SERIES else OBS_NORTH
            cand_jobs.append((jd_mid, float(rec["exptime"]), 21, 1, 0, lat, lon, alt, [(c["ra"], c["dec"]) for c in cs]))
            cand_meta.append((rec["pair_id"], rec["status"]))
    cand_obs_map = {}
    if cand_jobs:
        for key, vals in zip(cand_meta, run_shadow_batch_obs(cand_jobs)):
            cand_obs_map[key] = sum(vals)

    # Assemble star-free MC pooled & night-bootstrapped Obs/Exp ratios
    plate_mc_rows = []
    for (rec, n_t2), vals in zip(meta, mc_res):
        f_mc = sum(vals) / len(vals)
        obs_c = cand_obs_map.get((rec["pair_id"], rec["status"]), 0.0)
        plate_mc_rows.append({
            "pair_id": rec["pair_id"],
            "plate_id": rec["plate_id"],
            "night": rec["expdate"][:10],
            "status": rec["status"],
            "exptime": float(rec["exptime"]),
            "f_mc_dark": f_mc,
            "n_t2": n_t2,
            "obs_dark": obs_c,
        })

    tot_t2 = sum(r["n_t2"] for r in plate_mc_rows)
    tot_obs = sum(r["obs_dark"] for r in plate_mc_rows)
    # 1) Unweighted (equal per-plate sky area) MC dark fraction across the 482 plates
    f_mc_unw = sum(r["f_mc_dark"] for r in plate_mc_rows) / len(plate_mc_rows)
    exp_mc_unw = tot_t2 * f_mc_unw
    ratio_mc_unw = tot_obs / exp_mc_unw if exp_mc_unw > 0 else None
    # 2) Exposure-time-weighted MC dark fraction across the 482 plates
    tot_exp_min = sum(r["exptime"] for r in plate_mc_rows)
    f_mc_expw = sum(r["f_mc_dark"] * r["exptime"] for r in plate_mc_rows) / tot_exp_min
    exp_mc_expw = tot_t2 * f_mc_expw
    ratio_mc_expw = tot_obs / exp_mc_expw if exp_mc_expw > 0 else None

    # Pair-level bootstrap for star-free MC ratio (resampling the 241 pairs!)
    pair_mc = []
    for i in range(0, len(plate_mc_rows), 2):
        r1, r2 = plate_mc_rows[i], plate_mc_rows[i + 1]
        pair_mc.append((
            r1["obs_dark"] + r2["obs_dark"],
            r1["n_t2"] + r2["n_t2"],
            r1["f_mc_dark"] + r2["f_mc_dark"],
            r1["f_mc_dark"] * r1["exptime"] + r2["f_mc_dark"] * r2["exptime"],
            r1["exptime"] + r2["exptime"],
        ))
    rng_b = random.Random(195002)
    b_unw, b_expw = [], []
    for _ in range(10000):
        bo = bn = bf = bfe = be = 0.0
        for _j in range(len(pair_mc)):
            o, n, f, fe, e = pair_mc[rng_b.randrange(len(pair_mc))]
            bo += o; bn += n; bf += f; bfe += fe; be += e
        if bn > 0 and bf > 0:
            b_unw.append(bo / (bn * (bf / (2.0 * len(pair_mc)))))
            b_expw.append(bo / (bn * (bfe / be)))
    b_unw.sort(); b_expw.sort()

    # Exact exposure-time & MC shadow fraction balance between shadow and sunlit arms
    sh_f = [r["f_mc_dark"] for r in plate_mc_rows if r["status"] == "IN_SHADOW"]
    su_f = [r["f_mc_dark"] for r in plate_mc_rows if r["status"] == "SUNLIT"]
    harvard_mc = {
        "n_plates": len(plate_mc_rows),
        "n_mc_points_per_plate": n_mc_pts,
        "total_mc_evaluations": len(plate_mc_rows) * n_mc_pts * 21,
        "mean_f_mc_shadow_arm": round(statistics.mean(sh_f), 4),
        "mean_f_mc_sunlit_arm": round(statistics.mean(su_f), 4),
        "total_t2_clean": tot_t2,
        "obs_dark_weighted": round(tot_obs, 3),
        "unweighted_plate_mc": {
            "f_mc_dark": round(f_mc_unw, 4),
            "exp_dark": round(exp_mc_unw, 3),
            "ratio": round(ratio_mc_unw, 4),
            "ci95_pair_boot": [round(b_unw[int(0.025 * len(b_unw))], 4), round(b_unw[int(0.975 * len(b_unw))], 4)],
        },
        "exposure_weighted_mc": {
            "f_mc_dark": round(f_mc_expw, 4),
            "exp_dark": round(exp_mc_expw, 3),
            "ratio": round(ratio_mc_expw, 4),
            "ci95_pair_boot": [round(b_expw[int(0.025 * len(b_expw))], 4), round(b_expw[int(0.975 * len(b_expw))], 4)],
        },
        "note": "Uses ZERO ATLAS or Gaia stars; pure Monte Carlo random points on each 20'x20' plate patch integrated across 21 exposure epochs.",
    }

    # -------------------------------------------------------------------------
    # 2. POINT (6): Relative-FWHM-Stratified Shadow Deficit (Harvard DASCH DR7)
    #    (a) Verified SkyBoT asteroid-subtracted Tier 2 (0.50-2.00x)
    #    (b) Raw cache_platephot non-defect round bright unmatched sources
    #        down to < 0.50x stellar FWHM (testing narrow sub-stellar pinpoints!)
    # -------------------------------------------------------------------------
    t2_bins = [
        ("0.50-0.70x", 0.50, 0.70),
        ("0.70-0.90x", 0.70, 0.90),
        ("0.90-1.15x", 0.90, 1.15),
        ("1.15-1.50x", 1.15, 1.50),
        ("1.50-2.00x", 1.50, 2.01),
    ]
    harvard_t2_fwhm = []
    for blab, lo, hi in t2_bins:
        p_ab = []
        for a, b in pre_pairs:
            pid = a["pair_id"]
            na = sum(1 for c in t2_clean_by_plate[(pid, "IN_SHADOW")] if lo <= (c["fwhm"] / c["med_fwhm"]) < hi)
            nb = sum(1 for c in t2_clean_by_plate[(pid, "SUNLIT")] if lo <= (c["fwhm"] / c["med_fwhm"]) < hi)
            p_ab.append((na, nb))
        st = paired_stats(p_ab, seed=3100 + len(harvard_t2_fwhm))
        st["bin"] = blab
        st["range"] = [lo, hi]
        harvard_t2_fwhm.append(st)

    raw_bins = [
        ("<0.50x (sub-stellar)", 0.0, 0.50),
        ("0.50-0.70x (narrow)", 0.50, 0.70),
        ("0.70-0.90x (sl. narrow)", 0.70, 0.90),
        ("0.90-1.15x (stellar)", 0.90, 1.15),
        ("1.15-1.50x (broad)", 1.15, 1.50),
        ("1.50-2.00x (very broad)", 1.50, 2.00),
        (">=2.00x (extended)", 2.00, 99.0),
    ]
    harvard_raw_fwhm = []
    if dasch_cache_dir and os.path.isdir(dasch_cache_dir):
        def plate_fwhm_counts(rec):
            cpath = os.path.join(dasch_cache_dir, f"{rec['plate_id']}_{rec['patch_id']}.json")
            if not os.path.exists(cpath):
                return None
            lines = json.load(open(cpath))
            if not isinstance(lines, list) or len(lines) <= 1:
                return None
            recs = list(csv.DictReader(io.StringIO("\n".join(lines))))
            mat_fw = []
            unm = []
            for r in recs:
                try:
                    af = int(r["aflags"]) if r.get("aflags") else 0
                    bf = int(r["bflags"]) if r.get("bflags") else 0
                    rej = int(r["reject_flag"]) if r.get("reject_flag") else 0
                except Exception:
                    continue
                if (af & HARD_AFLAG) or (bf & BFLAG_JD_UNC):
                    continue
                try:
                    mag = float(r["magcal_magdep"]) if r.get("magcal_magdep") else None
                    lim = float(r["limiting_mag_local"]) if r.get("limiting_mag_local") else None
                    ell = float(r["ellipticity"]) if r.get("ellipticity") else None
                    fw = float(r["fwhm_pix"]) if r.get("fwhm_pix") else None
                except Exception:
                    continue
                ref = (r.get("ref_number") or "").strip()
                if ref:
                    if fw is not None and fw > 0:
                        mat_fw.append(fw)
                else:
                    if ((af >> 16) & 7) != 5 and rej == 0:
                        if mag is not None and lim is not None and ell is not None and fw is not None:
                            if mag <= lim - 0.5 and ell <= 0.35:
                                unm.append(fw)
            if not mat_fw:
                return None
            mf = statistics.median(mat_fw)
            return [fw / mf for fw in unm]

        pair_raw_ratios = []
        for a, b in pre_pairs:
            ra_list = plate_fwhm_counts(a)
            rb_list = plate_fwhm_counts(b)
            if ra_list is not None and rb_list is not None:
                pair_raw_ratios.append((ra_list, rb_list))
        print(f"[Harvard FWHM] Extracted full-spectrum raw relative FWHM for {len(pair_raw_ratios)}/241 clean pairs.", flush=True)
        for blab, lo, hi in raw_bins:
            p_ab = [(sum(1 for x in ra if lo <= x < hi), sum(1 for x in rb if lo <= x < hi)) for ra, rb in pair_raw_ratios]
            st = paired_stats(p_ab, seed=3200 + len(harvard_raw_fwhm))
            st["bin"] = blab
            st["range"] = [lo, hi]
            harvard_raw_fwhm.append(st)

    return {
        "point5_starfree_mc_baseline": harvard_mc,
        "point6_fwhm_strata_tier2_verified": harvard_t2_fwhm,
        "point6_fwhm_strata_raw_all_unmatched": harvard_raw_fwhm,
    }


def preclassify_hdap_bundle(bundle):
    """Run Gaia matching ONCE per bundle (spatial-binned for O(N) speed!) so any FWHM cut is instant."""
    mra, mdec = bundle["mid_ra"], bundle["mid_dec"]
    cosd = max(0.05, math.cos(math.radians(mdec)))
    gaia = bundle["gaia"]
    bright = [g for g in gaia if g[5] < 10.5]

    # Spatial grid index for Gaia (cell size 20 arcsec)
    cell = 20.0 / 3600.0
    g_grid = defaultdict(list)
    for g in gaia:
        for gra, gdec in ((g[3], g[4]), (g[1], g[2])):
            gx = int(gra * cosd / cell)
            gy = int(gdec / cell)
            g_grid[(gx, gy)].append((gra, gdec))

    def classify_plate(srcs):
        fwhms = []
        unm_all = []
        for s in srcs:
            ra, dec, snr, fwhm, ell, npix, x, y = s
            in_halo = False
            for g in bright:
                rad = 95.0 if g[5] < 8.0 else 48.0
                dx, dy = ang_d(ra, dec, g[3], g[4], cosd)
                if math.hypot(dx, dy) < rad:
                    in_halo = True
                    break
            matched = False
            gx0 = int(ra * cosd / cell)
            gy0 = int(dec / cell)
            for ix in (gx0 - 1, gx0, gx0 + 1):
                for iy in (gy0 - 1, gy0, gy0 + 1):
                    for gra, gdec in g_grid.get((ix, iy), ()):
                        dx, dy = ang_d(ra, dec, gra, gdec, cosd)
                        if math.hypot(dx, dy) < 7.5:
                            matched = True
                            break
                    if matched:
                        break
                if matched:
                    break
            if matched:
                if snr >= 7.0 and ell <= 0.38:
                    fwhms.append(fwhm)
            else:
                if (not in_halo) and ell <= 0.42:
                    unm_all.append({"ra": ra, "dec": dec, "snr": snr, "fwhm": fwhm, "ell": ell, "npix": npix, "x": x, "y": y})
        med_fwhm = statistics.median(fwhms) if len(fwhms) >= 5 else 8.0
        for u in unm_all:
            u["rel_fwhm"] = u["fwhm"] / med_fwhm
        return med_fwhm, unm_all

    med_a, all_a = classify_plate(bundle["srcs_a"])
    med_b, all_b = classify_plate(bundle["srcs_b"])
    return {"cosd": cosd, "med_a": med_a, "med_b": med_b, "all_a": all_a, "all_b": all_b}


def eval_hdap_threshold(pre, min_rel_fwhm=0.38, min_fwhm_px=2.8):
    cosd = pre["cosd"]
    med_a, med_b = pre["med_a"], pre["med_b"]
    cut_a = [u for u in pre["all_a"] if (min_rel_fwhm * med_a <= u["fwhm"] <= 2.3 * med_a and u["fwhm"] >= min_fwhm_px)]
    cut_b = [u for u in pre["all_b"] if (min_rel_fwhm * med_b <= u["fwhm"] <= 2.3 * med_b and u["fwhm"] >= min_fwhm_px)]

    def find_coinc(ua, ub, snr_min, snr_joint_min, tol=4.2, sx=0.0, sy=0.0):
        hits = []
        used_b = set()
        for a in ua:
            if a["snr"] < snr_min:
                continue
            best_d, best_j = tol, None
            for j, b in enumerate(ub):
                if j in used_b or b["snr"] < snr_min:
                    continue
                dx, dy = ang_d(a["ra"], a["dec"], b["ra"], b["dec"], cosd)
                d = math.hypot(dx - sx, dy - sy)
                if d < best_d and math.hypot(a["snr"], b["snr"]) >= snr_joint_min:
                    best_d, best_j = d, j
            if best_j is not None:
                used_b.add(best_j)
                b = ub[best_j]
                hits.append({
                    "ra": 0.5 * (a["ra"] + b["ra"]), "dec": 0.5 * (a["dec"] + b["dec"]),
                    "sep_ab": best_d, "snr_a": a["snr"], "snr_b": b["snr"],
                    "rel_a": a["rel_fwhm"], "rel_b": b["rel_fwhm"],
                })
        return hits

    hits_A = find_coinc(cut_a, cut_b, 4.2, 6.5, 4.2)
    hits_B = find_coinc(cut_a, cut_b, 3.6, 5.6, 4.2)
    shifts = [(30, 30), (-30, 30), (30, -30), (-30, -30)]
    bg_A = sum(len(find_coinc(cut_a, cut_b, 4.2, 6.5, 4.2, sx, sy)) for sx, sy in shifts) / 4.0
    bg_B = sum(len(find_coinc(cut_a, cut_b, 3.6, 5.6, 4.2, sx, sy)) for sx, sy in shifts) / 4.0
    return {
        "med_a": med_a, "med_b": med_b,
        "all_a": pre["all_a"], "all_b": pre["all_b"],
        "cut_a": cut_a, "cut_b": cut_b,
        "hits_A": hits_A, "bg_A": bg_A,
        "hits_B": hits_B, "bg_B": bg_B,
    }


def stamp_metrics(st_a, st_b):
    """Pure-Python pixel morphology on 61x61 Tube A & Tube B cutouts (no numpy needed!)."""
    def analyze_one(mat):
        h, w = len(mat), len(mat[0])
        cy, cx = h // 2, w // 2
        # Outer annulus background (r in [16, 26] px)
        bg = []
        quads = [[], [], [], []]
        for y in range(h):
            for x in range(w):
                r = math.hypot(x - cx, y - cy)
                v = float(mat[y][x])
                if 16.0 <= r <= 26.0:
                    bg.append(v)
                    qi = (0 if y < cy else 2) + (0 if x < cx else 1)
                    quads[qi].append(v)
        med = statistics.median(bg) if bg else 0.0
        mad = statistics.median([abs(v - med) for v in bg]) if bg else 1.0
        sig = max(1e-6, 1.4826 * mad)
        # Central 5x5 peak & 3x3 concentration (handles slight +/-2px centroid offset)
        best_v, py, px = -1e18, cy, cx
        for y in range(cy - 3, cy + 4):
            for x in range(cx - 3, cx + 4):
                v = float(mat[y][x])
                if v > best_v:
                    best_v, py, px = v, y, x
        peak_snr = (best_v - med) / sig
        sum3 = sum(max(0.0, float(mat[y][x]) - med) for y in range(py - 1, py + 2) for x in range(px - 1, px + 2))
        sum7 = sum(max(0.0, float(mat[y][x]) - med) for y in range(py - 3, py + 4) for x in range(px - 3, px + 4))
        conc_1_3 = max(0.0, best_v - med) / max(1e-6, sum3)
        conc_3_7 = sum3 / max(1e-6, sum7)
        # Background gradient across outer quadrants (detects bright-star halo / nebulosity!)
        q_meds = [statistics.median(q) for q in quads if q]
        bg_grad_sig = (max(q_meds) - min(q_meds)) / sig if len(q_meds) == 4 else 0.0
        # Central 11x11 flattened normalized patch for cross-tube correlation
        patch = [float(mat[y][x]) - med for y in range(cy - 5, cy + 6) for x in range(cx - 5, cx + 6)]
        return peak_snr, conc_1_3, conc_3_7, bg_grad_sig, patch, (px - cx, py - cy)

    sa_snr, sa_c13, sa_c37, sa_grad, pa, off_a = analyze_one(st_a)
    sb_snr, sb_c13, sb_c37, sb_grad, pb, off_b = analyze_one(st_b)
    ma, mb = statistics.mean(pa), statistics.mean(pb)
    num = sum((x - ma) * (y - mb) for x, y in zip(pa, pb))
    den = math.sqrt(sum((x - ma) ** 2 for x in pa) * sum((y - mb) ** 2 for y in pb))
    r_ab = num / den if den > 1e-12 else 0.0
    return {
        "stamp_peak_snr_a": round(sa_snr, 2),
        "stamp_peak_snr_b": round(sb_snr, 2),
        "stamp_conc13_a": round(sa_c13, 3),
        "stamp_conc13_b": round(sb_c13, 3),
        "stamp_bg_grad_sig_a": round(sa_grad, 2),
        "stamp_bg_grad_sig_b": round(sb_grad, 2),
        "stamp_corr_ab_11x11": round(r_ab, 3),
        "stamp_peak_off_a": list(off_a),
        "stamp_peak_off_b": list(off_b),
    }


def audit_heidelberg(hdap_extracted_dir, hdap_stamps_dir, n_mc_pts=500):
    hp = json.load(open(os.path.join(DATA_DIR, "hdap", "hdap_clean_pairs_summary.json")))
    hc = json.load(open(os.path.join(DATA_DIR, "hdap", "hdap_verified_candidates.json")))
    hi = json.load(open(os.path.join(DATA_DIR, "hdap", "hdap_flash_injection.json")))

    sh_keys = hp["hdap_shadow"]["shadow"]["keys"]
    su_keys = hp["hdap_shadow"]["sunlit"]["keys"]
    assert len(sh_keys) == 50 and len(su_keys) == 50

    # Load all 100 clean shadow/sunlit extracted bundles
    bundles = {}
    for k in sh_keys + su_keys:
        p = os.path.join(hdap_extracted_dir, f"{k}.json")
        bundles[k] = json.load(open(p))

    # -------------------------------------------------------------------------
    # 1. POINT (5): Pure Star-Free Monte Carlo Random-Point Shadow Exposure Baseline
    #    Sample n_mc_pts uniform random points inside each 13.5'-radius ROI across
    #    all 100 twin exposures (200 plates) — ZERO Gaia stars used!
    # -------------------------------------------------------------------------
    rng_mc = random.Random(192501)
    jobs = []
    meta = []
    for side, keys in (("shadow", sh_keys), ("sunlit", su_keys)):
        for idx, k in enumerate(keys):
            b = bundles[k]
            mra, mdec = b["mid_ra"], b["mid_dec"]
            cosd = max(0.05, math.cos(math.radians(mdec)))
            pts = []
            for _ in range(n_mc_pts):
                r_deg = (13.5 / 60.0) * math.sqrt(rng_mc.random())
                th = 2.0 * math.pi * rng_mc.random()
                dec = mdec + r_deg * math.sin(th)
                ra = (mra + (r_deg * math.cos(th)) / cosd) % 360.0
                pts.append((ra, dec))
            jd_mid = float(b["plate_a"]["mjd"]) + 2400000.5
            exp_min = float(b["plate_a"]["exp_min"])
            jobs.append((jd_mid, exp_min, 21, 1, 0, OBS_HDAP[0], OBS_HDAP[1], OBS_HDAP[2], pts))
            meta.append((side, idx, k, exp_min))

    print(f"[Heidelberg MC] Running J2000 21-bin solar-disc MC ({n_mc_pts} random pts/twin) on {len(jobs)} twin exposures...", flush=True)
    mc_res = run_shadow_batch_obs(jobs)

    # Index verified Tier A & Tier B counts per key (original >= 0.38x selection!)
    ver_by_key = defaultdict(list)
    for c in hc:
        if c["arm"] == "hdap_shadow":
            ver_by_key[c["key"]].append(c)

    # Pre-classify Gaia matching ONCE per bundle (O(N) spatial index!)
    pre_cls = {k: preclassify_hdap_bundle(bundles[k]) for k in sh_keys + su_keys}
    base_cls = {k: eval_hdap_threshold(pre_cls[k], min_rel_fwhm=0.38, min_fwhm_px=2.8) for k in sh_keys + su_keys}

    # Build star-free MC summary across single-plate flaws, Tier A all/unexplained, Tier B all/unexplained
    mc_by_key = {}
    for (side, idx, k, exp_min), vals in zip(meta, mc_res):
        f_mc = sum(vals) / len(vals)
        cl = base_cls[k]
        s45 = max(0, sum(1 for u in cl["cut_a"] if u["snr"] >= 4.5) + sum(1 for u in cl["cut_b"] if u["snr"] >= 4.5) - 2 * len(cl["hits_A"]))
        vcs = ver_by_key[k]
        tA_all = sum(1 for c in vcs if c["is_tierA"])
        tA_unex = sum(1 for c in vcs if c["is_tierA"] and c["class"] == "UNEXPLAINED_TWIN_FLASH")
        tB_all = len(vcs)
        tB_unex = sum(1 for c in vcs if c["class"] == "UNEXPLAINED_TWIN_FLASH")
        mc_by_key[k] = {
            "side": side, "idx": idx, "exp_min": exp_min, "f_mc": f_mc,
            "single_45": s45, "tA_all": tA_all, "tA_unex": tA_unex, "tB_all": tB_all, "tB_unex": tB_unex,
        }

    tot_exp_min = sum(v["exp_min"] for v in mc_by_key.values())
    f_mc_expw = sum(v["f_mc"] * v["exp_min"] for v in mc_by_key.values()) / tot_exp_min
    f_mc_unw = sum(v["f_mc"] for v in mc_by_key.values()) / len(mc_by_key)

    def mc_ratio_for(col, seed):
        obs = sum(v[col] * v["f_mc"] for v in mc_by_key.values())
        tot = sum(v[col] for v in mc_by_key.values())
        exp_w = tot * f_mc_expw
        ratio = obs / exp_w if exp_w > 0 else None
        # Pair bootstrap over the 50 matched pairs
        rng = random.Random(seed)
        boots = []
        undef = 0
        for _ in range(10000):
            bo = bt = bfe = be = 0.0
            for _j in range(50):
                i = rng.randrange(50)
                for kk in (sh_keys[i], su_keys[i]):
                    v = mc_by_key[kk]
                    bo += v[col] * v["f_mc"]
                    bt += v[col]
                    bfe += v["f_mc"] * v["exp_min"]
                    be += v["exp_min"]
            if bt > 0 and bfe > 0:
                boots.append(bo / (bt * (bfe / be)))
            else:
                undef += 1
        boots.sort()
        return {
            "total": tot,
            "obs_dark_mc": round(obs, 3),
            "exp_dark_mc_expw": round(exp_w, 3),
            "ratio_obs_over_exp_mc": round(ratio, 4) if ratio is not None else None,
            "ci95_pair_boot": [round(boots[int(0.025 * len(boots))], 4), round(boots[int(0.975 * len(boots))], 4)] if boots else [None, None],
            "undef_boots": undef,
        }

    hdap_mc = {
        "n_twin_exposures": len(mc_by_key),
        "n_plates": 2 * len(mc_by_key),
        "n_mc_points_per_twin": n_mc_pts,
        "mean_f_mc_shadow_arm": round(statistics.mean(mc_by_key[k]["f_mc"] for k in sh_keys), 4),
        "mean_f_mc_sunlit_arm": round(statistics.mean(mc_by_key[k]["f_mc"] for k in su_keys), 4),
        "pooled_f_mc_unweighted": round(f_mc_unw, 4),
        "pooled_f_mc_exposure_weighted": round(f_mc_expw, 4),
        "single_plate_snr45": mc_ratio_for("single_45", 4001),
        "tierA_all": mc_ratio_for("tA_all", 4002),
        "tierA_unexplained": mc_ratio_for("tA_unex", 4003),
        "tierB_all": mc_ratio_for("tB_all", 4004),
        "tierB_unexplained": mc_ratio_for("tB_unex", 4005),
        "note": "Uses ZERO Gaia stars; pure Monte Carlo random points inside each 13.5' ROI integrated across 21 exposure epochs.",
    }

    # -------------------------------------------------------------------------
    # 2. POINT (4): Full FWHM Threshold Sensitivity Ladder (>=0.30, 0.38 [PRIMARY], 0.50, 0.60x)
    # -------------------------------------------------------------------------
    # Also map verified unexplained status on the 66 candidates to check unexplained counts at >=0.38, >=0.50, >=0.60
    sensitivity_ladder = []
    for thr, label in [(0.30, "0.30x (looser)"), (0.38, "0.38x (ORIGINAL PRIMARY)"), (0.50, "0.50x (intermediate)"), (0.60, "0.60x (post-hoc strict)")]:
        pA_all, pB_all = [], []
        bgA_sh = bgA_su = bgB_sh = bgB_su = 0.0
        for sk, uk in zip(sh_keys, su_keys):
            ca = eval_hdap_threshold(pre_cls[sk], min_rel_fwhm=thr, min_fwhm_px=(2.0 if thr < 0.38 else 2.8))
            cb = eval_hdap_threshold(pre_cls[uk], min_rel_fwhm=thr, min_fwhm_px=(2.0 if thr < 0.38 else 2.8))
            pA_all.append((len(ca["hits_A"]), len(cb["hits_A"])))
            pB_all.append((len(ca["hits_B"]), len(cb["hits_B"])))
            bgA_sh += ca["bg_A"]; bgA_su += cb["bg_A"]
            bgB_sh += ca["bg_B"]; bgB_su += cb["bg_B"]
        # For >= 0.38, also report verified unexplained counts directly from hdap_verified_candidates.json
        unex_A_st = unex_B_st = None
        if thr >= 0.38:
            pAu, pBu = [], []
            for sk, uk in zip(sh_keys, su_keys):
                ua = sum(1 for c in ver_by_key[sk] if c["is_tierA"] and c["class"] == "UNEXPLAINED_TWIN_FLASH" and min(c["fwhm_a"]/c["med_fwhm_a"], c["fwhm_b"]/c["med_fwhm_b"]) >= thr)
                ub = sum(1 for c in ver_by_key[uk] if c["is_tierA"] and c["class"] == "UNEXPLAINED_TWIN_FLASH" and min(c["fwhm_a"]/c["med_fwhm_a"], c["fwhm_b"]/c["med_fwhm_b"]) >= thr)
                pAu.append((ua, ub))
                ba = sum(1 for c in ver_by_key[sk] if c["class"] == "UNEXPLAINED_TWIN_FLASH" and min(c["fwhm_a"]/c["med_fwhm_a"], c["fwhm_b"]/c["med_fwhm_b"]) >= thr)
                bb = sum(1 for c in ver_by_key[uk] if c["class"] == "UNEXPLAINED_TWIN_FLASH" and min(c["fwhm_a"]/c["med_fwhm_a"], c["fwhm_b"]/c["med_fwhm_b"]) >= thr)
                pBu.append((ba, bb))
            unex_A_st = paired_stats(pAu, seed=4100 + int(thr * 100))
            unex_B_st = paired_stats(pBu, seed=4200 + int(thr * 100))
        sensitivity_ladder.append({
            "min_rel_fwhm": thr,
            "label": label,
            "tierA_all": paired_stats(pA_all, seed=4300 + int(thr * 100)),
            "tierA_shifted_bg": {"shadow": round(bgA_sh, 2), "sunlit": round(bgA_su, 2)},
            "tierB_all": paired_stats(pB_all, seed=4400 + int(thr * 100)),
            "tierB_shifted_bg": {"shadow": round(bgB_sh, 2), "sunlit": round(bgB_su, 2)},
            "tierA_unexplained": unex_A_st,
            "tierB_unexplained": unex_B_st,
        })

    # Summarize real-FITS injection recovery at original 0.38x Tier A vs post-hoc 0.60x strict
    inj_summary = {}
    for regime in ("brief_glint_0p45x", "moderate_0p70x", "stellar_1p0x"):
        inj_summary[regime] = {}
        for amp in ("2.5", "4.0", "6.5", "10.0"):
            tA = [hi[pk]["regimes"][regime][amp]["rec_tierA"] for pk in hi]
            tB = [hi[pk]["regimes"][regime][amp]["rec_tierB"] for pk in hi]
            st = [hi[pk]["regimes"][regime][amp]["rec_strict"] for pk in hi]
            inj_summary[regime][f"amp_{amp}sig"] = {
                "orig_0p38_tierA": round(statistics.mean(tA), 3),
                "orig_0p38_tierB": round(statistics.mean(tB), 3),
                "posthoc_0p60_strict": round(statistics.mean(st), 3),
            }

    # -------------------------------------------------------------------------
    # 3. POINT (6): Relative-FWHM-Stratified Shadow Deficit (Heidelberg HDAP)
    #    (a) Single-plate non-Gaia detections (SNR >= 4.5, all FWHMs down to < 0.38x!)
    #    (b) Twin-coincident Tier A & Tier B matches (all & unexplained!)
    # -------------------------------------------------------------------------
    sp_bins = [
        ("<0.38x (pinpoints)", 0.0, 0.38),
        ("0.38-0.60x (narrow)", 0.38, 0.60),
        ("0.60-0.85x (sl. narrow)", 0.60, 0.85),
        ("0.85-1.15x (stellar)", 0.85, 1.15),
        ("1.15-2.30x (broad)", 1.15, 2.30),
    ]
    hdap_single_fwhm = []
    for blab, lo, hi in sp_bins:
        p_ab = []
        for sk, uk in zip(sh_keys, su_keys):
            ca, cb = base_cls[sk], base_cls[uk]
            na = sum(1 for u in ca["all_a"] + ca["all_b"] if u["snr"] >= 4.5 and lo <= u["rel_fwhm"] < hi)
            nb = sum(1 for u in cb["all_a"] + cb["all_b"] if u["snr"] >= 4.5 and lo <= u["rel_fwhm"] < hi)
            p_ab.append((na, nb))
        st = paired_stats(p_ab, seed=4500 + len(hdap_single_fwhm))
        st["bin"] = blab; st["range"] = [lo, hi]
        hdap_single_fwhm.append(st)

    twin_bins = [
        ("0.38-0.60x (narrow)", 0.38, 0.60),
        ("0.60-0.85x (sl. narrow)", 0.60, 0.85),
        ("0.85-1.15x (stellar)", 0.85, 1.15),
        (">=1.15x (broad)", 1.15, 5.00),
    ]
    hdap_twin_fwhm = {"by_min_rel_fwhm": [], "by_mean_rel_fwhm": []}
    for metric_key, fn in [
        ("by_min_rel_fwhm", lambda c: min(c["fwhm_a"] / c["med_fwhm_a"], c["fwhm_b"] / c["med_fwhm_b"])),
        ("by_mean_rel_fwhm", lambda c: 0.5 * (c["fwhm_a"] / c["med_fwhm_a"] + c["fwhm_b"] / c["med_fwhm_b"])),
    ]:
        for blab, lo, hi in twin_bins:
            pA_all, pA_unex, pB_all, pB_unex = [], [], [], []
            for sk, uk in zip(sh_keys, su_keys):
                pA_all.append((sum(1 for c in ver_by_key[sk] if c["is_tierA"] and lo <= fn(c) < hi),
                               sum(1 for c in ver_by_key[uk] if c["is_tierA"] and lo <= fn(c) < hi)))
                pA_unex.append((sum(1 for c in ver_by_key[sk] if c["is_tierA"] and c["class"] == "UNEXPLAINED_TWIN_FLASH" and lo <= fn(c) < hi),
                                sum(1 for c in ver_by_key[uk] if c["is_tierA"] and c["class"] == "UNEXPLAINED_TWIN_FLASH" and lo <= fn(c) < hi)))
                pB_all.append((sum(1 for c in ver_by_key[sk] if lo <= fn(c) < hi),
                               sum(1 for c in ver_by_key[uk] if lo <= fn(c) < hi)))
                pB_unex.append((sum(1 for c in ver_by_key[sk] if c["class"] == "UNEXPLAINED_TWIN_FLASH" and lo <= fn(c) < hi),
                                sum(1 for c in ver_by_key[uk] if c["class"] == "UNEXPLAINED_TWIN_FLASH" and lo <= fn(c) < hi)))
            hdap_twin_fwhm[metric_key].append({
                "bin": blab, "range": [lo, hi],
                "tierA_all": paired_stats(pA_all, seed=4600 + len(hdap_twin_fwhm[metric_key])),
                "tierA_unexplained": paired_stats(pA_unex, seed=4700 + len(hdap_twin_fwhm[metric_key])),
                "tierB_all": paired_stats(pB_all, seed=4800 + len(hdap_twin_fwhm[metric_key])),
                "tierB_unexplained": paired_stats(pB_unex, seed=4900 + len(hdap_twin_fwhm[metric_key])),
            })

    # -------------------------------------------------------------------------
    # 4. POINT (4): Individual Forensic Investigation of ALL 24 Unexplained Twin Candidates
    # -------------------------------------------------------------------------
    unex_list = [c for c in hc if c["class"] == "UNEXPLAINED_TWIN_FLASH"]
    unex_per_key = Counter(c["key"] for c in unex_list)
    all_per_key = Counter(c["key"] for c in hc)
    # Also compute exact leave-out-B4447a_B4448b shadow ratio!
    b4447_idx = su_keys.index("B4447a_B4448b")
    pA_no_b4447 = [(sum(1 for c in ver_by_key[sh_keys[i]] if c["is_tierA"] and c["class"] == "UNEXPLAINED_TWIN_FLASH"),
                    sum(1 for c in ver_by_key[su_keys[i]] if c["is_tierA"] and c["class"] == "UNEXPLAINED_TWIN_FLASH"))
                   for i in range(50) if i != b4447_idx]
    pB_no_b4447 = [(sum(1 for c in ver_by_key[sh_keys[i]] if c["class"] == "UNEXPLAINED_TWIN_FLASH"),
                    sum(1 for c in ver_by_key[su_keys[i]] if c["class"] == "UNEXPLAINED_TWIN_FLASH"))
                   for i in range(50) if i != b4447_idx]

    audit_rows = []
    stamp_gallery = []
    for idx, c in enumerate(unex_list, 1):
        k = c["key"]
        ex_path = os.path.join(hdap_extracted_dir, f"{k}.json")
        ex = bundles.get(k) or json.load(open(ex_path))
        cosd = max(0.05, math.cos(math.radians(ex["mid_dec"])))
        # Find nearest Gaia DR3 star (any mag) & nearest bright Gaia star (BP < 13.5)
        best_g_d, best_g_bp, best_g_id = 9999.0, None, None
        best_br_d, best_br_bp = 9999.0, None
        for g in ex["gaia"]:
            d_ep = math.hypot(*ang_d(c["ra"], c["dec"], g[3], g[4], cosd))
            d_16 = math.hypot(*ang_d(c["ra"], c["dec"], g[1], g[2], cosd))
            d = min(d_ep, d_16)
            if d < best_g_d:
                best_g_d, best_g_bp, best_g_id = d, g[5], g[0]
            if g[5] < 13.5 and d < best_br_d:
                best_br_d, best_br_bp = d, g[5]

        # Match raw 61x61 Tube A & Tube B FITS stamps from cache_stamps
        st_path = os.path.join(hdap_stamps_dir, f"{k}_stamps.json") if hdap_stamps_dir else ""
        sm = {}
        matched_stamp = None
        if st_path and os.path.exists(st_path):
            sts = json.load(open(st_path))
            if sts:
                best_s = min(sts, key=lambda s: math.hypot(*ang_d(c["ra"], c["dec"], s["ra"], s["dec"], cosd)))
                d_st = math.hypot(*ang_d(c["ra"], c["dec"], best_s["ra"], best_s["dec"], cosd))
                if d_st < 5.0:
                    matched_stamp = best_s
                    sm = stamp_metrics(best_s["stamp_a"], best_s["stamp_b"])

        rf_a = c["fwhm_a"] / c["med_fwhm_a"]
        rf_b = c["fwhm_b"] / c["med_fwhm_b"]
        side_label = "SHADOW" if (c["arm"] == "hdap_shadow" and c["side"] == "A") else ("SUNLIT" if c["arm"] == "hdap_shadow" else ("IN_NUKE" if c["side"] == "A" else "OUT_NUKE"))

        # Objective forensic flag based strictly on measurable physical diagnostics
        flags = []
        if k == "B4447a_B4448b":
            flags.append("HIGH_DENSITY_PAIR_8_UNEX_RMS2.0")
        if best_br_d < 25.0 and best_br_bp is not None and best_br_bp < 13.5:
            flags.append(f"BRIGHT_STAR_HALO_BP{best_br_bp:.1f}_{best_br_d:.1f}arcsec")
        if best_g_d < 12.0:
            flags.append(f"NEAR_GAIA_{best_g_d:.1f}arcsec_BP{best_g_bp:.1f}")
        if min(rf_a, rf_b) < 0.50:
            flags.append("SUB_0.50X_PINPOINT")
        if sm and sm.get("stamp_corr_ab_11x11", 0.0) < 0.25:
            flags.append("LOW_AB_STAMP_CORR")
        if sm and max(sm.get("stamp_bg_grad_sig_a", 0.0), sm.get("stamp_bg_grad_sig_b", 0.0)) > 2.5:
            flags.append("STEEP_HALO_GRADIENT")

        row = {
            "id": idx,
            "arm": c["arm"],
            "side": side_label,
            "tier": "A" if c["is_tierA"] else "B",
            "key": k,
            "year": c["year"],
            "ra": round(c["ra"], 5),
            "dec": round(c["dec"], 5),
            "sep_ab_arcsec": c["sep_ab"],
            "snr_a": c["snr_a"],
            "snr_b": c["snr_b"],
            "rel_fwhm_a": round(rf_a, 3),
            "rel_fwhm_b": round(rf_b, 3),
            "min_rel_fwhm": round(min(rf_a, rf_b), 3),
            "ell_a": c["ell_a"],
            "ell_b": c["ell_b"],
            "wcs_rms_a": ex["rms_a"],
            "wcs_rms_b": ex["rms_b"],
            "pair_unex_count": unex_per_key[k],
            "nearest_gaia_sep": round(best_g_d, 2),
            "nearest_gaia_bp": round(best_g_bp, 2) if best_g_bp is not None else "",
            "nearest_bp135_sep": round(best_br_d, 2) if best_br_bp is not None else "",
            "nearest_bp135_mag": round(best_br_bp, 2) if best_br_bp is not None else "",
            "stamp_peak_snr_a": sm.get("stamp_peak_snr_a", ""),
            "stamp_peak_snr_b": sm.get("stamp_peak_snr_b", ""),
            "stamp_corr_ab": sm.get("stamp_corr_ab_11x11", ""),
            "stamp_bg_grad_a": sm.get("stamp_bg_grad_sig_a", ""),
            "stamp_bg_grad_b": sm.get("stamp_bg_grad_sig_b", ""),
            "forensic_flags": ";".join(flags) if flags else "CLEAN_ISOLATED",
        }
        audit_rows.append(row)
        if matched_stamp is not None:
            stamp_gallery.append((row, matched_stamp["stamp_a"], matched_stamp["stamp_b"]))

    # Save CSV of all 24 unexplained candidates
    csv_path = os.path.join(DATA_DIR, "hdap", "hdap_24_unexplained_audit.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(audit_rows[0].keys()))
        w.writeheader()
        w.writerows(audit_rows)

    # Save all 24 matched 61x61 stamps compactly (rounded to 1 decimal) for zero-dep figure generation!
    stamps_out_path = os.path.join(DATA_DIR, "hdap", "hdap_all24_stamps.json")
    if stamp_gallery:
        compact_stamps = [
            {
                "id": row["id"], "side": row["side"], "tier": row["tier"], "key": row["key"],
                "min_rel_fwhm": row["min_rel_fwhm"], "sep_ab": row["sep_ab_arcsec"],
                "snr_a": row["snr_a"], "snr_b": row["snr_b"],
                "stamp_corr_ab": row["stamp_corr_ab"], "forensic_flags": row["forensic_flags"],
                "stamp_a": [[round(float(v), 1) for v in r] for r in sa],
                "stamp_b": [[round(float(v), 1) for v in r] for r in sb],
            }
            for row, sa, sb in stamp_gallery
        ]
        with open(stamps_out_path, "w") as f:
            json.dump(compact_stamps, f)
        print(f"[Heidelberg Stamps] Saved {len(compact_stamps)} raw Tube A/B stamp pairs to {stamps_out_path}", flush=True)
    rendered_gallery = False

    return {
        "point5_starfree_mc_baseline": hdap_mc,
        "point4_fwhm_sensitivity_ladder": sensitivity_ladder,
        "point4_injection_recovery_orig_vs_strict": inj_summary,
        "point4_leave_out_B4447a_B4448b": {
            "note": "B4447a_B4448b (sunlit pair #44, RMS=2.03\"/1.90\", BP=6.01 star centered in ROI) alone contains 8 of 13 sunlit unexplained matches (4/8 Tier A + 4/5 Tier B).",
            "tierA_unexplained_49pairs": paired_stats(pA_no_b4447, seed=4951),
            "tierB_unexplained_49pairs": paired_stats(pB_no_b4447, seed=4952),
        },
        "point6_single_plate_fwhm_strata": hdap_single_fwhm,
        "point6_twin_fwhm_strata": hdap_twin_fwhm,
        "point4_all_24_unexplained_summary": {
            "total": len(audit_rows),
            "stamps_matched": len(stamp_gallery),
            "rendered_gallery_png": rendered_gallery,
            "by_side_and_tier": dict(Counter(f"{r['side']}_Tier{r['tier']}" for r in audit_rows)),
            "median_stamp_corr_ab_shadow": round(statistics.median([r["stamp_corr_ab"] for r in audit_rows if r["side"] == "SHADOW" and r["stamp_corr_ab"] != ""]), 3),
            "median_stamp_corr_ab_sunlit": round(statistics.median([r["stamp_corr_ab"] for r in audit_rows if r["side"] == "SUNLIT" and r["stamp_corr_ab"] != ""]), 3),
            "candidates": audit_rows,
        },
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dasch-cache", default=os.path.join(REPO_DIR, "cache", "platephot"))
    ap.add_argument("--hdap-extracted", default=os.path.join(REPO_DIR, "cache", "hdap", "extracted"))
    ap.add_argument("--hdap-stamps", default=os.path.join(REPO_DIR, "cache", "hdap", "stamps"))
    ap.add_argument("--mc-pts", type=int, default=500)
    args = ap.parse_args()

    res_harv = audit_harvard(args.dasch_cache, n_mc_pts=args.mc_pts)
    res_hdap = audit_heidelberg(args.hdap_extracted, args.hdap_stamps, n_mc_pts=args.mc_pts)

    out = {
        "harvard_dasch_dr7": res_harv,
        "heidelberg_hdap": res_hdap,
    }
    out_path = os.path.join(DATA_DIR, "v2", "v21_archives_beatriz_audit.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}\n")

    print("=== POINT 5: PURE STAR-FREE MONTE CARLO RANDOM-POINT SHADOW EXPOSURE BASELINE ===")
    hm = res_harv["point5_starfree_mc_baseline"]
    print(f"  Harvard DASCH (482 plates, 0 ATLAS stars): unw ratio={hm['unweighted_plate_mc']['ratio']} CI={hm['unweighted_plate_mc']['ci95_pair_boot']} | exp-w ratio={hm['exposure_weighted_mc']['ratio']} CI={hm['exposure_weighted_mc']['ci95_pair_boot']}")
    dm = res_hdap["point5_starfree_mc_baseline"]
    for col in ("single_plate_snr45", "tierA_all", "tierA_unexplained", "tierB_all", "tierB_unexplained"):
        r = dm[col]
        print(f"  Heidelberg HDAP ({col:18s}, 0 Gaia stars): obs={r['obs_dark_mc']:7.1f} exp={r['exp_dark_mc_expw']:7.1f} ratio={r['ratio_obs_over_exp_mc']} CI={r['ci95_pair_boot']}")

    print("\n=== POINT 6: HARVARD RELATIVE-FWHM STRATA (RAW ALL UNMATCHED, DOWN TO <0.50x) ===")
    for s in res_harv["point6_fwhm_strata_raw_all_unmatched"]:
        print(f"  {s['bin']:26s}: sh={s['shadow']:4d} su={s['sunlit']:4d} ratio={s['ratio']} CI={s['ci95']} p={s['p_one_sided_deficit']}")
    print("\n=== POINT 6: HARVARD RELATIVE-FWHM STRATA (VERIFIED SKYBOT TIER 2) ===")
    for s in res_harv["point6_fwhm_strata_tier2_verified"]:
        print(f"  {s['bin']:26s}: sh={s['shadow']:4d} su={s['sunlit']:4d} ratio={s['ratio']} CI={s['ci95']} p={s['p_one_sided_deficit']}")

    print("\n=== POINT 4: HEIDELBERG FWHM THRESHOLD SENSITIVITY LADDER (ORIGINAL 0.38x = PRIMARY) ===")
    for row in res_hdap["point4_fwhm_sensitivity_ladder"]:
        tA = row["tierA_all"]; tB = row["tierB_all"]
        uA = row["tierA_unexplained"]; uB = row["tierB_unexplained"]
        u_str = f"| Unex TierA={uA['shadow']}/{uA['sunlit']} ({uA['ratio']}) TierB={uB['shadow']}/{uB['sunlit']} ({uB['ratio']})" if uA else ""
        print(f"  {row['label']:26s}: TierA_all={tA['shadow']:2d}/{tA['sunlit']:2d} (bg={row['tierA_shifted_bg']['shadow']}/{row['tierA_shifted_bg']['sunlit']}) ratio={tA['ratio']} | TierB_all={tB['shadow']:2d}/{tB['sunlit']:2d} ratio={tB['ratio']} {u_str}")

    print("\n=== POINT 6: HEIDELBERG SINGLE-PLATE RELATIVE-FWHM STRATA (SNR >= 4.5) ===")
    for s in res_hdap["point6_single_plate_fwhm_strata"]:
        print(f"  {s['bin']:26s}: sh={s['shadow']:5d} su={s['sunlit']:5d} ratio={s['ratio']} CI={s['ci95']} p={s['p_one_sided_deficit']}")

    print("\n=== POINT 6: HEIDELBERG TWIN-MATCH RELATIVE-FWHM STRATA (by min rel_fwhm) ===")
    for s in res_hdap["point6_twin_fwhm_strata"]["by_min_rel_fwhm"]:
        a, u = s["tierA_all"], s["tierA_unexplained"]
        ba, bu = s["tierB_all"], s["tierB_unexplained"]
        print(f"  {s['bin']:26s}: TierA all={a['shadow']:2d}/{a['sunlit']:2d} ({a['ratio']}) unex={u['shadow']:2d}/{u['sunlit']:2d} ({u['ratio']}) | TierB all={ba['shadow']:2d}/{ba['sunlit']:2d} ({ba['ratio']}) unex={bu['shadow']:2d}/{bu['sunlit']:2d} ({bu['ratio']})")

    print("\n=== POINT 4: LEAVE-OUT B4447a_B4448b (49 CLEAN PAIRS) ===")
    lb = res_hdap["point4_leave_out_B4447a_B4448b"]
    print(f"  TierA unex (49 pairs): sh={lb['tierA_unexplained_49pairs']['shadow']} su={lb['tierA_unexplained_49pairs']['sunlit']} ratio={lb['tierA_unexplained_49pairs']['ratio']} CI={lb['tierA_unexplained_49pairs']['ci95']} p={lb['tierA_unexplained_49pairs']['p_one_sided_deficit']}")
    print(f"  TierB unex (49 pairs): sh={lb['tierB_unexplained_49pairs']['shadow']} su={lb['tierB_unexplained_49pairs']['sunlit']} ratio={lb['tierB_unexplained_49pairs']['ratio']} CI={lb['tierB_unexplained_49pairs']['ci95']} p={lb['tierB_unexplained_49pairs']['p_one_sided_deficit']}")

    print("\n=== POINT 4: ALL 24 UNEXPLAINED HDAP CANDIDATES FORENSIC TABLE ===")
    for r in res_hdap["point4_all_24_unexplained_summary"]["candidates"]:
        print(f"  #{r['id']:2d} {r['side']:8s} T{r['tier']} {r['key']:14s} minFW={r['min_rel_fwhm']:.2f}x sep={r['sep_ab_arcsec']:4.2f}\" nearG={r['nearest_gaia_sep']:5.1f}\"(BP{r['nearest_gaia_bp']}) r_ab={str(r['stamp_corr_ab']):>5s} grad=({str(r['stamp_bg_grad_a']):>4s},{str(r['stamp_bg_grad_b']):>4s}) [{r['forensic_flags']}]")


if __name__ == "__main__":
    main()
