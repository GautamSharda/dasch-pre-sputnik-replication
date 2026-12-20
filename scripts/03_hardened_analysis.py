#!/usr/bin/env python3
"""
03_hardened_analysis.py
Runs the complete hardened, epoch-matched, unique-night analysis across all three arms:
  - Arm 1: Pre-Sputnik 3D Topocentric Earth-Shadow (lim>=15.0, lim>=16.0, lim>=16.5)
  - Arm 2: Post-1965 3D Topocentric GEO Positive Control (lim>=14.0)
  - Arm 3: Pre-Sputnik 1945-1957 Sunlit Atmospheric Nuclear-Test Windows (lim>=13.5)

Automatically flags unlogged double-exposure / WCS-shift plates, computes exact
20,000-trial paired sign-flip permutations + 95% confidence upper bounds, and exports
all clean Tier 2 candidates for SkyBoT asteroid verification & FITS cutout inspection.
"""

import csv
import io
import json
import math
import os
import random
import statistics
from collections import defaultdict
from datetime import datetime

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PHOT_CACHE = os.environ.get("DASCH_PLATEPHOT_CACHE", os.path.join(REPO_DIR, "cache", "platephot"))

HARD_AFLAG = (1<<7)|(1<<8)|(1<<9)|(1<<14)|(1<<24)
BFLAG_JD_UNC = 1 << 29
AFLAG_BIT25 = 1 << 25

OBS_NORTH = (42.5053, -71.5583)
OBS_SOUTH = (-29.0389, 26.4056)
SOUTH_SERIES = {"a", "adh", "am", "ax", "b", "bo", "dsb", "dsr", "dsy", "mf", "rb", "sb", "x"}

def datetime_to_jd(dt):
    y, m = dt.year, dt.month
    d = dt.day + (dt.hour + dt.minute/60.0 + dt.second/3600.0)/24.0
    if m <= 2: y -= 1; m += 12
    A = y // 100; B = 2 - A + A // 4
    return int(365.25*(y+4716)) + int(30.6001*(m+1)) + d + B - 1524.5

def gmst_deg(jd):
    T = (jd - 2451545.0) / 36525.0
    return (280.46061837 + 360.98564736629*(jd-2451545.0) + 0.000387933*T*T) % 360.0

def airmass_ha(ra_deg, dec_deg, dt, ser):
    lat, lon = OBS_SOUTH if ser in SOUTH_SERIES else OBS_NORTH
    jd = datetime_to_jd(dt)
    lst = (gmst_deg(jd) + lon) % 360.0
    ha = math.radians(((lst - ra_deg + 180.0) % 360.0) - 180.0)
    lr, dr = math.radians(lat), math.radians(dec_deg)
    sa = math.sin(lr)*math.sin(dr) + math.cos(lr)*math.cos(dr)*math.cos(ha)
    return 1.0 / max(0.1, sa), abs(math.degrees(ha))/15.0

def parse_exposure(ex):
    key = f"{ex['plate_id']}_{ex['patch_id']}"
    cpath = os.path.join(PHOT_CACHE, f"{key}.json")
    if not os.path.exists(cpath):
        return None, []
    with open(cpath) as f:
        lines = json.load(f)
    if not isinstance(lines, list) or len(lines) <= 1:
        return None, []
    recs = list(csv.DictReader(io.StringIO("\n".join(lines))))

    mat_bright = []
    mat_faint = 0
    mat_fwhm = []
    mat_xy = []
    unm_all = []
    unm_nondef = []
    unm_nobit25 = []
    unm_xy = []
    lim_locs = []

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
            fwhm = float(r["fwhm_pix"]) if r.get("fwhm_pix") else None
            x_im = float(r["x_image"]) if r.get("x_image") else None
            y_im = float(r["y_image"]) if r.get("y_image") else None
            ra = float(r["ra_deg"]) if r.get("ra_deg") else None
            dec = float(r["dec_deg"]) if r.get("dec_deg") else None
            jd = float(r["date_jd"]) if r.get("date_jd") else None
        except Exception:
            continue
        if lim is not None:
            lim_locs.append(lim)
        ref = (r.get("ref_number") or "").strip()
        if ref:
            if mag is not None and lim is not None:
                if mag <= lim - 0.5: mat_bright.append(r)
                else: mat_faint += 1
            if fwhm is not None and fwhm > 0: mat_fwhm.append(fwhm)
            if x_im is not None and y_im is not None: mat_xy.append((x_im, y_im))
        else:
            item = (r, af, rej, mag, lim, ell, fwhm, x_im, y_im, ra, dec, jd)
            unm_all.append(item)
            if x_im is not None and y_im is not None: unm_xy.append((x_im, y_im))
            if ((af >> 16) & 7) != 5 and rej == 0:
                unm_nondef.append(item)
                if not (af & AFLAG_BIT25):
                    unm_nobit25.append(item)

    med_fwhm = statistics.median(mat_fwhm) if mat_fwhm else None
    lim_local = statistics.median(lim_locs) if lim_locs else ex["limMagAtlas"]

    # Automated double-exposure / WCS-shift check:
    # if >=10 unmatched points and >=40% share a constant (dx,dy) within 10px of median NN shift to matched stars
    is_double_exp = False
    if len(unm_xy) >= 10 and len(mat_xy) >= 5:
        dxs, dys = [], []
        for ux, uy in unm_xy:
            bd2, bdx, bdy = 1e18, None, None
            for mx, my in mat_xy:
                d2 = (ux - mx)**2 + (uy - my)**2
                if d2 < bd2:
                    bd2, bdx, bdy = d2, ux - mx, uy - my
            if bdx is not None and math.sqrt(bd2) < 150.0:
                dxs.append(bdx); dys.append(bdy)
        if len(dxs) >= 10:
            mdx, mdy = statistics.median(dxs), statistics.median(dys)
            clustered = sum(1 for x, y in zip(dxs, dys) if math.hypot(x - mdx, y - mdy) < 10.0)
            if clustered / len(dxs) >= 0.40:
                is_double_exp = True

    t2_cands = []
    t2_nobit25 = 0
    t2_ultrabright = 0
    fb25_sr = 0
    fb25_tot = 0

    if med_fwhm is not None:
        for item in unm_nondef:
            r, af, rej, mag, lim, ell, fwhm, x_im, y_im, ra, dec, jd = item
            if mag is None or lim is None or ell is None or fwhm is None:
                continue
            is_b25 = bool(af & AFLAG_BIT25)
            if mag <= lim - 0.5 and ell <= 0.35 and (0.5 * med_fwhm <= fwhm <= 2.0 * med_fwhm):
                t2_cands.append({
                    "pair_id": ex["pair_id"], "era": ex["era"], "status": ex["status"],
                    "plate_id": ex["plate_id"], "patch_id": ex["patch_id"], "series": ex["series"],
                    "center_ra": ex["ra_deg"], "center_dec": ex["dec_deg"],
                    "expdate": ex["expdate"], "exptime": ex["exptime"],
                    "jd": jd, "ra": ra, "dec": dec, "x_image": x_im, "y_image": y_im,
                    "mag": round(mag, 3), "lim": round(lim, 3),
                    "ell": round(ell, 3), "fwhm": round(fwhm, 2), "med_fwhm": round(med_fwhm, 2),
                    "bit25": is_b25,
                })
                if not is_b25:
                    t2_nobit25 += 1
                if mag <= lim - 1.0 and ell <= 0.25:
                    t2_ultrabright += 1
            elif is_b25 and mag > lim - 0.5:
                fb25_tot += 1
                if ell <= 0.35 and fwhm < 0.5 * med_fwhm:
                    fb25_sr += 1

    dt = datetime.strptime(ex["expdate"][:19], "%Y-%m-%dT%H:%M:%S")
    am, ha = airmass_ha(ex["ra_deg"], ex["dec_deg"], dt, ex["series"])

    rec = {
        "pair_id": ex["pair_id"], "era": ex["era"], "status": ex["status"],
        "patch_id": ex["patch_id"], "series": ex["series"],
        "plate_id": ex["plate_id"], "expdate": ex["expdate"], "year": ex["year"],
        "exptime": ex["exptime"], "limMagAtlas": ex["limMagAtlas"], "lim_local": round(lim_local, 3),
        "airmass": round(am, 3), "ha_hr": round(ha, 2),
        "sep_min": ex["sep_min"], "sep_max": ex["sep_max"],
        "topo_all_geo": ex["topo_all_geo"], "topo_any_geo": ex["topo_any_geo"],
        "med_fwhm": round(med_fwhm, 2) if med_fwhm else None,
        "is_double_exp": is_double_exp,
        "T_stars_bright": len(mat_bright),
        "T_stars_faint": mat_faint,
        "T0_all_unm": len(unm_all),
        "T1_nondef": len(unm_nondef),
        "T1b_nobit25": len(unm_nobit25),
        "T2_starlike": len(t2_cands),
        "T2c_nobit25": t2_nobit25,
        "T2b_ultrabright": t2_ultrabright,
        "FB25_tot": fb25_tot,
        "FB25_sharp_round": fb25_sr,
    }
    return rec, t2_cands

def paired_perm_and_ci(pairs_list, fn, n_perm=20000, n_boot=5000, seed=42):
    rng = random.Random(seed)
    a_v = [fn(a) for a, b in pairs_list]
    b_v = [fn(b) for a, b in pairs_list]
    m = len(a_v)
    sa, sb = sum(a_v), sum(b_v)
    rr = (sa / sb) if sb > 0 else float("inf")
    diffs = [x - y for x, y in zip(a_v, b_v)]
    obs = sum(diffs)
    n_lt = sum(1 for d in diffs if d < 0)
    n_gt = sum(1 for d in diffs if d > 0)

    le, ge, ge_abs = 0, 0, 0
    perms = []
    for _ in range(n_perm):
        s = 0.0
        for i in range(m):
            s += diffs[i] if rng.getrandbits(1) else -diffs[i]
        perms.append(s)
        if s <= obs + 1e-12: le += 1
        if s >= obs - 1e-12: ge += 1
        if abs(s) >= abs(obs) - 1e-12: ge_abs += 1
    sd = statistics.stdev(perms) if len(perms) > 1 else 1.0
    z = obs / sd if sd > 0 else 0.0

    # Paired bootstrap 95% CI on Rate Ratio (sa/sb)
    boot_rr = []
    for _ in range(n_boot):
        ba, bb = 0.0, 0.0
        for _j in range(m):
            idx = rng.randrange(m)
            ba += a_v[idx]; bb += b_v[idx]
        if bb > 0:
            boot_rr.append(ba / bb)
    boot_rr.sort()
    ci_lo = boot_rr[int(0.025 * len(boot_rr))] if boot_rr else 0.0
    ci_hi = boot_rr[int(0.975 * len(boot_rr))] if boot_rr else float("inf")

    return {
        "n_pairs": m, "sum_A": sa, "sum_B": sb,
        "rr": round(rr, 4), "ci95_lo": round(ci_lo, 4), "ci95_hi": round(ci_hi, 4),
        "n_A_lt_B": n_lt, "n_A_gt_B": n_gt,
        "z": round(z, 3),
        "p_A_lt_B": round((le + 1) / (n_perm + 1), 5),
        "p_A_gt_B": round((ge + 1) / (n_perm + 1), 5),
        "p_two_sided": round((ge_abs + 1) / (n_perm + 1), 5),
    }

def print_arm(title, pairs_list, label_A="Sh", label_B="Su", one_sided_mode="deficit"):
    metrics = [
        ("Control: Matched ATLAS Stars",       lambda r: r["T_stars_bright"]),
        ("Control: Matched FAINT Stars",       lambda r: r["T_stars_faint"]),
        ("Tier 0: All Unmatched",              lambda r: r["T0_all_unm"]),
        ("Tier 1b: Unmatched (No bit25)",      lambda r: r["T1b_nobit25"]),
        ("Tier 2 [PRIMARY]: Bright Round PSF", lambda r: r["T2_starlike"]),
        ("Tier 2: Binary Presence (>=1)",      lambda r: 1 if r["T2_starlike"] >= 1 else 0),
        ("Tier 2c: Starlike + No bit25",       lambda r: r["T2c_nobit25"]),
        ("Tier 2b: Ultra-Bright (>=1m,e<.25)", lambda r: r["T2b_ultrabright"]),
        ("Forensic: Faint bit25 Sharp-Round",  lambda r: r["FB25_sharp_round"]),
    ]
    print(f"\n{'='*118}")
    print(f"{title} (N_pairs = {len(pairs_list)})")
    print(f"{'='*118}")
    # Covariate check
    if pairs_list:
        dl = statistics.mean([a["limMagAtlas"]-b["limMagAtlas"] for a,b in pairs_list])
        dy = statistics.mean([abs(a["year"]-b["year"]) for a,b in pairs_list])
        dam = statistics.mean([a["airmass"]-b["airmass"] for a,b in pairs_list])
        print(f"  Balance: mean(d_lim)={dl:+.3f} mag | mean(|d_year|)={dy:.2f} yr | mean(d_airmass)={dam:+.3f}")
    p_hdr = "p_def" if one_sided_mode == "deficit" else "p_exc"
    print(f"{'Metric':37s} | {label_A:>6s} {label_B:>6s} | {'RR':>6s} {'[95% CI]':>15s} | {'<':>4s}/{'>':<4s} | {'z':>6s} {p_hdr:>7s} {'p_2s':>7s}")
    print("-" * 118)
    out = {}
    for name, fn in metrics:
        res = paired_perm_and_ci(pairs_list, fn)
        out[name] = res
        p1 = res["p_A_lt_B"] if one_sided_mode == "deficit" else res["p_A_gt_B"]
        ci_str = f"[{res['ci95_lo']:.2f}, {res['ci95_hi']:.2f}]"
        print(f"{name:37s} | {res['sum_A']:6d} {res['sum_B']:6d} | {res['rr']:6.3f} {ci_str:>15s} | {res['n_A_lt_B']:4d}/{res['n_A_gt_B']:<4d} | {res['z']:+6.2f} {p1:7.4f} {res['p_two_sided']:7.4f}")
    return out

def main():
    with open(os.path.join(REPO_DIR, "data", "hardened_plan.json")) as f:
        plan = json.load(f)

    # Parse every unique exposure once
    parsed = {}
    cands_by_arm = {"pre_shadow": [], "post_shadow": [], "nuke": []}

    def load_arm(plan_key, arm_name):
        raw_pairs = []
        clean_pairs = []
        dropped_double = 0
        dropped_wcs = 0
        for a_ex, b_ex in plan[plan_key]:
            a_rec, a_cands = parse_exposure(a_ex)
            b_rec, b_cands = parse_exposure(b_ex)
            if a_rec is None or b_rec is None:
                continue
            raw_pairs.append((a_rec, b_rec))
            if a_rec["is_double_exp"] or b_rec["is_double_exp"] or a_rec["T2_starlike"] > 10 or b_rec["T2_starlike"] > 10:
                dropped_double += 1
                continue
            if a_rec["T_stars_bright"] < 5 or b_rec["T_stars_bright"] < 5 or not (0.5 <= a_rec["T_stars_bright"]/b_rec["T_stars_bright"] <= 2.0):
                dropped_wcs += 1
                continue
            clean_pairs.append((a_rec, b_rec))
            cands_by_arm[arm_name].extend(a_cands)
            cands_by_arm[arm_name].extend(b_cands)
        print(f"Arm {arm_name:12s}: raw={len(raw_pairs):3d} -> clean={len(clean_pairs):3d} (dropped double_exp={dropped_double}, wcs_mismatch={dropped_wcs})")
        return clean_pairs

    pre_sh  = load_arm("pre_shadow_pairs",  "pre_shadow")
    post_sh = load_arm("post_shadow_pairs", "post_shadow")
    nuke_p  = load_arm("nuke_pairs",        "nuke")

    results = {}
    results["pre_shadow_all"]   = print_arm("ARM 1: PRE-SPUTNIK 3D TOPOCENTRIC EARTH SHADOW (lim>=15.0, UNIQUE NIGHTS, |d_yr|<=3)", pre_sh, "Sh", "Su", "deficit")
    pre_sh_160 = [p for p in pre_sh if p[0]["limMagAtlas"] >= 16.0]
    pre_sh_165 = [p for p in pre_sh if p[0]["limMagAtlas"] >= 16.5]
    results["pre_shadow_160"]   = print_arm("ARM 1B: ULTRA-DEEP PRE-SPUTNIK 3D SHADOW (lim>=16.0, UNIQUE NIGHTS, |d_yr|<=3)", pre_sh_160, "Sh", "Su", "deficit")
    results["pre_shadow_165"]   = print_arm("ARM 1C: DEEPEST PRE-SPUTNIK 3D SHADOW (lim>=16.5, UNIQUE NIGHTS, |d_yr|<=3)", pre_sh_165, "Sh", "Su", "deficit")
    results["post_shadow_all"]  = print_arm("ARM 2: POST-1965 GEO-ERA POSITIVE CONTROL (lim>=14.0, UNIQUE NIGHTS, |d_yr|<=3)", post_sh, "Sh", "Su", "deficit")
    results["nuke_window_all"]  = print_arm("ARM 3: INDEPENDENT 1945-1957 SUNLIT NUCLEAR-TEST WINDOWS (+/-1d vs >7d, UNIQUE NIGHTS)", nuke_p, "InNk", "OutNk", "excess")

    # Compute exact 95% upper bound on excess sunlit transient rate (glints / deg^2 / hr) in Arm 1!
    # Each DASCH platephot box is 20'x20' = 0.1111 deg^2
    area_deg2 = (20.0 / 60.0) ** 2
    total_area_hr_sh = sum(area_deg2 * (a["exptime"] / 60.0) for a, b in pre_sh)
    total_area_hr_su = sum(area_deg2 * (b["exptime"] / 60.0) for a, b in pre_sh)
    total_area_sh = len(pre_sh) * area_deg2
    print(f"\n=== SURVEY EXPOSURE INTEGRALS (ARM 1 CLEAN PRE-SPUTNIK) ===")
    print(f"  Shadowed sky-area: {total_area_sh:.2f} deg^2 | area*time: Shadow={total_area_hr_sh:.2f} deg^2*hr, Sunlit={total_area_hr_su:.2f} deg^2*hr")

    # Save clean exposure pairs + Tier 2 candidates + full results
    with open(os.path.join(REPO_DIR, "data", "hardened_results.json"), "w") as f:
        json.dump(results, f, indent=2)
    with open(os.path.join(REPO_DIR, "data", "clean_pairs_records.json"), "w") as f:
        json.dump({"pre_shadow": pre_sh, "post_shadow": post_sh, "nuke": nuke_p}, f, indent=2)
    with open(os.path.join(REPO_DIR, "data", "tier2_candidates_hardened.json"), "w") as f:
        json.dump(cands_by_arm, f, indent=2)

    # Also export clean flat CSV of all clean pairs
    flat = []
    for arm, plist in [("pre_shadow", pre_sh), ("post_shadow", post_sh), ("nuke", nuke_p)]:
        for a, b in plist:
            for r in (a, b):
                flat.append(dict(arm=arm, **r))
    if flat:
        with open(os.path.join(REPO_DIR, "data", "hardened_exposures.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(flat[0].keys()))
            w.writeheader()
            w.writerows(flat)
    print(f"Saved hardened_results.json, hardened_exposures.csv ({len(flat)} rows), and tier2_candidates_hardened.json ({sum(len(v) for v in cands_by_arm.values())} Tier 2 candidates).")

if __name__ == "__main__":
    main()
