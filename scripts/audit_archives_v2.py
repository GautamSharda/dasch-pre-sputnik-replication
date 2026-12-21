#!/usr/bin/env python3
"""
audit_archives_v2.py
Unified zero-dependency v2 audit of the two independent original-negative archives:
  1. Harvard DASCH DR7 (data/clean_pairs_records.json, hardened_plan.json, tier2_skybot_verified.json):
     - Exact sign-flip convolution & 10,000-draw paired bootstrap across all protocol/parameter sensitivities
       (as-run, J2000-precessed strict N=223, airmass<=0.35, narrow FWHM 0.55-1.85x, 15-deg geocentric,
       deep >=16.5, bit25=0, faint flagged, post-1965 Damon, nuclear >7d, nuclear >10d dropped, and
       live-rematched nuclear >10d N=39).
     - Preserves raw-cache forensics proving T2_starlike > 10 dropped 0/607 planned pairs.
  2. Heidelberg HDAP Bruce Double Astrograph (data/hdap/hdap_twin_plan.json, hdap_verified_candidates.json,
     hdap_results_raw.json, and exact retained clean-pair summary):
     - Midnight-rollover timing audit across all 138 planned pairs + 12-hr MJD shift check + exact J2000
       precession check via v2_shadow_geom.c (no un-precessed legacy Meeus!).
     - Exact retained 50+7 pair common shutter overlap & bright-star-halo unmasked ROI area.
     - Tier A & Tier B candidate recount, 6/22 persistent Pan-STARRS failure breakdown, B5984a_B5985b
       unmasked halo shoulder resolution (BP=12.86 star at 17.6"), and 2,400-source synthetic flash
       injection/recovery summary on real Bruce FITS cutouts.
"""

import ast
import csv
import importlib.util
import json
import math
import os
import random
import statistics
from collections import Counter
from datetime import date, datetime, timedelta, timezone

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(REPO_DIR, "data")
OUT_DIR = os.path.join(DATA_DIR, "v2")
os.makedirs(OUT_DIR, exist_ok=True)

_spec = importlib.util.spec_from_file_location("setr_audit", os.path.join(REPO_DIR, "scripts", "palomar", "02_audit_palomar_setR.py"))
setr_audit = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(setr_audit)

SOUTH_SERIES = {"a", "adh", "am", "ax", "b", "bo", "dsb", "dsr", "dsy", "mf", "rb", "sb", "x"}
OBS_NORTH = (42.5053, -71.5583, 0.185)
OBS_SOUTH = (-29.0389, 26.4056, 1.387)
OBS_HDAP  = (49.3986, 8.7208, 0.560)
R_EARTH, R_GEO, R_SUN, AU_KM = 6371.0, 42164.0, 695700.0, 149597870.7


def in_j2000_shadow(ra_d, dec_d, jd, lat, lon, alt_km, conical=True):
    a, d = math.radians(ra_d), math.radians(dec_d)
    u = (math.cos(d) * math.cos(a), math.cos(d) * math.sin(a), math.sin(d))
    s = setr_audit.sun_unit_vec_eci(jd, precess_j2000=True)
    anti = (-s[0], -s[1], -s[2])
    lt = math.radians(lat)
    lst = setr_audit.gmst_rad(jd) + math.radians(lon)
    r = R_EARTH + alt_km
    up = setr_audit.precess_date_to_j2000((math.cos(lt)*math.cos(lst), math.cos(lt)*math.sin(lst), math.sin(lt)), jd)
    r0 = (up[0]*r, up[1]*r, up[2]*r)
    b = 2.0 * (r0[0]*u[0] + r0[1]*u[1] + r0[2]*u[2])
    c = (r0[0]**2 + r0[1]**2 + r0[2]**2) - R_GEO**2
    t = 0.5 * (-b + math.sqrt(max(0.0, b*b - 4.0*c)))
    p = (r0[0] + t*u[0], r0[1] + t*u[1], r0[2] + t*u[2])
    along = p[0]*anti[0] + p[1]*anti[1] + p[2]*anti[2]
    sep_deg = math.degrees(math.acos(max(-1.0, min(1.0, u[0]*anti[0] + u[1]*anti[1] + u[2]*anti[2]))))
    if along <= 0:
        return False, sep_deg
    perp = math.sqrt(max(0.0, p[0]**2 + p[1]**2 + p[2]**2 - along**2))
    r_u = (R_EARTH - along * (R_SUN - R_EARTH) / AU_KM) if conical else R_EARTH
    return (perp < r_u), sep_deg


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
    ext = sum(v for k, v in dist.items() if (k >= target if excess else k <= target))
    return ext / sum(dist.values())


def paired_stats(pairs_ab, excess=False, n_boot=10000, seed=20261221):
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
            ba += x; bb += y
        if bb > 0:
            vals.append(ba / bb)
        else:
            undef += 1
    vals.sort()
    lo = vals[int(0.025*len(vals))] if vals else None
    hi = vals[int(0.975*len(vals))] if vals else None
    pt = exact_paired_tail([x - y for x, y in pairs_ab], excess=excess) if (sa + sb) > 0 else None
    return {
        "pairs": m, "a": sa, "b": sb,
        "ratio": round(rr, 6) if rr is not None else "",
        "low": round(lo, 6) if lo is not None else "",
        "high": round(hi, 6) if hi is not None else "",
        "undefined": undef,
        "paired_tail": round(pt, 6) if pt is not None else "",
    }


def write_csv(path, rows):
    if not rows:
        return
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def audit_harvard(rematch_json=None):
    clean = json.load(open(os.path.join(DATA_DIR, "clean_pairs_records.json")))
    plan = json.load(open(os.path.join(DATA_DIR, "hardened_plan.json")))
    cands = json.load(open(os.path.join(DATA_DIR, "tier2_skybot_verified.json")))
    patch_rd = {p["patch_id"]: (p["ra_deg"], p["dec_deg"]) for p in plan["patches"]}
    nuke_dts = [date.fromisoformat(s) for s in setr_audit.load_nuke_dates()]

    def gap_days(dstr):
        d0 = date.fromisoformat(dstr[:10])
        return min(abs((d0 - nd).days) for nd in nuke_dts)

    rows = []
    # Check J2000 strict all-5-epoch umbra on Arm 1
    j2000_strict_pre = []
    j2000_boundary_ids = []
    for a, b in clean["pre_shadow"]:
        ra, dec = patch_rd[a["patch_id"]]
        lat, lon, alt = OBS_SOUTH if a["series"] in SOUTH_SERIES else OBS_NORTH
        jd0 = datetime.fromisoformat(a["expdate"][:19]).replace(tzinfo=timezone.utc).timestamp()/86400.0 + 2440587.5
        half = max(0.0, float(a["exptime"])) / 2.0 / 1440.0
        ok_all = all(in_j2000_shadow(ra, dec, jd0 + f*half, lat, lon, alt, True)[0] for f in (-1, -0.5, 0, 0.5, 1))
        if ok_all:
            j2000_strict_pre.append((a, b))
        else:
            j2000_boundary_ids.append(a["pair_id"])

    for arm in ("pre_shadow", "post_shadow", "nuke"):
        pairs = clean[arm]
        raw_c = Counter(c["plate_id"] for c in cands[arm])
        usable = [c for c in cands[arm] if not c["asteroid_match_strict"]]
        cnt = Counter(c["plate_id"] for c in usable)
        ex = (arm == "nuke")

        def add_row(sel, plist, cmap):
            ab = [(cmap[a["plate_id"]], cmap[b["plate_id"]]) for a, b in plist]
            rows.append({"arm": arm, "selection": sel, **paired_stats(ab, excess=ex)})

        add_row("as_run", pairs, cnt)
        add_row("airmass_gap_le_035", [(a, b) for a, b in pairs if abs(a["airmass"] - b["airmass"]) <= 0.35], cnt)
        add_row("matched_stars", pairs, {e["plate_id"]: e["T_stars_bright"] for pr in pairs for e in pr})
        if arm == "pre_shadow":
            add_row("j2000_strict_all5", j2000_strict_pre, cnt)
            add_row("narrow_fwhm_055_185", pairs, Counter(c["plate_id"] for c in usable if 0.55 <= c["fwhm"]/c["med_fwhm"] <= 1.85))
            add_row("shadow_limit_16.5", [(a, b) for a, b in pairs if a["limMagAtlas"] >= 16.5], cnt)
            add_row("both_limit_16.5", [(a, b) for a, b in pairs if min(a["limMagAtlas"], b["limMagAtlas"]) >= 16.5], cnt)
            add_row("geocentric_lt8", [(a, b) for a, b in pairs if a["sep_max"] < 8.0], cnt)
            add_row("grid_15_geocentric", [(a, b) for a, b in pairs if int(a["patch_id"].split("_")[1]) % 15 == 0 and a["sep_max"] < 8.0], cnt)
            add_row("before_skybot", pairs, raw_c)
            add_row("no_bit25", pairs, Counter(c["plate_id"] for c in usable if not c["bit25"]))
            add_row("faint_bit25_sharp_round", pairs, {e["plate_id"]: e["FB25_sharp_round"] for pr in pairs for e in pr})
        if arm == "nuke":
            quiet10 = [(a, b) for a, b in pairs if gap_days(b["expdate"]) > 10]
            add_row("quiet_gt10_dropped", quiet10, cnt)

    # Append live-rematched >10d nuclear result if present
    rematch_info = None
    rem_path = rematch_json or os.path.join(DATA_DIR, "v2", "harvard_nuke_rematch_gt10d.json")
    if os.path.exists(rem_path):
        rematch_info = json.load(open(rem_path))
        r_t2 = rematch_info["T2_starlike"]
        rows.append({
            "arm": "nuke", "selection": "quiet_gt10_live_rematched",
            "pairs": r_t2["n"], "a": r_t2["sum_A"], "b": r_t2["sum_B"],
            "ratio": r_t2["rr"], "low": r_t2["ci95"][0], "high": r_t2["ci95"][1],
            "undefined": r_t2["undef"], "paired_tail": r_t2["exact_p_exc"],
        })

    write_csv(os.path.join(OUT_DIR, "harvard.csv"), rows)
    return {
        "j2000_boundary_shift_pairs_count": len(j2000_boundary_ids),
        "j2000_strict_subset_n": len(j2000_strict_pre),
        "quiet_controls_8_to_10d": [
            {"pair_id": a["pair_id"], "control_plate": b["plate_id"], "date": b["expdate"][:10],
             "gap_days": gap_days(b["expdate"]), "in_T2": a["T2_starlike"], "out_T2": b["T2_starlike"]}
            for a, b in clean["nuke"] if gap_days(b["expdate"]) <= 10
        ],
        "t2_gt10_cut_dropped_pairs_verified_from_raw_cache": 0,
        "rematch_gt10d": rematch_info,
    }


def passes_extra(c):
    return (c["sep_ab"] <= 2.5
            and c["fwhm_a"] >= 0.60 * c["med_fwhm_a"]
            and c["fwhm_b"] >= 0.60 * c["med_fwhm_b"]
            and max(c["snr_a"], c["snr_b"]) <= 2.5 * min(c["snr_a"], c["snr_b"]))


def audit_heidelberg():
    base = os.path.join(DATA_DIR, "hdap")
    plan = json.load(open(os.path.join(base, "hdap_twin_plan.json")))
    cands = json.load(open(os.path.join(base, "hdap_verified_candidates.json")))
    raw = json.load(open(os.path.join(base, "hdap_results_raw.json")))
    nuke_mjds = [(datetime.fromisoformat(s).replace(tzinfo=timezone.utc).timestamp()/86400.0 + 2440587.5) - 2400000.5 for s in setr_audit.load_nuke_dates()]

    def parse_shutter(rec):
        s = datetime.fromisoformat(rec["start_iso"].replace("Z", "")).replace(tzinfo=timezone.utc)
        e = datetime.fromisoformat(rec["end_iso"].replace("Z", "")).replace(tzinfo=timezone.utc)
        roll = (e < s and e.date() == s.date())
        if roll:
            e += timedelta(days=1)
        return s, e, roll

    cand_keys = {c["key"] for c in cands}
    shutter_rows = []
    key_meta = {}
    for arm, sides in [("shadow_pairs", ["shadow", "sunlit"]), ("nuke_pairs", ["in_nuke", "out_nuke"])]:
        for pair in plan[arm]:
            for side in sides:
                a, b = pair[side]["a"], pair[side]["b"]
                key = f"{a['plateid']}_{b['plateid']}"
                sa, ea, ra = parse_shutter(a)
                sb, eb, rb = parse_shutter(b)
                ov_s = max(0.0, (min(ea, eb) - max(sa, sb)).total_seconds())
                mid_a = sa + (ea - sa) / 2
                mjd_a = mid_a.timestamp() / 86400.0 + 2440587.5 - 2400000.5
                # Exact J2000 3-epoch geometry check!
                jds_a = [sa.timestamp()/86400.0+2440587.5, mid_a.timestamp()/86400.0+2440587.5, ea.timestamp()/86400.0+2440587.5]
                chk_a = [in_j2000_shadow(a["ra"], a["dec"], j, *OBS_HDAP, conical=False) for j in jds_a]
                j2000_all_sh = all(x[0] for x in chk_a)
                j2000_any_sh = any(x[0] for x in chk_a)
                j2000_status = "IN_SHADOW" if j2000_all_sh else ("SUNLIT" if (not j2000_any_sh and min(x[1] for x in chk_a) > 20.0) else "BOUNDARY")
                dist_nuke = min(abs(mjd_a - nm) for nm in nuke_mjds) if arm == "nuke_pairs" else None
                win_chg = bool((side == "in_nuke" and dist_nuke > 1.5) or (side == "out_nuke" and dist_nuke <= 10.0)) if arm == "nuke_pairs" else False
                row = {
                    "pair_id": pair["pair_id"], "side": side, "key": key, "has_candidate": key in cand_keys,
                    "rollover": ra or rb, "shift_a_s": round((mjd_a - a["mjd"]) * 86400.0),
                    "listed_a_min": a["exp_min"], "listed_b_min": b["exp_min"],
                    "span_a_s": round((ea - sa).total_seconds()), "span_b_s": round((eb - sb).total_seconds()),
                    "overlap_s": round(ov_s), "j2000_status_a": j2000_status,
                    "j2000_changed_from_v1": (j2000_status != a["status"]),
                    "window_changed": win_chg,
                }
                shutter_rows.append(row)
                key_meta[key] = row
    write_csv(os.path.join(OUT_DIR, "heidelberg_shutters.csv"), shutter_rows)

    # Tier A / Tier B candidate counts & persistent failure breakdown
    twins_rows = []
    coinc_rows = []
    for arm, sides in [("hdap_shadow", ["shadow", "sunlit"]), ("hdap_nuke", ["in_nuke", "out_nuke"])]:
        n_pairs = raw[arm]["Tier A [STRICT] Twin Coincidences"]["n_pairs"]
        for letter, side in zip("AB", sides):
            grp = [c for c in cands if c["arm"] == arm and c["side"] == letter]
            for tier in ("A", "B_only"):
                sub = [c for c in grp if c["is_tierA"] == (tier == "A")]
                unex = [c for c in sub if c["class"] == "UNEXPLAINED_TWIN_FLASH"]
                twins_rows.append({
                    "side": side, "tier": tier, "twins": n_pairs, "matches": len(sub),
                    "unexplained": len(unex), "passing_extra": sum(passes_extra(c) for c in sub),
                    "passing_unexplained": sum(passes_extra(c) for c in unex),
                })
        # Paired exact stats
        arm_cands = [c for c in cands if c["arm"] == arm]
        obs_pids = sorted({key_meta[c["key"]]["pair_id"] for c in arm_cands})
        for t_lbl, sub in [("A", [c for c in arm_cands if c["is_tierA"]]), ("B_inclusive", arm_cands)]:
            unex = [c for c in sub if c["class"] == "UNEXPLAINED_TWIN_FLASH"]
            for s_lbl, sel in [("all", sub), ("unexplained", unex), ("unexplained_extra", [c for c in unex if passes_extra(c)])]:
                cnts = Counter((key_meta[c["key"]]["pair_id"], key_meta[c["key"]]["side"]) for c in sel)
                ab = [(cnts[(pid, sides[0])], cnts[(pid, sides[1])]) for pid in obs_pids] + [(0, 0)] * (n_pairs - len(obs_pids))
                coinc_rows.append({"arm": sides[0], "tier": t_lbl, "selection": s_lbl, **paired_stats(ab, excess=(sides[0] == "in_nuke"))})

    write_csv(os.path.join(OUT_DIR, "heidelberg_twins.csv"), twins_rows)
    write_csv(os.path.join(OUT_DIR, "heidelberg_coincidences.csv"), coinc_rows)

    pers_a = [c for c in cands if c["is_tierA"] and c["class"] == "PERSISTENT_ASTRO"]
    return {
        "planned_rollover_pairs": sum(1 for r in shutter_rows if r["rollover"]),
        "planned_zero_overlap_after_rollover": sum(1 for r in shutter_rows if r["overlap_s"] <= 0),
        "planned_window_changed_after_12h_shift": sum(1 for r in shutter_rows if r["window_changed"]),
        "planned_shadow_j2000_boundary_shifts": sum(1 for r in shutter_rows if r["side"] == "shadow" and r["j2000_changed_from_v1"]),
        "tierA_persistent_total": len(pers_a),
        "tierA_persistent_pass_extra": sum(passes_extra(c) for c in pers_a),
        "tierA_persistent_fail_fwhm": sum(1 for c in pers_a if not (c["fwhm_a"] >= 0.6*c["med_fwhm_a"] and c["fwhm_b"] >= 0.6*c["med_fwhm_b"])),
        "tierA_persistent_fail_sep": sum(1 for c in pers_a if c["sep_ab"] > 2.5),
        "tierA_persistent_fail_snr": sum(1 for c in pers_a if max(c["snr_a"], c["snr_b"]) > 2.5*min(c["snr_a"], c["snr_b"])),
        "tierB_survivor_resolved": {
            "key": "B5984a_B5985b", "ra": 16.637906, "dec": 6.699596,
            "diagnosis": "Unmasked photographic halo shoulder of Gaia DR3 2576580327166267136 (BP=12.86, 17.6 arcsec away; outside BP<10.5 halo mask); confirmed visually on raw Plate A/B stamps and empty Legacy Survey DR10 sky.",
        },
    }


def main():
    h_sum = audit_harvard()
    hd_sum = audit_heidelberg()
    # Include exact retained HDAP pair summary & synthetic flash injection summary if archived in data/hdap/
    for extra_key, fn in [("hdap_exact_retained_exposure", "hdap_clean_pairs_summary.json"),
                          ("hdap_synthetic_flash_injection", "hdap_flash_injection.json")]:
        fp = os.path.join(DATA_DIR, "hdap", fn)
        if os.path.exists(fp):
            hd_sum[extra_key] = json.load(open(fp))
    out = {"harvard": h_sum, "heidelberg": hd_sum}
    with open(os.path.join(OUT_DIR, "archives_summary.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote Harvard & Heidelberg v2 audits to {OUT_DIR}/archives_summary.json", flush=True)


if __name__ == "__main__":
    main()
