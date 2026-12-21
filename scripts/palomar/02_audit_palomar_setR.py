#!/usr/bin/env python3
"""
02_audit_palomar_setR.py
Direct independent audit of Palomar POSS-I using:
  - Official STScI SurveyPlateList.txt (exact Palomar POSS-I E plate schedule & footprints)
  - Public VASCO Set R (5,399 cleanest vetted Palomar red candidates from SVO CAB)
  - Exact 1949-1957 atmospheric nuclear-test dates (+/-1 day window)

Tests:
  A1. Naive 2,718-day calendar-day nuclear correlation on Set R (reproducing Bruehl/Doherty design)
  A2. Pure Palomar telescope-schedule nuclear correlation (ZERO transient data!)
  A3. Properly normalized nuclear correlation restricted to actual Palomar observing days / plates!
  B1. Exact 3D topocentric Earth's-shadow test on Set R (naive Poisson vs plate-level overdispersion)
  B2. Plate-level count distribution (Fano factor, top outlier plates, radial edge gradient)
"""

import argparse
import json
import math
import os
import random
import re
import statistics
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from datetime import datetime, timedelta, timezone

REPO_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BASE = os.path.join(REPO_DIR, "data", "palomar")
NUKE_SRC = os.path.join(REPO_DIR, "scripts", "01_survey_54_patches.py")

# Palomar Observatory (MPC 675)
PAL_LAT = 33.356
PAL_LON = -116.863
PAL_ALT_KM = 1.706
R_EARTH = 6371.0
R_GEO = 42164.0


def sun_unit_vec_eci(jd):
    n = jd - 2451545.0
    L = (280.460 + 0.9856474 * n) % 360.0
    g = math.radians((357.528 + 0.9856003 * n) % 360.0)
    lam = math.radians(L + 1.915 * math.sin(g) + 0.020 * math.sin(2.0 * g))
    eps = math.radians(23.439 - 0.0000004 * n)
    return (math.cos(lam), math.cos(eps) * math.sin(lam), math.sin(eps) * math.sin(lam))


def gmst_rad(jd):
    T = (jd - 2451545.0) / 36525.0
    return math.radians((280.46061837 + 360.98564736629 * (jd - 2451545.0) + 0.000387933 * T * T - T**3 / 38710000.0) % 360.0)


def pal_pos_eci_km(jd):
    lat = math.radians(PAL_LAT)
    lst = gmst_rad(jd) + math.radians(PAL_LON)
    r = R_EARTH + PAL_ALT_KM
    return (r * math.cos(lat) * math.cos(lst), r * math.cos(lat) * math.sin(lst), r * math.sin(lat))


def in_3d_geo_shadow(ra_deg, dec_deg, jd):
    ra, dec = math.radians(ra_deg), math.radians(dec_deg)
    u = (math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec))
    s = sun_unit_vec_eci(jd)
    anti_s = (-s[0], -s[1], -s[2])
    r0 = pal_pos_eci_km(jd)
    b = 2.0 * (r0[0] * u[0] + r0[1] * u[1] + r0[2] * u[2])
    c = (r0[0]**2 + r0[1]**2 + r0[2]**2) - R_GEO**2
    t_hit = (-b + math.sqrt(max(0.0, b * b - 4.0 * c))) / 2.0
    p = (r0[0] + t_hit * u[0], r0[1] + t_hit * u[1], r0[2] + t_hit * u[2])
    along = p[0] * anti_s[0] + p[1] * anti_s[1] + p[2] * anti_s[2]
    if along <= 0:
        return False
    perp2 = max(0.0, (p[0]**2 + p[1]**2 + p[2]**2) - along**2)
    return math.sqrt(perp2) < R_EARTH


def parse_stsci_ut_observation(ut, mode="decimal_hour"):
    """Parse STScI POSSI-E UTobservation timestamp.

    STScI SurveyPlateList encodes POSSI-E UTobservation as YYYY-MM-DDTHH:cc:00
    where cc is hundredths of an hour (360/937 POSSI-E records have cc >= 60,
    e.g., 08L9 = 1953-01-09T06:67:00 -> 06:40:12 UTC).

    mode="decimal_hour" applies the corrected hundredths-of-an-hour parser.
    mode="legacy_minutes" reproduces the v1.0.2 clock-minute parser for baseline
    comparison.
    """
    m = re.match(r"(\d{4}-\d{2}-\d{2})T(\d{2}):(\d{2})", ut.strip())
    if not m:
        raise ValueError(f"Unrecognized UTobservation format: {ut!r}")
    dstr, hh, val = m.group(1), int(m.group(2)), int(m.group(3))
    base = datetime.strptime(dstr, "%Y-%m-%d").replace(tzinfo=timezone.utc)
    if mode == "decimal_hour":
        return base + timedelta(hours=hh + val / 100.0)
    if mode == "legacy_minutes":
        if val >= 60:
            hh += val // 60
            val = val % 60
        return base + timedelta(hours=hh, minutes=val)
    raise ValueError(f"Unknown clock mode: {mode!r}")


def parse_plate_list(clock_mode="decimal_hour"):
    import csv
    raw_txt = os.path.join(BASE, "SurveyPlateList.txt")
    csv_path = os.path.join(BASE, "possi_e_plates.csv")
    rows_iter = []
    if os.path.exists(raw_txt):
        raw = open(raw_txt, "rb").read()
        txt = raw.decode("utf-16", errors="ignore")
        lines = txt.splitlines()
        hdr_line, dash_line = lines[0], lines[1]
        spans = [(m.start(), m.end()) for m in re.finditer(r"-+", dash_line)]
        cols = [hdr_line[a:b].strip() for a, b in spans]
        for line in lines[2:]:
            if len(line) < 50:
                continue
            rows_iter.append(dict(zip(cols, [line[a:b].strip() for a, b in spans])))
    elif os.path.exists(csv_path):
        with open(csv_path) as f:
            rows_iter = list(csv.DictReader(f))
    else:
        raise FileNotFoundError("Neither SurveyPlateList.txt nor possi_e_plates.csv found in data/palomar/")

    surveys = Counter()
    plates = []
    n_ge60 = 0
    for row in rows_iter:
        surv = row.get("Survey", "")
        surveys[surv] += 1
        if surv != "POSSI-E":
            continue
        try:
            ra = float(row["RightAscension"])
            dec = float(row["Declination"])
            ut = row["UTobservation"].strip()
            m = re.match(r"(\d{4}-\d{2}-\d{2})T(\d{2}):(\d{2})", ut)
            if not m:
                continue
            if int(m.group(3)) >= 60:
                n_ge60 += 1
            dt = parse_stsci_ut_observation(ut, mode=clock_mode)
            jd = dt.timestamp() / 86400.0 + 2440587.5
            plates.append({
                "plateID": row["plateID"],
                "plateLabel": row["plateLabel"],
                "region": row["Region"],
                "ra": ra, "dec": dec,
                "ut": ut, "date": dt.strftime("%Y-%m-%d"),
                "dt": dt, "jd": jd,
                "year": float(row["Epoch"]),
                "grade": row.get("plateGrade", ""),
            })
        except Exception:
            continue
    print(f"Survey counts: {dict(surveys.most_common(10))} | clock_mode={clock_mode} (UT cc>=60: {n_ge60}/{len(plates)})")
    return plates


def parse_setR():
    tree = ET.parse(os.path.join(BASE, "setR_cs.xml"))
    root = tree.getroot()
    fields = [el.attrib.get("name") for el in root.iter() if el.tag.endswith("FIELD")]
    objs = []
    for tr in root.iter():
        if tr.tag.endswith("TR"):
            vals = [td.text for td in tr]
            row = dict(zip(fields, vals))
            objs.append((float(row["RA"]), float(row["DEC"])))
    return objs


def load_nuke_dates():
    txt = open(NUKE_SRC).read()
    return sorted(set(re.findall(r'"(19[45]\d-\d\d-\d\d)"', txt)))


def ang_offset_deg(ra1, dec1, ra2, dec2):
    dra = (ra1 - ra2)
    if dra > 180: dra -= 360
    elif dra < -180: dra += 360
    x = dra * math.cos(math.radians(dec2))
    y = dec1 - dec2
    return x, y


def run_audit(clock_mode="decimal_hour", write_json=None):
    plates_all = parse_plate_list(clock_mode=clock_mode)
    setR = parse_setR()
    print(f"Loaded {len(plates_all)} POSSI-E plates total; {len(setR)} Set R candidates.")

    # Study window from Bruehl & Villarroel (2025) & Doherty (2026): 1949-11-19 to 1957-04-28
    d_start = datetime(1949, 11, 19, tzinfo=timezone.utc)
    d_end = datetime(1957, 4, 28, tzinfo=timezone.utc)
    n_cal_days = (d_end - d_start).days + 1
    print(f"Bruehl/Doherty study window: 1949-11-19 to 1957-04-28 = {n_cal_days} calendar days.")

    # Filter POSSI-E plates: (a) all in study window, (b) northern-overlapping (Dec >= -3.5 deg, matching Set R coverage)
    p_win_all = [p for p in plates_all if d_start <= p["dt"] <= d_end + timedelta(days=1)]
    p_win_north = [p for p in p_win_all if p["dec"] >= -3.5]
    min_r_dec = min(dec for _, dec in setR)
    print(f"POSSI-E plates in study window: ALL={len(p_win_all)} ({len({p['date'] for p in p_win_all})} days) | NORTH(Dec>=-3.5)={len(p_win_north)} ({len({p['date'] for p in p_win_north})} days)")
    print(f"Set R Declination range: {min_r_dec:.2f} to {max(dec for _, dec in setR):.2f} deg (N={len(setR)})")

    # Assign each Set R object to its nearest POSSI-E plate (within 3.35 deg box half-width)
    p_north_all = [p for p in plates_all if p["dec"] >= -4.0]
    counts_by_plate = Counter()
    r_assignments = []
    unassigned = 0
    for ra, dec in setR:
        best_r, best_p = 999.0, None
        for p in p_north_all:
            if abs(dec - p["dec"]) > 3.6:
                continue
            dx, dy = ang_offset_deg(ra, dec, p["ra"], p["dec"])
            if abs(dx) <= 3.35 and abs(dy) <= 3.35:
                r = math.hypot(dx, dy)
                if r < best_r:
                    best_r, best_p = r, p
        if best_p is not None:
            counts_by_plate[best_p["plateID"]] += 1
            r_assignments.append((ra, dec, best_p, best_r))
        else:
            unassigned += 1

    print(f"Matched {len(r_assignments)}/{len(setR)} Set R objects to northern POSSI-E plates (unassigned={unassigned}).")

    # =========================================================================
    # TEST A: NUCLEAR-TEST CORRELATION — NAIVE 2,718 DAYS vs TELESCOPE SCHEDULE vs NORMALIZED
    # =========================================================================
    nuke_dates = [datetime.strptime(s, "%Y-%m-%d").replace(tzinfo=timezone.utc) for s in load_nuke_dates()]
    nuke_win_days = set()
    for nd in nuke_dates:
        for off in (-1, 0, 1):
            nuke_win_days.add((nd + timedelta(days=off)).strftime("%Y-%m-%d"))

    obs_days_north = {p["date"] for p in p_win_north}
    obs_days_all = {p["date"] for p in p_win_all}
    setR_days = {p["date"] for _, _, p, _ in r_assignments if d_start <= p["dt"] <= d_end + timedelta(days=1)}

    cal_days = [(d_start + timedelta(days=i)).strftime("%Y-%m-%d") for i in range(n_cal_days)]

    def two_by_two(days_list, event_set, cond_set, label):
        a = sum(1 for d in days_list if d in cond_set and d in event_set)
        b = sum(1 for d in days_list if d in cond_set and d not in event_set)
        c = sum(1 for d in days_list if d not in cond_set and d in event_set)
        dd = sum(1 for d in days_list if d not in cond_set and d not in event_set)
        r1 = a / (a + b) if (a + b) else 0
        r0 = c / (c + dd) if (c + dd) else 0
        rr = r1 / r0 if r0 else 0
        n = a + b + c + dd
        num = (a * dd - b * c)
        den = math.sqrt((a + b) * (c + dd) * (a + c) * (b + dd)) if (a + b) * (c + dd) * (a + c) * (b + dd) > 0 else 1
        z = num * math.sqrt(n) / den
        p2 = math.erfc(abs(z) / math.sqrt(2.0))
        print(f"  {label:52s} | InWin={a:3d}/{a+b:3d} ({100*r1:5.1f}%) vs Out={c:3d}/{c+dd:4d} ({100*r0:5.1f}%) | RR={rr:.3f} z={z:+5.2f} p={p2:.4f}")
        return {"in_events": a, "in_total": a + b, "out_events": c, "out_total": c + dd, "rr": rr, "z": z, "p": p2}

    print("\n================ TEST A: PALOMAR NUCLEAR-TEST AUDIT (1949-11-19 to 1957-04-28) ================")
    n_win_cal = sum(1 for d in cal_days if d in nuke_win_days)
    print(f"  Total calendar days={n_cal_days} | In +/-1d nuke window={n_win_cal}")
    print(f"  Northern POSSI-E observing days={len(obs_days_north)} | Days with >=1 Set R object={len(setR_days)} ({100*len(setR_days)/len(obs_days_north):.1f}% of obs days!)")
    res_a1 = two_by_two(cal_days, setR_days, nuke_win_days, "A1. NAIVE 2,718 days: >=1 Set R vs Nuke (+/-1d)")
    res_a2 = two_by_two(cal_days, obs_days_north, nuke_win_days, "A2. PURE PALOMAR SCHEDULE (0 transients!): ObsDay")
    res_a2b = two_by_two(cal_days, obs_days_all, nuke_win_days, "A2b. PURE PALOMAR SCHEDULE (All Dec): ObsDay")
    res_a3 = two_by_two(sorted(obs_days_north), setR_days, nuke_win_days, "A3. PROPER (Obs Days ONLY): >=1 Set R vs Nuke")

    p_in = [p for p in p_win_north if p["date"] in nuke_win_days]
    p_out = [p for p in p_win_north if p["date"] not in nuke_win_days]
    cnt_in = [counts_by_plate[p["plateID"]] for p in p_in]
    cnt_out = [counts_by_plate[p["plateID"]] for p in p_out]
    m_in = statistics.mean(cnt_in) if cnt_in else 0
    m_out = statistics.mean(cnt_out) if cnt_out else 0
    all_cnts = cnt_in + cnt_out
    rng = random.Random(42)
    obs_diff = m_in - m_out
    ge = 0
    n_in = len(cnt_in)
    for _ in range(10000):
        rng.shuffle(all_cnts)
        d = (sum(all_cnts[:n_in]) / n_in) - (sum(all_cnts[n_in:]) / len(cnt_out))
        if d >= obs_diff - 1e-12:
            ge += 1
    p_a4 = (ge + 1) / 10001
    print(f"  A4. PROPER PER-PLATE RATE (Obs Plates ONLY): InNuke={sum(cnt_in)}/{len(cnt_in)} plates (mean {m_in:.2f}, med {statistics.median(cnt_in):.1f}) vs Out={sum(cnt_out)}/{len(cnt_out)} (mean {m_out:.2f}, med {statistics.median(cnt_out):.1f}) | IRR={m_in/m_out:.3f} perm_p_exc={p_a4:.4f}")

    # =========================================================================
    # TEST B: PALOMAR 3D EARTH'S SHADOW AUDIT + OVERDISPERSION + RADIAL GRADIENT
    # =========================================================================
    print("\n================ TEST B: PALOMAR 3D EARTH'S-SHADOW & OVERDISPERSION AUDIT (Set R) ================")
    grid_tot = 0
    grid_sh = 0
    pop_grid_tot = 0
    pop_grid_sh = 0
    plates_with_shadow = []
    plate_shadow_frac = {}
    empty_plates = 0
    for p in p_north_all:
        sh_g = 0
        tot_g = 0
        cosd = max(0.05, math.cos(math.radians(p["dec"])))
        for ix in range(-5, 6):
            for iy in range(-5, 6):
                gra = (p["ra"] + (ix * 0.6) / cosd) % 360.0
                gdec = max(-89.9, min(89.9, p["dec"] + iy * 0.6))
                tot_g += 1
                if in_3d_geo_shadow(gra, gdec, p["jd"]):
                    sh_g += 1
        grid_tot += tot_g
        grid_sh += sh_g
        c_p = counts_by_plate[p["plateID"]]
        if c_p > 0:
            pop_grid_tot += tot_g
            pop_grid_sh += sh_g
        else:
            empty_plates += 1
        frac = sh_g / tot_g
        plate_shadow_frac[p["plateID"]] = frac
        if sh_g > 0:
            plates_with_shadow.append((p, frac, c_p))

    n_obj_sh = sum(1 for ra, dec, p, _ in r_assignments if in_3d_geo_shadow(ra, dec, p["jd"]))
    geom_frac = grid_sh / grid_tot
    obs_frac = n_obj_sh / len(r_assignments)
    exp_sh = geom_frac * len(r_assignments)

    # Populated-plate expectation (accounting for Set R's 93 zero-count plates)
    pop_geom_frac = pop_grid_sh / pop_grid_tot if pop_grid_tot else 0.0
    pop_exp_sh = pop_geom_frac * len(r_assignments)

    # Leave-08L9-out sensitivity
    n_08L9_sh = sum(1 for ra, dec, p, _ in r_assignments if p["plateID"] == "08L9" and in_3d_geo_shadow(ra, dec, p["jd"]))
    n_08L9_tot = counts_by_plate["08L9"]
    grid_sh_no08L9 = grid_sh - round(plate_shadow_frac.get("08L9", 0.0) * 121)
    grid_tot_no08L9 = grid_tot - 121
    exp_no08L9 = (grid_sh_no08L9 / grid_tot_no08L9) * (len(r_assignments) - n_08L9_tot)
    obs_no08L9 = n_obj_sh - n_08L9_sh
    rr_no08L9 = obs_no08L9 / exp_no08L9 if exp_no08L9 else 0.0

    all_p_cnts = [counts_by_plate[p["plateID"]] for p in p_north_all]
    mean_p = statistics.mean(all_p_cnts)
    var_p = statistics.variance(all_p_cnts)
    fano = var_p / mean_p
    top_plates = sorted([(counts_by_plate[p["plateID"]], p["plateID"], p["date"], p["dec"]) for p in p_north_all], reverse=True)

    print(f"  Northern POSSI-E plates: {len(p_north_all)} (empty in Set R: {empty_plates}) | Plates intersecting 3D Earth's shadow: ONLY {len(plates_with_shadow)} plates!")
    print(f"  Geometric 3D shadow area fraction (all 645): {100*geom_frac:.3f}% (expected Set R = {exp_sh:.1f})")
    print(f"  Populated-plate shadow fraction ({len(p_north_all)-empty_plates} plates): {100*pop_geom_frac:.3f}% (expected Set R = {pop_exp_sh:.1f}, +{100*(pop_geom_frac/geom_frac - 1):.1f}% sky-coverage shift)")
    print(f"  Observed Set R in 3D shadow: {n_obj_sh} / {len(r_assignments)} ({100*obs_frac:.3f}%) -> Raw RR={obs_frac/geom_frac:.3f} | Populated-sky RR={n_obj_sh/pop_exp_sh:.3f} | Omit-08L9 RR={rr_no08L9:.3f} ({obs_no08L9} vs {exp_no08L9:.1f})")
    print(f"  PLATE OVERDISPERSION (Fano = Var/Mean): mean={mean_p:.2f}, med={statistics.median(all_p_cnts):.1f}, max={max(all_p_cnts)}, Var/Mean = {fano:.1f}x Poisson!!")
    print("  Top 5 Set R burst plates:", top_plates[:5])
    print(f"  Top 10 plates hold {sum(x[0] for x in top_plates[:10])}/{len(r_assignments)} ({100*sum(x[0] for x in top_plates[:10])/len(r_assignments):.1f}%) of Set R!")

    sh_fracs = [f for _, f, _ in plates_with_shadow]
    n_sh_p = len(sh_fracs)
    le_mc = 0
    mc_vals = []
    for _ in range(20000):
        samp = rng.sample(all_p_cnts, n_sh_p)
        sim_sh = sum(c * f for c, f in zip(samp, sh_fracs))
        mc_vals.append(sim_sh)
        if sim_sh <= n_obj_sh + 1e-9:
            le_mc += 1
    p_def_mc = (le_mc + 1) / 20001
    print(f"  PROPER PLATE-CLUSTERED NULL (20,000 random plate placements): median_sim={statistics.median(mc_vals):.1f}, p5={sorted(mc_vals)[1000]:.1f}, obs={n_obj_sh} -> TRUE p_def = {p_def_mc:.4f}")

    n_inner = sum(1 for _, _, _, r in r_assignments if r <= 2.0)
    n_outer = len(r_assignments) - n_inner
    area_in = math.pi * 2.0**2
    area_out = 6.5**2 - area_in
    outer_inner = (n_outer / area_out) / (n_inner / area_in)
    print(f"  RADIAL PLATE GRADIENT: Inner (r<=2 deg)={n_inner/area_in:.2f}/deg^2 vs Outer (r>2 deg)={n_outer/area_out:.2f}/deg^2 (Outer/Inner = {outer_inner:.2f}x!)")

    print("\n  Shadow-intersecting POSSI-E plates (sorted by shadow fraction):")
    sh_table = []
    for p, f, c in sorted(plates_with_shadow, key=lambda x: x[1], reverse=True):
        sh_table.append({"plateID": p["plateID"], "date": p["date"], "ut": p["ut"], "ra": p["ra"], "dec": p["dec"], "sh_frac": round(f, 4), "setR_count": c})
    for row in sh_table[:12]:
        print(f"    {row['plateID']:6s} {row['date']} ra={row['ra']:6.2f} dec={row['dec']:+6.2f} sh_frac={100*row['sh_frac']:5.1f}% | SetR_on_plate={row['setR_count']:3d}")

    summary = {
        "clock_mode": clock_mode,
        "note": "Sample-specific Set R audit (N=5,399 vanishing-star subset); not a direct replication of the ~107,875 POSS-I transient catalog.",
        "study_window": {"start": "1949-11-19", "end": "1957-04-28", "calendar_days": n_cal_days, "nuclear_window_days": n_win_cal},
        "plates_north_total": len(p_north_all),
        "plates_north_empty_in_setR": empty_plates,
        "plates_north_populated_in_setR": len(p_north_all) - empty_plates,
        "setR_matched": len(r_assignments),
        "setR_unassigned": unassigned,
        "nuclear_audit": {
            "A1_naive_setR": res_a1,
            "A2_pure_schedule_north": res_a2,
            "A2b_pure_schedule_all_dec": res_a2b,
            "A3_obs_days_only": res_a3,
            "A4_per_plate": {
                "in_count": sum(cnt_in), "in_plates": len(cnt_in), "in_mean": m_in,
                "out_count": sum(cnt_out), "out_plates": len(cnt_out), "out_mean": m_out,
                "irr": m_in / m_out, "perm_p_exc": p_a4,
            },
        },
        "shadow_audit": {
            "shadow_plates_count": len(plates_with_shadow),
            "observed_in_shadow": n_obj_sh,
            "geom_frac_all_645": geom_frac,
            "expected_all_645": exp_sh,
            "rr_all_645": obs_frac / geom_frac,
            "geom_frac_populated": pop_geom_frac,
            "expected_populated": pop_exp_sh,
            "rr_populated": n_obj_sh / pop_exp_sh,
            "sky_coverage_shift_pct": 100.0 * (pop_geom_frac / geom_frac - 1.0),
            "omit_08L9": {"observed": obs_no08L9, "expected": exp_no08L9, "rr": rr_no08L9},
            "fano_factor": fano,
            "plate_clustered_mc_p_def": p_def_mc,
            "outer_inner_ratio": outer_inner,
            "shadow_plates": sh_table,
        },
    }
    if write_json:
        with open(write_json, "w") as f:
            json.dump(summary, f, indent=2)
        print(f"\nWrote Set R audit JSON to {write_json}")
    return summary


def main():
    parser = argparse.ArgumentParser(description="Direct Palomar POSS-I Set R & STScI schedule audit.")
    parser.add_argument("--legacy-v1-clock", action="store_true", help="Reproduce v1.0.2 minute-overflow UTobservation parsing.")
    parser.add_argument("--write-json", default=None, help="Optional path to write JSON summary.")
    args = parser.parse_args()
    mode = "legacy_minutes" if args.legacy_v1_clock else "decimal_hour"
    run_audit(clock_mode=mode, write_json=args.write_json)


if __name__ == "__main__":
    main()
