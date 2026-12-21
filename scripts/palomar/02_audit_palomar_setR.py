#!/usr/bin/env python3
"""
02_audit_palomar_setR.py
Direct independent audit of Palomar POSS-I using:
  - Official STScI SurveyPlateList.txt (exact Palomar POSS-I E plate schedule & footprints)
  - Public VASCO Set R (5,399 vanishing-star candidates; not the published shadow catalog)
  - Exact 1949-1957 atmospheric nuclear-test dates (+/-1 day window)

Tests:
  A1. Naive 2,718-day calendar-day nuclear correlation on Set R (reproducing Bruehl/Doherty design)
  A2. Pure Palomar telescope-schedule nuclear correlation (ZERO transient data!)
  A3. Descriptive count rates restricted to archived observing days / plates
  B1. Single-start-time GEO cylindrical shadow sensitivity test on Set R
  B2. Plate-level count distribution (Fano factor, top outlier plates, radial edge gradient)
"""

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


def parse_stsci_ut(value):
    """Read the POSS-I archive's HH:hundredths-of-hour start field in UTC.

    The calendar date is kept as supplied. Corrected calendar dates are a
    separate data product; never infer them from this time-of-day conversion.
    """
    match = re.fullmatch(r"(\d{4}-\d{2}-\d{2})T([01]\d|2[0-3]):(\d{2})(?::00\.?)?", value.strip())
    if not match:
        raise ValueError(f"Malformed POSS-I archive timestamp: {value!r}")
    date, hour, fraction = match.groups()
    return datetime.fromisoformat(date).replace(tzinfo=timezone.utc) + timedelta(
        hours=int(hour), seconds=36 * int(fraction))


def parse_plate_list():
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
    for row in rows_iter:
        surv = row.get("Survey", "")
        surveys[surv] += 1
        if surv != "POSSI-E":
            continue
        try:
            ra = float(row["RightAscension"])
            dec = float(row["Declination"])
            ut = row["UTobservation"].strip()
            dt = parse_stsci_ut(ut)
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
        except (ValueError, KeyError) as exc:
            raise ValueError(f"Invalid archive row {row.get('plateID', 'unknown')}") from exc
    print("Survey counts:", dict(surveys.most_common(10)))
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


def main():
    plates_all = parse_plate_list()
    setR = parse_setR()
    print(f"Loaded {len(plates_all)} POSSI-E plates total; {len(setR)} Set R candidates.")

    # Study window from Bruehl & Villarroel (2025) & Doherty (2026): 1949-11-19 to 1957-04-28
    d_start = datetime(1949, 11, 19, tzinfo=timezone.utc)
    d_end = datetime(1957, 4, 28, tzinfo=timezone.utc)
    n_cal_days = (d_end - d_start).days + 1
    print(f"Bruehl/Doherty study window: 1949-11-19 to 1957-04-28 = {n_cal_days} calendar days.")

    # Filter POSSI-E plates: (a) all in study window, (b) northern-overlapping (Dec >= -3.5 deg, matching Set R/W/V coverage!)
    p_win_all = [p for p in plates_all if d_start <= p["dt"] < d_end + timedelta(days=1)]
    p_win_north = [p for p in p_win_all if p["dec"] >= -3.5]
    # Note: check Set R Dec min!
    min_r_dec = min(dec for _, dec in setR)
    print(f"POSSI-E plates in study window: ALL={len(p_win_all)} ({len({p['date'] for p in p_win_all})} days) | NORTH(Dec>=-3.5)={len(p_win_north)} ({len({p['date'] for p in p_win_north})} days)")
    print(f"Set R Declination range: {min_r_dec:.2f} to {max(dec for _, dec in setR):.2f} deg (N={len(setR)})")

    # Assign each Set R object to its nearest POSSI-E plate (within 3.4 deg box half-width)
    # Use ALL POSSI-E plates with Dec >= -4.0 (pre-1958)
    p_north_all = [p for p in plates_all if p["dec"] >= -4.0]
    counts_by_plate = Counter()
    r_assignments = []
    unassigned = 0
    ambiguous = 0
    for ra, dec in setR:
        best_r, best_p = 999.0, None
        footprint_hits = 0
        for p in p_north_all:
            if abs(dec - p["dec"]) > 3.6:
                continue
            dx, dy = ang_offset_deg(ra, dec, p["ra"], p["dec"])
            if abs(dx) <= 3.35 and abs(dy) <= 3.35:
                footprint_hits += 1
                r = math.hypot(dx, dy)
                if r < best_r:
                    best_r, best_p = r, p
        ambiguous += footprint_hits > 1
        if best_p is not None:
            counts_by_plate[best_p["plateID"]] += 1
            r_assignments.append((ra, dec, best_p, best_r))
        else:
            unassigned += 1

    print(f"Matched {len(r_assignments)}/{len(setR)} Set R objects to northern POSSI-E plates (unassigned={unassigned}, approximate overlap matches={ambiguous}).")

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
    setR_days = {p["date"] for _, _, p, _ in r_assignments if d_start <= p["dt"] < d_end + timedelta(days=1)}
    setR_count_by_day = Counter(p["date"] for _, _, p, _ in r_assignments if d_start <= p["dt"] < d_end + timedelta(days=1))
    plates_by_day = Counter(p["date"] for p in p_win_north)

    cal_days = [(d_start + timedelta(days=i)).strftime("%Y-%m-%d") for i in range(n_cal_days)]

    def two_by_two(days_list, event_set, cond_set, label):
        a = sum(1 for d in days_list if d in cond_set and d in event_set)
        b = sum(1 for d in days_list if d in cond_set and d not in event_set)
        c = sum(1 for d in days_list if d not in cond_set and d in event_set)
        dd = sum(1 for d in days_list if d not in cond_set and d not in event_set)
        r1 = a / (a + b) if (a + b) else 0
        r0 = c / (c + dd) if (c + dd) else 0
        rr = r1 / r0 if r0 else 0
        # Exact chi-square z
        n = a + b + c + dd
        num = (a * dd - b * c)
        den = math.sqrt((a + b) * (c + dd) * (a + c) * (b + dd)) if (a + b) * (c + dd) * (a + c) * (b + dd) > 0 else 1
        z = num * math.sqrt(n) / den
        # 2-sided normal approx p
        p2 = math.erfc(abs(z) / math.sqrt(2.0))
        print(f"  {label:52s} | InWin={a:3d}/{a+b:3d} ({100*r1:5.1f}%) vs Out={c:3d}/{c+dd:4d} ({100*r0:5.1f}%) | RR={rr:.3f} z={z:+5.2f} p={p2:.4f}")
        return rr, z, p2

    print("\n================ TEST A: PALOMAR NUCLEAR-TEST AUDIT (1949-11-19 to 1957-04-28) ================")
    print(f"  Total calendar days={n_cal_days} | In +/-1d nuke window={sum(1 for d in cal_days if d in nuke_win_days)}")
    print(f"  Northern POSSI-E observing days={len(obs_days_north)} | Days with >=1 Set R object={len(setR_days)} ({100*len(setR_days)/len(obs_days_north):.1f}% of obs days!)")
    two_by_two(cal_days, setR_days, nuke_win_days, "A1. NAIVE 2,718 days: >=1 Set R vs Nuke (+/-1d)")
    two_by_two(cal_days, obs_days_north, nuke_win_days, "A2. PURE PALOMAR SCHEDULE (0 transients!): ObsDay")
    two_by_two(cal_days, obs_days_all, nuke_win_days, "A2b. PURE PALOMAR SCHEDULE (All Dec): ObsDay")
    two_by_two(sorted(obs_days_north), setR_days, nuke_win_days, "A3. ARCHIVE OBSERVING DAYS: >=1 Set R vs Nuke")

    # Rate per plate on actual northern observing days (in nuke window vs out of nuke window)
    p_in = [p for p in p_win_north if p["date"] in nuke_win_days]
    p_out = [p for p in p_win_north if p["date"] not in nuke_win_days]
    cnt_in = [counts_by_plate[p["plateID"]] for p in p_in]
    cnt_out = [counts_by_plate[p["plateID"]] for p in p_out]
    m_in = statistics.mean(cnt_in) if cnt_in else 0
    m_out = statistics.mean(cnt_out) if cnt_out else 0
    # Legacy diagnostic only: individual plate counts are not exchangeable
    # under date/campaign clustering. See v2 for block-aware inference.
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
    print(f"  A4. DESCRIPTIVE PER-PLATE RATE: InNuke={sum(cnt_in)}/{len(cnt_in)} plates (mean {m_in:.2f}, med {statistics.median(cnt_in):.1f}) vs Out={sum(cnt_out)}/{len(cnt_out)} (mean {m_out:.2f}, med {statistics.median(cnt_out):.1f}) | IRR={m_in/m_out:.3f} legacy_perm_p_exc={(ge+1)/10001:.4f}")

    # =========================================================================
    # TEST B: PALOMAR 3D EARTH'S SHADOW AUDIT + OVERDISPERSION + RADIAL GRADIENT
    # =========================================================================
    print("\n================ TEST B: PALOMAR 3D EARTH'S-SHADOW & OVERDISPERSION AUDIT (Set R) ================")
    # Sample 11x11 uniform sky grid across every northern POSSI-E plate to measure exact geometric shadow fraction!
    grid_tot = 0
    grid_sh = 0
    plates_with_shadow = []
    plate_shadow_frac = {}
    for p in p_north_all:
        # Single corrected archive start, not a calibrated exposure midpoint.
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
        frac = sh_g / tot_g
        plate_shadow_frac[p["plateID"]] = frac
        if sh_g > 0:
            plates_with_shadow.append((p, frac, counts_by_plate[p["plateID"]]))

    obs_by_plate = Counter(p["plateID"] for ra, dec, p, _ in r_assignments
                           if in_3d_geo_shadow(ra, dec, p["jd"]))
    n_obj_sh = sum(obs_by_plate.values())
    geom_frac = grid_sh / grid_tot
    obs_frac = n_obj_sh / len(r_assignments)
    exp_sh = geom_frac * len(r_assignments)

    # Plate-level overdispersion across all northern POSSI-E plates
    all_p_cnts = [counts_by_plate[p["plateID"]] for p in p_north_all]
    mean_p = statistics.mean(all_p_cnts)
    var_p = statistics.variance(all_p_cnts)
    fano = var_p / mean_p
    top_plates = sorted([(counts_by_plate[p["plateID"]], p["plateID"], p["date"], p["dec"]) for p in p_north_all], reverse=True)

    print(f"  Northern POSSI-E plates: {len(p_north_all)} | Plates intersecting 3D Earth's shadow: ONLY {len(plates_with_shadow)} plates!")
    print(f"  Geometric 3D shadow area fraction: {100*geom_frac:.3f}% (expected Set R in shadow if uniform = {exp_sh:.1f})")
    print(f"  Observed Set R in 3D shadow: {n_obj_sh} / {len(r_assignments)} ({100*obs_frac:.3f}%) -> Naive RR = {obs_frac/geom_frac:.3f}")
    print(f"  PLATE OVERDISPERSION (Fano = Var/Mean): mean={mean_p:.2f}, med={statistics.median(all_p_cnts):.1f}, max={max(all_p_cnts)}, Var/Mean = {fano:.1f}x Poisson!!")
    print("  Top 5 Set R burst plates:", top_plates[:5])
    print(f"  Top 10 plates hold {sum(x[0] for x in top_plates[:10])}/{len(r_assignments)} ({100*sum(x[0] for x in top_plates[:10])/len(r_assignments):.1f}%) of Set R!")

    # Legacy exchangeable-plate diagnostic, not a calibrated p-value.
    # Dates, plate properties and within-plate positions are not exchangeable.
    sh_fracs = [f for _, f, _ in plates_with_shadow]
    n_sh_p = len(sh_fracs)
    le_mc = 0
    mc_vals = []
    for _ in range(20000):
        samp = rng.sample(all_p_cnts, n_sh_p)
        # Expected count if shadow fell on those plates with those exact shadow fractions
        sim_sh = sum(c * f for c, f in zip(samp, sh_fracs))
        mc_vals.append(sim_sh)
        if sim_sh <= n_obj_sh + 1e-9:
            le_mc += 1
    print(f"  LEGACY EXCHANGEABLE-PLATE DIAGNOSTIC (20,000 random plate placements): median_sim={statistics.median(mc_vals):.1f}, p5={sorted(mc_vals)[1000]:.1f}, obs={n_obj_sh} -> descriptive p_def = {(le_mc+1)/20001:.4f}")

    loo = []
    for plate_id, fraction in plate_shadow_frac.items():
        remaining_area = (geom_frac * len(p_north_all) - fraction) / (len(p_north_all) - 1)
        remaining_count = len(r_assignments) - counts_by_plate[plate_id]
        if remaining_count and remaining_area > 0:
            loo.append(((n_obj_sh - obs_by_plate[plate_id]) / (remaining_area * remaining_count), plate_id))
    if loo:
        low, low_plate = min(loo)
        high, high_plate = max(loo)
        print(f"  LEAVE ONE PLATE OUT: pooled RR {low:.3f} (omit {low_plate}) to {high:.3f} (omit {high_plate})")

    # Radial density (center r <= 2.0 deg vs outer r > 2.0 deg)
    n_inner = sum(1 for _, _, _, r in r_assignments if r <= 2.0)
    n_outer = len(r_assignments) - n_inner
    area_in = math.pi * 2.0**2
    area_out = 6.5**2 - area_in
    print(f"  RADIAL PLATE GRADIENT: Inner (r<=2 deg)={n_inner/area_in:.2f}/deg^2 vs Outer (r>2 deg)={n_outer/area_out:.2f}/deg^2 (Outer/Inner = {(n_outer/area_out)/(n_inner/area_in):.2f}x!)")

    # List the actual shadow plates and their counts
    print("\n  Shadow-intersecting POSSI-E plates (sorted by shadow fraction):")
    for p, f, c in sorted(plates_with_shadow, key=lambda x: x[1], reverse=True)[:12]:
        print(f"    {p['plateID']:6s} {p['date']} ra={p['ra']:6.2f} dec={p['dec']:+6.2f} sh_frac={100*f:5.1f}% | SetR_on_plate={c:3d}")


if __name__ == "__main__":
    main()
