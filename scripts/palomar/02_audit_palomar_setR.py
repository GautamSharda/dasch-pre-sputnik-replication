#!/usr/bin/env python3
"""
02_audit_palomar_setR.py
Set R selection diagnostic on the original STScI dates and repository test list.
Use --legacy-clock to reproduce the v1.0.2 timestamp error. For corrected dates,
the full catalogue, exposure integration and clustered intervals run python -m scripts.v2.
"""

import argparse
import ast
import math
import os
import random
import re
import statistics
import xml.etree.ElementTree as ET
from collections import Counter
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


def parse_possi_time(value, *, legacy_clock=False):
    """STScI POSS-I E 'HH:hh' encodes hundredths of an hour, even below 60.

    This convention is specific to the log. VASCO NEW_UT is ordinary ISO time.
    See Hill's dates/plate_times.py and the VI/25 red exposure starts.
    """
    match = re.fullmatch(r"(\d{4}-\d{2}-\d{2})T(\d{2}):(\d{2})(?::00(?:\.0*)?)?", value.strip())
    if not match:
        raise ValueError(f"Unexpected POSS-I log timestamp {value!r}")
    day, hour, fraction = match.groups()
    start = datetime.fromisoformat(day).replace(hour=int(hour), tzinfo=timezone.utc)
    seconds_per_unit = 60 if legacy_clock else 36
    return start + timedelta(seconds=int(fraction) * seconds_per_unit)


def parse_plate_list(*, legacy_clock=False, archived_csv=False):
    import csv
    raw_txt = os.path.join(BASE, "SurveyPlateList.txt")
    csv_path = os.path.join(BASE, "possi_e_plates.csv")
    rows_iter = []
    if not archived_csv and os.path.exists(raw_txt):
        with open(raw_txt, "rb") as f:
            raw = f.read()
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
            dt = parse_possi_time(ut, legacy_clock=legacy_clock)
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
            raise ValueError(f"Invalid POSSI-E plate {row.get('plateID')}: {exc}") from exc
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
    # Only the date set defines the calendar. Other date literals are selection cuts.
    with open(NUKE_SRC) as source:
        for node in ast.parse(source.read()).body:
            if isinstance(node, ast.Assign) and getattr(node.targets[0], "id", None) == "NUKE_DATES":
                return sorted(ast.literal_eval(node.value))
    raise ValueError("Missing NUKE_DATES")


def ang_offset_deg(ra1, dec1, ra2, dec2):
    dra = (ra1 - ra2)
    if dra > 180: dra -= 360
    elif dra < -180: dra += 360
    x = dra * math.cos(math.radians(dec2))
    y = dec1 - dec2
    return x, y


def plate_matches(ra, dec, plates):
    """Approximate 6.7-degree boxes. Preserve input order for equal distances."""
    hits = []
    for plate in plates:
        if abs(dec - plate["dec"]) > 3.35:
            continue
        dx, dy = ang_offset_deg(ra, dec, plate["ra"], plate["dec"])
        if abs(dx) <= 3.35:
            hits.append((math.hypot(dx, dy), plate))
    return sorted(hits, key=lambda hit: hit[0])


def plate_grid(plate):
    """The original 11 by 11 approximation, including its polar clipping."""
    cosd = max(0.05, math.cos(math.radians(plate["dec"])))
    for ix in range(-5, 6):
        for iy in range(-5, 6):
            ra = (plate["ra"] + ix * 0.6 / cosd) % 360.0
            dec = max(-89.9, min(89.9, plate["dec"] + iy * 0.6))
            yield ra, dec


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--legacy-clock", action="store_true", help="v1.0.2 minute interpretation")
    args = parser.parse_args()
    print("STScI dates with", "v1.0.2 clock" if args.legacy_clock else "hundredths-of-hour clock")
    plates_all = parse_plate_list(legacy_clock=args.legacy_clock)
    setR = parse_setR()
    print(f"Loaded {len(plates_all)} POSSI-E plates total; {len(setR)} Set R candidates.")

    # Study window from Bruehl & Villarroel (2025) & Doherty (2026): 1949-11-19 to 1957-04-28
    d_start = datetime(1949, 11, 19, tzinfo=timezone.utc)
    d_end = datetime(1957, 4, 28, tzinfo=timezone.utc)
    n_cal_days = (d_end - d_start).days + 1
    print(f"Bruehl/Doherty study window: 1949-11-19 to 1957-04-28 = {n_cal_days} calendar days.")

    # The historical schedule uses a northern declination cut as a footprint proxy.
    p_win_all = [p for p in plates_all if d_start <= p["dt"] < d_end + timedelta(days=1)]
    p_win_north = [p for p in p_win_all if p["dec"] >= -3.5]
    min_r_dec = min(dec for _, dec in setR)
    print(f"POSSI-E plates in study window: ALL={len(p_win_all)} ({len({p['date'] for p in p_win_all})} days) | NORTH(Dec>=-3.5)={len(p_win_north)} ({len({p['date'] for p in p_win_north})} days)")
    print(f"Set R Declination range: {min_r_dec:.2f} to {max(dec for _, dec in setR):.2f} deg (N={len(setR)})")

    # Use the closest eligible centre, retaining a count of ambiguous assignments.
    p_north_all = [p for p in plates_all if p["dec"] >= -4.0]
    counts_by_plate = Counter()
    r_assignments = []
    unassigned = 0
    ambiguous = 0
    for ra, dec in setR:
        hits = plate_matches(ra, dec, p_north_all)
        if hits:
            ambiguous += len(hits) > 1
            best_r, best_p = hits[0]
            counts_by_plate[best_p["plateID"]] += 1
            r_assignments.append((ra, dec, best_p, best_r))
        else:
            unassigned += 1

    print(f"Assigned {len(r_assignments)}/{len(setR)} Set R objects (ambiguous={ambiguous}, unassigned={unassigned}).")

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
    setR_days = {p["date"] for p in p_win_north if counts_by_plate[p["plateID"]]}

    cal_days = [(d_start + timedelta(days=i)).strftime("%Y-%m-%d") for i in range(n_cal_days)]

    def two_by_two(days_list, event_set, cond_set, label):
        a = sum(1 for d in days_list if d in cond_set and d in event_set)
        b = sum(1 for d in days_list if d in cond_set and d not in event_set)
        c = sum(1 for d in days_list if d not in cond_set and d in event_set)
        dd = sum(1 for d in days_list if d not in cond_set and d not in event_set)
        r1 = a / (a + b) if (a + b) else 0
        r0 = c / (c + dd) if (c + dd) else 0
        rr = r1 / r0 if r0 else 0
        # Unclustered historical approximation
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
    print(f"  Northern POSSI-E observing days={len(obs_days_north)} | Days with >=1 Set R object={len(setR_days)} ({100*len(setR_days)/len(obs_days_north):.1f}% of observing dates)")
    print("  Historical unclustered two-sided tests on log dates")
    two_by_two(cal_days, setR_days, nuke_win_days, "A1. Calendar days with >=1 Set R candidate")
    two_by_two(cal_days, obs_days_north, nuke_win_days, "A2. Dates with eligible northern survey plates")
    two_by_two(cal_days, obs_days_all, nuke_win_days, "A2b. Dates with survey plates at any declination")
    two_by_two(sorted(obs_days_north), setR_days, nuke_win_days, "A3. Observing dates: >=1 Set R vs Nuke")

    # Rate per plate on actual northern observing days (in nuke window vs out of nuke window)
    p_in = [p for p in p_win_north if p["date"] in nuke_win_days]
    p_out = [p for p in p_win_north if p["date"] not in nuke_win_days]
    cnt_in = [counts_by_plate[p["plateID"]] for p in p_in]
    cnt_out = [counts_by_plate[p["plateID"]] for p in p_out]
    m_in = statistics.mean(cnt_in) if cnt_in else 0
    m_out = statistics.mean(cnt_out) if cnt_out else 0
    # Permutation test on per-plate counts (10,000 shuffles)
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
    print(f"  A4. Per-plate count: {sum(cnt_in)}/{len(cnt_in)} vs {sum(cnt_out)}/{len(cnt_out)}"
          f" | IRR={m_in/m_out:.3f} perm_p_exc={(ge+1)/10001:.4f}")

    # =========================================================================
    # TEST B: PALOMAR 3D EARTH'S SHADOW AUDIT + OVERDISPERSION + RADIAL GRADIENT
    # =========================================================================
    print("\n================ TEST B: PALOMAR 3D EARTH'S-SHADOW & OVERDISPERSION AUDIT (Set R) ================")
    # Start-time, cylindrical shadow proxy.
    grid_tot = 0
    grid_sh = 0
    plates_with_shadow = []
    for p in p_north_all:
        grid = list(plate_grid(p))
        tot_g = len(grid)
        sh_g = sum(in_3d_geo_shadow(ra, dec, p["jd"]) for ra, dec in grid)
        grid_tot += tot_g
        grid_sh += sh_g
        frac = sh_g / tot_g
        if sh_g > 0:
            plates_with_shadow.append((p, frac, counts_by_plate[p["plateID"]]))

    n_obj_sh = sum(1 for ra, dec, p, _ in r_assignments if in_3d_geo_shadow(ra, dec, p["jd"]))
    geom_frac = grid_sh / grid_tot
    obs_frac = n_obj_sh / len(r_assignments)
    exp_sh = geom_frac * len(r_assignments)

    # Plate-level overdispersion across all northern POSSI-E plates
    all_p_cnts = [counts_by_plate[p["plateID"]] for p in p_north_all]
    mean_p = statistics.mean(all_p_cnts)
    var_p = statistics.variance(all_p_cnts)
    fano = var_p / mean_p
    top_plates = sorted([(counts_by_plate[p["plateID"]], p["plateID"], p["date"], p["dec"]) for p in p_north_all], reverse=True)

    print(f"  Northern POSSI-E plates: {len(p_north_all)} | Plates with a shadowed grid point: {len(plates_with_shadow)}")
    print(f"  Shadowed grid fraction: {100*geom_frac:.3f}% (expected Set R in shadow if uniform = {exp_sh:.1f})")
    print(f"  Observed Set R in 3D shadow: {n_obj_sh} / {len(r_assignments)} ({100*obs_frac:.3f}%) -> Naive RR = {obs_frac/geom_frac:.3f}")
    print(f"  Counts by plate: mean={mean_p:.2f}, median={statistics.median(all_p_cnts):.1f},"
          f" max={max(all_p_cnts)}, variance/mean={fano:.1f}")
    print("  Top 5 Set R plates:", top_plates[:5])
    top_count = sum(x[0] for x in top_plates[:10])
    print(f"  Top 10 plates hold {top_count}/{len(r_assignments)} ({100*top_count/len(r_assignments):.1f}%) of assigned Set R")

    # Historical exchangeable-plate diagnostic. Omits within-plate sampling variance.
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
    print(f"  Historical plate placement (20,000 draws): median_sim={statistics.median(mc_vals):.1f},"
          f" obs={n_obj_sh} p_def = {(le_mc+1)/20001:.4f}")

    # Report counts only, since the archive lacks usable areas by radius.
    n_inner = sum(1 for _, _, _, r in r_assignments if r <= 2.0)
    n_outer = len(r_assignments) - n_inner
    print(f"  Radial counts (usable areas unknown): r<=2 deg {n_inner}, r>2 deg {n_outer}")

    print("\n  POSSI-E plates with modeled shadow on the grid (sorted by shadow fraction):")
    for p, f, c in sorted(plates_with_shadow, key=lambda x: x[1], reverse=True)[:12]:
        print(f"    {p['plateID']:6s} {p['date']} ra={p['ra']:6.2f} dec={p['dec']:+6.2f} sh_frac={100*f:5.1f}% | SetR_on_plate={c:3d}")


if __name__ == "__main__":
    main()
