#!/usr/bin/env python3
"""
02_audit_palomar_setR.py
Audited v2 Palomar POSS-I Set R selection, plate-clustering, and STScI log side-study.

IMPORTANT SCOPE NOTE (v2):
  Solano et al.'s Set R (N=5,399) was constructed for vanishing-star searches using
  aggressive multi-wavelength (optical + IR) counterpart filtering, leaves 93/645
  northern POSS-I E plates empty (+16.8% sky-coverage bias), and shares only 1,874
  positions (34.7%) within 1" of the 107,875-object VASCO transient catalog.
  It is therefore a selection and plate-clustering sensitivity audit, NOT a direct
  replication of the 107,875-object Palomar papers. For the full-catalog v2 reanalysis,
  see scripts/palomar/04_palomar_v2_full_audit.py.

Fixes from v1.0.2:
  1. Parses STScI UTobservation time-of-day as decimal hours (HH:cc = HH + cc/100 hr;
     e.g., 08L9 06:67 -> 06:40:12 UTC, not 07:07). Use --legacy-v1-clock only to
     reproduce the archived v1.0.2 baseline.
  2. Parses NUKE_DATES directly via ast.parse from scripts/01_survey_54_patches.py
     so unrelated date string literals (like "1945-07-01") are never scraped.
  3. Reports exact multi-box assignment ambiguity (2,255/5,398), populated-plate
     denominator (552/645), and leave-one-plate-out (08L9) sensitivity.
  4. Withdraws the erroneous v1 single-plate-area radial density calculation.
"""

import argparse
import ast
import csv
import json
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

PAL_LAT = 33.3563
PAL_LON = -116.8650
PAL_ALT_KM = 1.706
R_EARTH = 6371.0
R_GEO = 42164.0


def parse_possi_time(ut_str, legacy_clock=False):
    """Parse STScI POSS-I UTobservation string (YYYY-MM-DDTHH:cc:00.).

    In STScI's POSS-I E log, the two digits after the first colon encode hundredths
    of an hour (0..99, 36 s per unit), not minutes. Values >= 60 appear on 360/937 rows.
    """
    ut = ut_str.strip()
    m = re.match(r"^(\d{4}-\d{2}-\d{2})T(\d{2}):(\d{2})(?::(\d{2})\.?)?$", ut)
    if not m:
        raise ValueError(f"Unparseable STScI UTobservation field: {ut_str!r}")
    dstr, hh, frac = m.group(1), int(m.group(2)), int(m.group(3))
    if hh > 23 or frac > 99:
        raise ValueError(f"Out-of-range STScI UTobservation field: {ut_str!r}")
    base_dt = datetime.strptime(dstr, "%Y-%m-%d").replace(tzinfo=timezone.utc)
    if legacy_clock:
        # Preserved strictly to reproduce the buggy v1.0.2 baseline
        if frac >= 60:
            hh += frac // 60
            frac = frac % 60
        return base_dt + timedelta(hours=hh, minutes=frac)
    return base_dt + timedelta(hours=hh, seconds=frac * 36)


def sun_unit_vec_eci(jd, precess_j2000=True):
    """Solar unit vector; precessed from mean equinox of date to J2000/ICRS by default."""
    n = jd - 2451545.0
    L = (280.460 + 0.9856474 * n) % 360.0
    g = math.radians((357.528 + 0.9856003 * n) % 360.0)
    lam = math.radians(L + 1.915 * math.sin(g) + 0.020 * math.sin(2.0 * g))
    eps = math.radians(23.439 - 0.0000004 * n)
    v = (math.cos(lam), math.cos(eps) * math.sin(lam), math.sin(eps) * math.sin(lam))
    return precess_date_to_j2000(v, jd) if precess_j2000 else v


def precess_date_to_j2000(vec, jd):
    """IAU 1976 Lieske precession from mean equinox of date to J2000/ICRS."""
    T = (jd - 2451545.0) / 36525.0
    zeta = math.radians((2306.2181 * T + 0.30188 * T * T + 0.017998 * T**3) / 3600.0)
    z = math.radians((2306.2181 * T + 1.09468 * T * T + 0.018203 * T**3) / 3600.0)
    th = math.radians((2004.3109 * T - 0.42665 * T * T - 0.041833 * T**3) / 3600.0)
    cZ, sZ, cz, sz, ct, st = math.cos(zeta), math.sin(zeta), math.cos(z), math.sin(z), math.cos(th), math.sin(th)
    P00, P01, P02 = cZ * ct * cz - sZ * sz, -sZ * ct * cz - cZ * sz, -st * cz
    P10, P11, P12 = cZ * ct * sz + sZ * cz, -sZ * ct * sz + cZ * cz, -st * sz
    P20, P21, P22 = cZ * st, -sZ * st, ct
    x, y, z0 = vec
    return (
        P00 * x + P10 * y + P20 * z0,
        P01 * x + P11 * y + P21 * z0,
        P02 * x + P12 * y + P22 * z0,
    )


def gmst_rad(jd):
    T = (jd - 2451545.0) / 36525.0
    return math.radians(
        (280.46061837 + 360.98564736629 * (jd - 2451545.0) + 0.000387933 * T * T - T**3 / 38710000.0) % 360.0
    )


def pal_pos_eci_km(jd, precess_j2000=True):
    lat = math.radians(PAL_LAT)
    lst = gmst_rad(jd) + math.radians(PAL_LON)
    r = R_EARTH + PAL_ALT_KM
    u = (math.cos(lat) * math.cos(lst), math.cos(lat) * math.sin(lst), math.sin(lat))
    if precess_j2000:
        u = precess_date_to_j2000(u, jd)
    return (r * u[0], r * u[1], r * u[2])


def in_3d_geo_shadow(ra_deg, dec_deg, jd, precess_j2000=False):
    """3D topocentric cylindrical GEO shadow check.
    Default precess_j2000=False preserves exact v1 baseline comparison; pass True for J2000 frame."""
    ra, dec = math.radians(ra_deg), math.radians(dec_deg)
    u = (math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec))
    s = sun_unit_vec_eci(jd, precess_j2000=precess_j2000)
    anti_s = (-s[0], -s[1], -s[2])
    r0 = pal_pos_eci_km(jd, precess_j2000=precess_j2000)
    b = 2.0 * (r0[0] * u[0] + r0[1] * u[1] + r0[2] * u[2])
    c = (r0[0]**2 + r0[1]**2 + r0[2]**2) - R_GEO**2
    t_hit = (-b + math.sqrt(max(0.0, b * b - 4.0 * c))) / 2.0
    p = (r0[0] + t_hit * u[0], r0[1] + t_hit * u[1], r0[2] + t_hit * u[2])
    along = p[0] * anti_s[0] + p[1] * anti_s[1] + p[2] * anti_s[2]
    if along <= 0:
        return False
    perp2 = max(0.0, (p[0]**2 + p[1]**2 + p[2]**2) - along**2)
    return math.sqrt(perp2) < R_EARTH


def parse_plate_list(legacy_clock=False, archived_csv=True):
    raw_txt = os.path.join(BASE, "SurveyPlateList.txt")
    csv_path = os.path.join(BASE, "possi_e_plates.csv")
    rows_iter = []
    if (not archived_csv) and os.path.exists(raw_txt):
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
        raise FileNotFoundError("Neither possi_e_plates.csv nor SurveyPlateList.txt found in data/palomar/")

    plates = []
    for row in rows_iter:
        if row.get("Survey", "") != "POSSI-E":
            continue
        ra = float(row["RightAscension"])
        dec = float(row["Declination"])
        ut = row["UTobservation"].strip()
        dt = parse_possi_time(ut, legacy_clock=legacy_clock)
        jd = dt.timestamp() / 86400.0 + 2440587.5
        plates.append({
            "plateID": row["plateID"],
            "plateLabel": row["plateLabel"],
            "region": row["Region"],
            "ra": ra,
            "dec": dec,
            "ut": ut,
            "date": dt.strftime("%Y-%m-%d"),
            "dt": dt,
            "jd": jd,
            "year": float(row["Epoch"]),
            "grade": row.get("plateGrade", ""),
        })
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
    """Read the explicit NUKE_DATES literal via AST (avoids scraping unrelated dates)."""
    with open(NUKE_SRC) as source:
        for node in ast.parse(source.read()).body:
            if isinstance(node, ast.Assign) and getattr(node.targets[0], "id", None) == "NUKE_DATES":
                return sorted(ast.literal_eval(node.value))
    raise ValueError("NUKE_DATES assignment not found in scripts/01_survey_54_patches.py")


def ang_offset_deg(ra1, dec1, ra2, dec2):
    dra = ra1 - ra2
    if dra > 180:
        dra -= 360
    elif dra < -180:
        dra += 360
    return dra * math.cos(math.radians(dec2)), dec1 - dec2


def plate_matches(ra, dec, plates):
    """Return all approximate +/-3.35 deg plate boxes containing (ra, dec), sorted by center distance."""
    hits = []
    for p in plates:
        if abs(dec - p["dec"]) > 3.6:
            continue
        dx, dy = ang_offset_deg(ra, dec, p["ra"], p["dec"])
        if abs(dx) <= 3.35 and abs(dy) <= 3.35:
            hits.append((math.hypot(dx, dy), p))
    hits.sort(key=lambda x: x[0])
    return hits


def plate_grid(p):
    cosd = max(0.05, math.cos(math.radians(p["dec"])))
    for ix in range(-5, 6):
        for iy in range(-5, 6):
            yield (p["ra"] + (ix * 0.6) / cosd) % 360.0, max(-89.9, min(89.9, p["dec"] + iy * 0.6))


def run_audit(legacy_clock=False, precess_j2000=False, write_json=None):
    plates_all = parse_plate_list(legacy_clock=legacy_clock, archived_csv=True)
    setR = parse_setR()
    d_start = datetime(1949, 11, 19, tzinfo=timezone.utc)
    d_end = datetime(1957, 4, 28, tzinfo=timezone.utc)
    n_cal_days = (d_end - d_start).days + 1

    p_win_all = [p for p in plates_all if d_start <= p["dt"] <= d_end + timedelta(days=1)]
    p_win_north = [p for p in p_win_all if p["dec"] >= -3.5]
    p_north_all = [p for p in plates_all if p["dec"] >= -4.0]

    counts_by_plate = Counter()
    r_assignments = []
    unassigned = 0
    multi_box = 0
    for ra, dec in setR:
        hits = plate_matches(ra, dec, p_north_all)
        if hits:
            if len(hits) > 1:
                multi_box += 1
            best_r, best_p = hits[0]
            counts_by_plate[best_p["plateID"]] += 1
            r_assignments.append((ra, dec, best_p, best_r, len(hits)))
        else:
            unassigned += 1

    populated_plates = [p for p in p_north_all if counts_by_plate[p["plateID"]] > 0]
    empty_north = len(p_north_all) - len(populated_plates)

    # Nuclear schedule check (STScI log dates; see 04_palomar_v2_full_audit.py for calibrated dates)
    nuke_dates = [datetime.strptime(s, "%Y-%m-%d").replace(tzinfo=timezone.utc) for s in load_nuke_dates()]
    nuke_win_days = {(nd + timedelta(days=off)).strftime("%Y-%m-%d") for nd in nuke_dates for off in (-1, 0, 1)}
    cal_days = [(d_start + timedelta(days=i)).strftime("%Y-%m-%d") for i in range(n_cal_days)]
    obs_days_north = {p["date"] for p in p_win_north}
    obs_days_all = {p["date"] for p in p_win_all}
    setR_days = {p["date"] for _, _, p, _, _ in r_assignments if d_start <= p["dt"] <= d_end + timedelta(days=1)}

    def two_by_two(days_list, event_set, cond_set):
        a = sum(1 for d in days_list if d in cond_set and d in event_set)
        b = sum(1 for d in days_list if d in cond_set and d not in event_set)
        c = sum(1 for d in days_list if d not in cond_set and d in event_set)
        dd = sum(1 for d in days_list if d not in cond_set and d not in event_set)
        r1 = a / (a + b) if (a + b) else 0.0
        r0 = c / (c + dd) if (c + dd) else 0.0
        rr = r1 / r0 if r0 else 0.0
        n = a + b + c + dd
        den = math.sqrt((a + b) * (c + dd) * (a + c) * (b + dd)) or 1.0
        z = (a * dd - b * c) * math.sqrt(n) / den
        p2 = math.erfc(abs(z) / math.sqrt(2.0))
        return {"in_events": a, "in_total": a + b, "out_events": c, "out_total": c + dd, "rr": rr, "z": z, "p": p2}

    p_in = [p for p in p_win_north if p["date"] in nuke_win_days]
    p_out = [p for p in p_win_north if p["date"] not in nuke_win_days]
    cnt_in = [counts_by_plate[p["plateID"]] for p in p_in]
    cnt_out = [counts_by_plate[p["plateID"]] for p in p_out]
    m_in, m_out = statistics.mean(cnt_in), statistics.mean(cnt_out)

    # Shadow check on legacy 11x11 grid
    grid_tot = grid_sh = grid_pop_tot = grid_pop_sh = 0
    plates_with_shadow = []
    for p in p_north_all:
        pts = list(plate_grid(p))
        sh_g = sum(1 for gra, gdec in pts if in_3d_geo_shadow(gra, gdec, p["jd"], precess_j2000=precess_j2000))
        grid_tot += len(pts)
        grid_sh += sh_g
        if counts_by_plate[p["plateID"]] > 0:
            grid_pop_tot += len(pts)
            grid_pop_sh += sh_g
        if sh_g > 0:
            plates_with_shadow.append((p, sh_g / len(pts), counts_by_plate[p["plateID"]]))

    obs_by_plate = Counter()
    for ra, dec, p, _, _ in r_assignments:
        if in_3d_geo_shadow(ra, dec, p["jd"], precess_j2000=precess_j2000):
            obs_by_plate[p["plateID"]] += 1

    n_obj_sh = sum(obs_by_plate.values())
    geom_all = grid_sh / grid_tot
    exp_all = geom_all * len(r_assignments)
    geom_pop = grid_pop_sh / grid_pop_tot
    exp_pop = geom_pop * len(r_assignments)

    # Leave-one-out for 08L9
    n_no_08l9 = len(r_assignments) - counts_by_plate["08L9"]
    sh_no_08l9 = n_obj_sh - obs_by_plate["08L9"]
    g_sh_no = grid_sh - sum(1 for gra, gdec in plate_grid(next(p for p in p_north_all if p["plateID"] == "08L9"))
                            if in_3d_geo_shadow(gra, gdec, next(p for p in p_north_all if p["plateID"] == "08L9")["jd"], precess_j2000=precess_j2000))
    exp_no_08l9 = (g_sh_no / (grid_tot - 121)) * n_no_08l9

    all_p_cnts = [counts_by_plate[p["plateID"]] for p in p_north_all]
    fano = statistics.variance(all_p_cnts) / statistics.mean(all_p_cnts)

    out = {
        "clock_mode": "legacy_v1_bug" if legacy_clock else "decimal_hour",
        "precess_j2000": precess_j2000,
        "scope_note": "Set R (N=5,399 vanishing-star subset) is a selection/clustering stress test, NOT a direct replication of the 107,875-object VASCO catalog.",
        "plates_north_total": len(p_north_all),
        "plates_north_populated": len(populated_plates),
        "plates_north_empty": empty_north,
        "sky_coverage_shift_pct": round(100.0 * (geom_pop / geom_all - 1.0), 3),
        "setR_matched": len(r_assignments),
        "setR_unassigned": unassigned,
        "setR_multi_box_ambiguous": multi_box,
        "nuclear_stsci_log": {
            "A1_naive_setR": two_by_two(cal_days, setR_days, nuke_win_days),
            "A2_pure_schedule_north": two_by_two(cal_days, obs_days_north, nuke_win_days),
            "A2b_pure_schedule_all_dec": two_by_two(cal_days, obs_days_all, nuke_win_days),
            "A3_obs_days_only": two_by_two(sorted(obs_days_north), setR_days, nuke_win_days),
            "A4_per_plate": {"in_count": sum(cnt_in), "in_plates": len(cnt_in), "out_count": sum(cnt_out), "out_plates": len(cnt_out), "irr": m_in / m_out},
        },
        "shadow_setR": {
            "shadow_plates_count": len(plates_with_shadow),
            "observed_in_shadow": n_obj_sh,
            "expected_all_645": round(exp_all, 4),
            "rr_all_645": round(n_obj_sh / exp_all, 4),
            "expected_populated_552": round(exp_pop, 4),
            "rr_populated_552": round(n_obj_sh / exp_pop, 4),
            "omit_08L9": {"observed": sh_no_08l9, "expected": round(exp_no_08l9, 4), "rr": round(sh_no_08l9 / exp_no_08l9, 4)},
            "fano_factor": round(fano, 3),
            "shadow_plates": [
                {"plateID": p["plateID"], "region": p["region"], "date": p["date"], "ut": p["ut"], "sh_frac": round(f, 4), "setR_count": c, "obs_in_shadow": obs_by_plate[p["plateID"]]}
                for p, f, c in sorted(plates_with_shadow, key=lambda x: x[1], reverse=True)
            ],
        },
    }
    if write_json:
        with open(write_json, "w") as f:
            json.dump(out, f, indent=2)
    print(f"[Set R Audit | clock={out['clock_mode']} | j2000={precess_j2000}] "
          f"Matched={len(r_assignments)} (multi_box={multi_box}, empty_plates={empty_north}/645) | "
          f"Shadow={n_obj_sh}/{exp_all:.2f} (RR={n_obj_sh/exp_all:.3f}, pop={n_obj_sh/exp_pop:.3f}, omit_08L9={sh_no_08l9/exp_no_08l9:.3f})")
    return out


def main():
    ap = argparse.ArgumentParser(description="Audited Palomar POSS-I Set R & STScI plate-log side audit.")
    ap.add_argument("--legacy-v1-clock", action="store_true", help="Reproduce buggy v1.0.2 minute-carry parser.")
    ap.add_argument("--j2000", action="store_true", help="Precess Meeus solar/observer vectors to J2000.")
    ap.add_argument("--write-json", default=None, help="Optional JSON output path.")
    args = ap.parse_args()
    run_audit(legacy_clock=args.legacy_v1_clock, precess_j2000=args.j2000, write_json=args.write_json)


if __name__ == "__main__":
    main()
