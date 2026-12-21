#!/usr/bin/env python3
"""
01_survey_hdap.py
Surveys Heidelberg Observatory's HDAP archive (lsw.plates on GAVO DC TAP) for:
  1. All pre-Sputnik (pre-1957-10-01) WCS-solved plates with timestamps.
  2. Simultaneous twin-tube (a/b) pairs on Bruce Double Astrograph & Wolf's Doppelastrograph.
  3. Exact 3D topocentric Earth's-shadow (GEO umbra) classification from Heidelberg-Konigstuhl.
  4. Sunlit vs Shadowed twin pairs AND 1945-1957 nuclear-test window plates.
"""

import csv
import io
import json
import math
import os
import urllib.parse
import urllib.request
from collections import Counter, defaultdict

from exposure_overlap import common_shutter

REPO_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT_DIR = os.path.join(REPO_DIR, "data", "hdap")
os.makedirs(OUT_DIR, exist_ok=True)

TAP_URL = "https://dc.g-vo.org/tap/sync"

# Heidelberg-Konigstuhl Observatory (MPC code 024)
OBS_LAT_DEG = 49.3986
OBS_LON_DEG = 8.7208
OBS_ALT_KM = 0.560
R_EARTH_KM = 6371.0
R_GEO_KM = 42164.0


def sun_unit_vec_eci(jd):
    """Low-precision (~0.01 deg) solar unit vector in J2000 equatorial ECI frame."""
    n = jd - 2451545.0
    L = (280.460 + 0.9856474 * n) % 360.0
    g = math.radians((357.528 + 0.9856003 * n) % 360.0)
    lam = math.radians(L + 1.915 * math.sin(g) + 0.020 * math.sin(2.0 * g))
    eps = math.radians(23.439 - 0.0000004 * n)
    return (
        math.cos(lam),
        math.cos(eps) * math.sin(lam),
        math.sin(eps) * math.sin(lam),
    )


def gmst_rad(jd):
    T = (jd - 2451545.0) / 36525.0
    gmst_deg = (
        280.46061837
        + 360.98564736629 * (jd - 2451545.0)
        + 0.000387933 * T * T
        - T * T * T / 38710000.0
    ) % 360.0
    return math.radians(gmst_deg)


def obs_pos_eci_km(jd):
    lat = math.radians(OBS_LAT_DEG)
    lst = gmst_rad(jd) + math.radians(OBS_LON_DEG)
    r = R_EARTH_KM + OBS_ALT_KM
    return (
        r * math.cos(lat) * math.cos(lst),
        r * math.cos(lat) * math.sin(lst),
        r * math.sin(lat),
    )


def geo_shadow_check(ra_deg, dec_deg, jd):
    """Returns (in_3d_umbra, anti_solar_sep_deg, rho_perp_km) at GEO shell."""
    ra = math.radians(ra_deg)
    dec = math.radians(dec_deg)
    u = (math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec))
    s = sun_unit_vec_eci(jd)
    anti_s = (-s[0], -s[1], -s[2])
    dot_as = max(-1.0, min(1.0, u[0] * anti_s[0] + u[1] * anti_s[1] + u[2] * anti_s[2]))
    sep_deg = math.degrees(math.acos(dot_as))

    r0 = obs_pos_eci_km(jd)
    b = 2.0 * (r0[0] * u[0] + r0[1] * u[1] + r0[2] * u[2])
    c = (r0[0] ** 2 + r0[1] ** 2 + r0[2] ** 2) - R_GEO_KM ** 2
    disc = max(0.0, b * b - 4.0 * c)
    t_hit = (-b + math.sqrt(disc)) / 2.0
    p = (r0[0] + t_hit * u[0], r0[1] + t_hit * u[1], r0[2] + t_hit * u[2])

    # Project onto anti-solar axis
    along = p[0] * anti_s[0] + p[1] * anti_s[1] + p[2] * anti_s[2]
    if along <= 0.0:
        return False, sep_deg, 99999.0
    perp2 = max(0.0, (p[0] ** 2 + p[1] ** 2 + p[2] ** 2) - along ** 2)
    rho = math.sqrt(perp2)
    return (rho < R_EARTH_KM), sep_deg, rho


def mjd_to_year(mjd):
    return 1858.87885 + mjd / 365.25


def main():
    raw_csv = os.path.join(OUT_DIR, "hdap_pre1957_raw.csv")
    if os.path.exists(raw_csv) and os.path.getsize(raw_csv) > 10000:
        print(f"Using cached {raw_csv}...")
        with open(raw_csv) as f:
            txt = f.read()
    else:
        query = (
            "SELECT plateid, instid, dateobs, starttime, endtime, exposure, "
            "centeralpha, centerdelta, emulsion, filter, accsize, accref, pixelscale "
            "FROM lsw.plates "
            "WHERE dateobs > 15000 AND dateobs < 36112 "
            "AND wcs_cdmatrix IS NOT NULL "
            "AND centeralpha IS NOT NULL AND centerdelta IS NOT NULL "
            "AND exposure >= 600"
        )
        params = urllib.parse.urlencode({
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "csv",
            "QUERY": query,
        })
        url = f"{TAP_URL}?{params}"
        print("Querying GAVO DC TAP for all pre-1957 WCS-solved Heidelberg plates (exp >= 10m)...")
        req = urllib.request.Request(url, headers={"User-Agent": "HDAP-Replication/1.0"})
        with urllib.request.urlopen(req, timeout=60) as resp:
            txt = resp.read().decode("utf-8", errors="replace")
        with open(raw_csv, "w") as f:
            f.write(txt)

    rows = list(csv.DictReader(io.StringIO(txt)))
    print(f"Retrieved {len(rows)} pre-1957 WCS-solved plates with exposure >= 10 min.")

    by_inst = Counter(r["instId"] for r in rows)
    print("\n=== BY INSTRUMENT (pre-1957, WCS solved, exp >= 10m) ===")
    for k, v in by_inst.most_common():
        print(f"  {v:5d}  {k}")

    # Classify each plate in 3D topocentric Earth's shadow
    classified = []
    shadow_by_inst = Counter()
    sunlit_by_inst = Counter()
    for r in rows:
        try:
            mjd = float(r["dateObs"])
            exp_s = float(r["exposure"])
            ra = float(r["centerAlpha"])
            dec = float(r["centerDelta"])
            accsize = int(float(r["accsize"] or 0))
        except Exception:
            continue
        if exp_s <= 0 or exp_s > 25000:
            continue
        jd_mid = mjd + 2400000.5
        half_d = 0.5 * exp_s / 86400.0
        jds = [jd_mid - half_d, jd_mid, jd_mid + half_d]

        checks = [geo_shadow_check(ra, dec, j) for j in jds]
        all_sh = all(c[0] for c in checks)
        any_sh = any(c[0] for c in checks)
        min_sep = min(c[1] for c in checks)
        max_sep = max(c[1] for c in checks)

        # Galactic latitude check
        ra_r, dec_r = math.radians(ra), math.radians(dec)
        # North Galactic Pole J2000: RA=192.8595, Dec=27.1283
        ngp_ra, ngp_dec = math.radians(192.8595), math.radians(27.1283)
        sin_b = math.sin(dec_r) * math.sin(ngp_dec) + math.cos(dec_r) * math.cos(ngp_dec) * math.cos(ra_r - ngp_ra)
        gal_b = math.degrees(math.asin(max(-1.0, min(1.0, sin_b))))

        status = "IN_SHADOW" if all_sh else ("SUNLIT" if (not any_sh and min_sep > 20.0) else "BOUNDARY")
        rec = {
            "plateid": r["plateID"],
            "inst": r["instId"],
            "mjd": mjd,
            "start_iso": r["startTime"],
            "end_iso": r["endTime"],
            "year": round(mjd_to_year(mjd), 3),
            "exp_min": round(exp_s / 60.0, 1),
            "ra": ra, "dec": dec, "gal_b": round(gal_b, 1),
            "emulsion": r["emulsion"], "filter": r["filter"],
            "accsize_mb": round(accsize / 1e6, 1),
            "accref": r["accref"],
            "pixelscale": r["pixelScale"],
            "status": status,
            "min_sep": round(min_sep, 2),
            "max_sep": round(max_sep, 2),
        }
        classified.append(rec)
        if status == "IN_SHADOW":
            shadow_by_inst[r["instId"]] += 1
        elif status == "SUNLIT":
            sunlit_by_inst[r["instId"]] += 1

    print("\n=== 3D TOPOCENTRIC SHADOW COUNTS BY INSTRUMENT (ALL GALACTIC LATITUDES) ===")
    for inst in by_inst:
        print(f"  IN_SHADOW={shadow_by_inst[inst]:4d}  SUNLIT={sunlit_by_inst[inst]:4d}  | {inst}")

    # Select near-time candidate twins, then require positive common shutter time.
    # The historical plan is retained separately; this change governs new surveys.
    by_inst_recs = defaultdict(list)
    for rec in classified:
        by_inst_recs[rec["inst"]].append(rec)

    twins = []
    for inst, rlist in by_inst_recs.items():
        if "Bruce" not in inst and "Wolf" not in inst:
            continue
        rlist.sort(key=lambda x: x["mjd"])
        used = set()
        for i in range(len(rlist)):
            if i in used:
                continue
            a = rlist[i]
            for j in range(i + 1, len(rlist)):
                b = rlist[j]
                if b["mjd"] - a["mjd"] > 0.02:
                    break
                if j in used or a["plateid"] == b["plateid"]:
                    continue
                # Angular separation
                ddec = abs(a["dec"] - b["dec"])
                dra = abs((a["ra"] - b["ra"] + 180) % 360 - 180) * math.cos(math.radians(a["dec"]))
                if math.hypot(dra, ddec) <= 1.0 and abs(a["exp_min"] - b["exp_min"]) <= 15.0:
                    try:
                        shared_s, _, _ = common_shutter(a, b)
                    except (KeyError, TypeError, ValueError):
                        continue
                    if shared_s <= 0:
                        continue
                    used.add(i)
                    used.add(j)
                    twins.append((a, b))
                    break

    twin_sh = [t for t in twins if t[0]["status"] == "IN_SHADOW" and t[1]["status"] == "IN_SHADOW"]
    twin_su = [t for t in twins if t[0]["status"] == "SUNLIT" and t[1]["status"] == "SUNLIT"]
    twin_sh_hi = [t for t in twin_sh if abs(t[0]["gal_b"]) >= 18.0]
    twin_su_hi = [t for t in twin_su if abs(t[0]["gal_b"]) >= 18.0]

    print(f"\n=== SIMULTANEOUS TWIN-TUBE (a+b) PAIRS (pre-1957, exp >= 10m) ===")
    print(f"  Total twin pairs: {len(twins)}")
    print(f"  IN_SHADOW (all |b|): {len(twin_sh)}   (|b| >= 18 deg: {len(twin_sh_hi)})")
    print(f"  SUNLIT    (all |b|): {len(twin_su)}   (|b| >= 18 deg: {len(twin_su_hi)})")
    if twin_sh:
        exps = [t[0]["exp_min"] for t in twin_sh]
        szs = [t[0]["accsize_mb"] for t in twin_sh]
        yrs = [t[0]["year"] for t in twin_sh]
        print(f"  Shadow twins: years {min(yrs):.0f}-{max(yrs):.0f}, exp {min(exps):.0f}-{max(exps):.0f}m, FITS size {min(szs):.0f}-{max(szs):.0f} MB")
        print("  Sample IN_SHADOW Bruce twins (|b|>=18, exp>=45m):")
        deep_sh = [t for t in twin_sh_hi if "Bruce" in t[0]["inst"] and t[0]["exp_min"] >= 45]
        print(f"    Count of Bruce |b|>=18 exp>=45m IN_SHADOW twins: {len(deep_sh)}")
        for a, b in deep_sh[:8]:
            print(f"    {a['plateid']} + {b['plateid']} | yr={a['year']:.1f} exp={a['exp_min']:.0f}m ra={a['ra']:.2f} dec={a['dec']:.2f} |b|={abs(a['gal_b']):.0f} sep={a['min_sep']:.1f}d sz={a['accsize_mb']:.0f}MB")

    # Also check post-1945 (1945-1957) Walz & Bruce plates
    post45_sh = [r for r in classified if r["year"] >= 1945.0 and r["status"] == "IN_SHADOW"]
    post45_su = [r for r in classified if r["year"] >= 1945.0 and r["status"] == "SUNLIT"]
    print(f"\n=== 1945-1957 SUBSET (Nuclear Era) ===")
    print(f"  IN_SHADOW plates: {len(post45_sh)} | SUNLIT plates: {len(post45_su)}")
    print(f"  1945-1957 Bruce twins: IN_SHADOW={sum(1 for a,b in twin_sh if a['year']>=1945)} | SUNLIT={sum(1 for a,b in twin_su if a['year']>=1945)}")

    # Check Walz 72cm reflector deep shadow vs sunlit
    walz_sh = [r for r in classified if "Walz" in r["inst"] and r["status"] == "IN_SHADOW" and abs(r["gal_b"]) >= 18]
    walz_su = [r for r in classified if "Walz" in r["inst"] and r["status"] == "SUNLIT" and abs(r["gal_b"]) >= 18]
    print(f"\n=== 72cm WALZ REFLECTOR (|b|>=18, pre-1957) ===")
    print(f"  IN_SHADOW: {len(walz_sh)} | SUNLIT: {len(walz_su)}")

    with open(os.path.join(OUT_DIR, "hdap_survey_summary.json"), "w") as f:
        json.dump({
            "n_total": len(classified),
            "twin_sh_hi": [[a, b] for a, b in twin_sh_hi],
            "twin_su_hi": [[a, b] for a, b in twin_su_hi],
            "walz_sh": walz_sh,
            "walz_su": walz_su,
        }, f, indent=2)
    print("\nSaved hdap_survey_summary.json")


if __name__ == "__main__":
    main()
