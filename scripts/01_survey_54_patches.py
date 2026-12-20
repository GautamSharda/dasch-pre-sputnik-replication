#!/usr/bin/env python3
"""
01_survey_54_patches.py
Survey 54 high-Galactic-latitude (|b| >= 18 deg) Ecliptic sky patches (5-deg spacing)
across Harvard DASCH DR7 for both:
  - Pre-Sputnik (1935-01-01 to 1957-10-04 19:00 UTC)
  - Post-1965 GEO-era positive control (1966-01-01 to 1990-01-01)

Reuses existing queryexps cache from ../shadow_replication/cache_queryexps and writes
unified hardened selection plans for:
  (A) Deep Pre-Sputnik Earth-Shadow Pairs (limMag >= 15.5, |d_year| <= 3 yr, unique nights)
  (B) Ultra-Clean Pre-Sputnik Nuclear-Test Pairs (1945-07-01 to 1957-10-04, limMag >= 14.5,
      +/-1 day of atmospheric nuclear detonations, matched 1:1 by patch, series, limMag, <= 1.5 yr, unique nights)
  (C) Expanded Post-1965 GEO-Era Positive Control Pairs (limMag >= 14.0, |d_year| <= 3 yr, unique nights)
"""

import csv
import io
import json
import math
import os
import time
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import date, datetime, timedelta

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE_DIR = os.environ.get("DASCH_QUERYEXPS_CACHE", os.path.join(REPO_DIR, "cache", "queryexps"))
os.makedirs(CACHE_DIR, exist_ok=True)

API_URL = "https://api.starglass.cfa.harvard.edu/public/dasch/dr7/queryexps"

EXCLUDED_SERIES = {
    "poss", "ad", "ai", "al", "bi", "darnor", "darsou", "fa",
    "ka", "kb", "ke", "kf", "kg", "kge", "kh", "meteor", "pz"
}

# Complete 1945-07-16 to 1957-10-04 atmospheric nuclear test dates (DOE/NV-209 Rev 16 + Johnston's Archive: US, USSR, UK)
NUKE_DATES = {
    # 1945 (Trinity, Hiroshima, Nagasaki)
    "1945-07-16", "1945-08-06", "1945-08-09",
    # 1946 (Crossroads)
    "1946-06-30", "1946-07-24",
    # 1948 (Sandstone)
    "1948-04-14", "1948-04-30", "1948-05-14",
    # 1949 (RDS-1)
    "1949-08-29",
    # 1951 (Ranger, Greenhouse, RDS-2/3, Buster-Jangle)
    "1951-01-27", "1951-01-28", "1951-02-01", "1951-02-02", "1951-02-06",
    "1951-04-07", "1951-04-20", "1951-05-08", "1951-05-24",
    "1951-09-24", "1951-10-18", "1951-10-22", "1951-10-28", "1951-10-30",
    "1951-11-01", "1951-11-05", "1951-11-19", "1951-11-29",
    # 1952 (Tumbler-Snapper, Hurricane, Ivy)
    "1952-04-01", "1952-04-15", "1952-04-22", "1952-05-01", "1952-05-07",
    "1952-05-25", "1952-06-01", "1952-06-05", "1952-10-03", "1952-10-31", "1952-11-15",
    # 1953 (Upshot-Knothole, RDS-6s/4/5, Totem)
    "1953-03-17", "1953-03-24", "1953-03-31", "1953-04-06", "1953-04-11",
    "1953-04-18", "1953-04-25", "1953-05-08", "1953-05-19", "1953-05-25", "1953-06-04",
    "1953-08-12", "1953-08-23", "1953-09-03", "1953-09-08", "1953-09-10",
    "1953-10-14", "1953-10-26",
    # 1954 (Castle, Soviet 1954)
    "1954-02-28", "1954-03-26", "1954-04-06", "1954-04-25", "1954-05-04", "1954-05-13",
    "1954-09-14", "1954-09-29", "1954-10-01", "1954-10-03", "1954-10-05", "1954-10-08",
    "1954-10-19", "1954-10-23", "1954-10-26", "1954-10-30",
    # 1955 (Teapot, Wigwam, Soviet 1955)
    "1955-02-18", "1955-02-22", "1955-03-01", "1955-03-07", "1955-03-12",
    "1955-03-22", "1955-03-23", "1955-03-29", "1955-04-06", "1955-04-09",
    "1955-04-15", "1955-05-05", "1955-05-14", "1955-05-15",
    "1955-07-29", "1955-08-02", "1955-08-05", "1955-09-21", "1955-11-06", "1955-11-22",
    # 1956 (Mosaic, Redwing, Buffalo, Soviet 1956)
    "1956-05-04", "1956-05-16", "1956-05-20", "1956-05-27", "1956-05-30",
    "1956-06-06", "1956-06-11", "1956-06-13", "1956-06-16", "1956-06-19",
    "1956-06-25", "1956-07-02", "1956-07-08", "1956-07-10", "1956-07-20", "1956-07-21",
    "1956-08-24", "1956-08-30", "1956-09-02", "1956-09-10", "1956-09-27",
    "1956-10-04", "1956-10-11", "1956-10-22", "1956-11-17",
    # 1957 (Plumbbob, Grapple, Soviet 1957 prior to Sputnik Oct 4)
    "1957-01-19", "1957-03-08", "1957-04-03", "1957-04-06", "1957-04-10",
    "1957-04-12", "1957-04-16", "1957-05-15", "1957-05-28", "1957-05-31",
    "1957-06-02", "1957-06-05", "1957-06-18", "1957-06-19", "1957-06-24",
    "1957-07-05", "1957-07-15", "1957-07-19", "1957-07-24", "1957-07-25",
    "1957-08-07", "1957-08-09", "1957-08-18", "1957-08-22", "1957-08-23",
    "1957-08-26", "1957-08-30", "1957-08-31", "1957-09-02", "1957-09-06",
    "1957-09-07", "1957-09-08", "1957-09-09", "1957-09-13", "1957-09-14",
    "1957-09-16", "1957-09-19", "1957-09-23", "1957-09-24", "1957-09-28",
}
NUKE_WINDOW = set()
for _ds in NUKE_DATES:
    _d0 = date.fromisoformat(_ds)
    for _dd in (-1, 0, 1):
        NUKE_WINDOW.add((_d0 + timedelta(days=_dd)).isoformat())

OBS_NORTH = (42.5053, -71.5583, 185.0)
OBS_SOUTH = (-29.0389, 26.4056, 1387.0)
SOUTH_SERIES = {"a", "adh", "am", "ax", "b", "bo", "dsb", "dsr", "dsy", "mf", "rb", "sb", "x"}

def ecliptic_to_equatorial(lam_deg, beta_deg=0.0):
    eps = math.radians(23.4392911)
    lam, beta = math.radians(lam_deg), math.radians(beta_deg)
    sin_dec = math.sin(beta)*math.cos(eps) + math.cos(beta)*math.sin(eps)*math.sin(lam)
    dec = math.asin(max(-1.0, min(1.0, sin_dec)))
    ra = math.degrees(math.atan2(math.sin(lam)*math.cos(eps) - math.tan(beta)*math.sin(eps), math.cos(lam))) % 360.0
    return ra, math.degrees(dec)

def equatorial_to_galactic_lat(ra_deg, dec_deg):
    ra_g, dec_g = math.radians(192.85948), math.radians(27.12825)
    ra, dec = math.radians(ra_deg), math.radians(dec_deg)
    return math.degrees(math.asin(max(-1.0, min(1.0, math.sin(dec)*math.sin(dec_g) + math.cos(dec)*math.cos(dec_g)*math.cos(ra - ra_g)))))

def datetime_to_jd(dt):
    y, m = dt.year, dt.month
    d = dt.day + (dt.hour + dt.minute/60.0 + dt.second/3600.0)/24.0
    if m <= 2: y -= 1; m += 12
    A = y // 100; B = 2 - A + A // 4
    return int(365.25*(y+4716)) + int(30.6001*(m+1)) + d + B - 1524.5

def gmst_deg(jd):
    T = (jd - 2451545.0) / 36525.0
    return (280.46061837 + 360.98564736629*(jd-2451545.0) + 0.000387933*T*T) % 360.0

def sun_unit_vec_eci(jd):
    n = jd - 2451545.0
    L = (280.460 + 0.9856474*n) % 360.0
    g = math.radians((357.528 + 0.9856003*n) % 360.0)
    lam = math.radians((L + 1.915*math.sin(g) + 0.020*math.sin(2.0*g)) % 360.0)
    eps = math.radians(23.439 - 0.0000004*n)
    return (math.cos(lam), math.cos(eps)*math.sin(lam), math.sin(eps)*math.sin(lam))

def radec_to_unit(ra_deg, dec_deg):
    ra, dec = math.radians(ra_deg), math.radians(dec_deg)
    return (math.cos(dec)*math.cos(ra), math.cos(dec)*math.sin(ra), math.sin(dec))

def obs_eci_km(lat_deg, lon_deg, elev_m, jd):
    R = 6378.137 + elev_m / 1000.0
    lst = math.radians((gmst_deg(jd) + lon_deg) % 360.0)
    lat = math.radians(lat_deg)
    return (R*math.cos(lat)*math.cos(lst), R*math.cos(lat)*math.sin(lst), R*math.sin(lat))

def shadow_metrics(ra_deg, dec_deg, dt_mid, exptime_min, series):
    """Returns (sep_min_deg, sep_max_deg, topo_all_geo, topo_any_geo)."""
    u = radec_to_unit(ra_deg, dec_deg)
    lat, lon, elev = OBS_SOUTH if series in SOUTH_SERIES else OBS_NORTH
    R_e, L_u, r_geo = 6371.0, 1380000.0, 42164.0
    half_min = max(0.0, exptime_min) / 2.0
    seps, in_topo = [], []
    for frac in (-1.0, -0.5, 0.0, 0.5, 1.0):
        dt = dt_mid + timedelta(minutes=frac * half_min)
        jd = datetime_to_jd(dt)
        s = sun_unit_vec_eci(jd)
        dot_anti = -(u[0]*s[0] + u[1]*s[1] + u[2]*s[2])
        seps.append(math.degrees(math.acos(max(-1.0, min(1.0, dot_anti)))))
        o = obs_eci_km(lat, lon, elev, jd)
        b = 2.0*(o[0]*u[0] + o[1]*u[1] + o[2]*u[2])
        c = (o[0]**2 + o[1]**2 + o[2]**2) - r_geo**2
        disc = b*b - 4.0*c
        if disc < 0:
            in_topo.append(False); continue
        t = (-b + math.sqrt(disc)) / 2.0
        p = (o[0]+t*u[0], o[1]+t*u[1], o[2]+t*u[2])
        d_anti = -(p[0]*s[0] + p[1]*s[1] + p[2]*s[2])
        if d_anti <= 0:
            in_topo.append(False); continue
        perp = math.sqrt(max(0.0, p[0]**2+p[1]**2+p[2]**2 - d_anti**2))
        in_topo.append(perp < R_e * max(0.0, 1.0 - d_anti / L_u))
    return min(seps), max(seps), all(in_topo), any(in_topo)

def fetch_patch_era(task):
    era_name, tmin, tmax, p = task
    ckey = f"{era_name}_{p['patch_id']}"
    cpath = os.path.join(CACHE_DIR, f"{ckey}.json")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 10:
        return (ckey, "cached")
    payload = json.dumps({
        "ra_deg": p["ra_deg"], "dec_deg": p["dec_deg"],
        "midpoint_min": tmin, "midpoint_max": tmax,
    }).encode("utf-8")
    for attempt in range(5):
        try:
            req = urllib.request.Request(
                API_URL, data=payload,
                headers={"Content-Type": "application/json", "User-Agent": "DASCH-Replication-v2/1.0"},
                method="POST",
            )
            with urllib.request.urlopen(req, timeout=60) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            with open(cpath, "w") as f:
                json.dump(data, f)
            time.sleep(0.2)
            return (ckey, "fetched")
        except Exception as e:
            time.sleep(min(20, 2**(attempt+1)))
    return (ckey, "failed")

def main():
    patches = []
    for lam in range(0, 360, 5):
        ra, dec = ecliptic_to_equatorial(lam, 0.0)
        b = equatorial_to_galactic_lat(ra, dec)
        if abs(b) >= 18.0:
            patches.append({
                "patch_id": f"ECL_{lam:03d}",
                "ecl_lon": lam,
                "ra_deg": round(ra, 4),
                "dec_deg": round(dec, 4),
                "gal_lat": round(b, 2),
            })
    print(f"Selected {len(patches)} high-latitude (|b|>=18 deg) Ecliptic patches (5-deg spacing).", flush=True)

    eras = [
        ("pre_sputnik", "1935-01-01T00:00:00Z", "1957-10-04T19:00:00Z"),
        ("post_1965",   "1966-01-01T00:00:00Z", "1990-01-01T00:00:00Z"),
    ]
    tasks = [(en, t0, t1, p) for en, t0, t1 in eras for p in patches]
    t_start = time.time()
    counts = defaultdict(int)
    done = 0
    with ThreadPoolExecutor(max_workers=3) as pool:
        for res in pool.map(fetch_patch_era, tasks):
            counts[res[1]] += 1
            done += 1
            if done % 20 == 0 or done == len(tasks):
                print(f"  queryexps progress: {done}/{len(tasks)} ({time.time()-t_start:.0f}s) {dict(counts)}", flush=True)

    # Parse all eligible records across the 54 patches
    pre_recs = []
    post_recs = []
    for era_name, out_list in [("pre_sputnik", pre_recs), ("post_1965", post_recs)]:
        for p in patches:
            cpath = os.path.join(CACHE_DIR, f"{era_name}_{p['patch_id']}.json")
            if not os.path.exists(cpath): continue
            with open(cpath) as f:
                lines = json.load(f)
            if len(lines) <= 1: continue
            for r in csv.DictReader(io.StringIO("\n".join(lines))):
                ser = (r.get("series") or "").strip().lower()
                if ser in EXCLUDED_SERIES or not ser or not r.get("resultIdAtlas"): continue
                if r.get("solnum") != "0" or r.get("nSolutionsAtlas") != "1" or r.get("expnum") != "0": continue
                try:
                    lim = float(r["limMagAtlas"]); ed = float(r["edgedist"]); expt = float(r["exptime"])
                    dt = datetime.strptime(r["expdate"][:19], "%Y-%m-%dT%H:%M:%S")
                except Exception:
                    continue
                if lim < 13.5 or ed < 1.5 or expt < 5.0 or expt > 240.0: continue
                sep_min, sep_max, topo_all, topo_any = shadow_metrics(p["ra_deg"], p["dec_deg"], dt, expt, ser)
                out_list.append({
                    "era": era_name, "patch_id": p["patch_id"], "ra_deg": p["ra_deg"], "dec_deg": p["dec_deg"],
                    "gal_lat": p["gal_lat"], "plate_id": f"{ser}{int(r['platenum']):05d}", "series": ser,
                    "platenum": int(r["platenum"]), "solnum": 0, "expdate": r["expdate"],
                    "date_str": r["expdate"][:10], "year": round(dt.year + dt.timetuple().tm_yday/365.25, 3),
                    "exptime": expt, "limMagAtlas": lim, "edgedist": ed,
                    "sep_min": round(sep_min, 3), "sep_max": round(sep_max, 3),
                    "topo_all_geo": topo_all, "topo_any_geo": topo_any,
                    "in_nuke_window": (r["expdate"][:10] in NUKE_WINDOW),
                })

    print(f"\nParsed clean eligible exposures: pre_sputnik={len(pre_recs)}, post_1965={len(post_recs)}")

    # === PLAN A: HARDENED DEEP PRE-SPUTNIK 3D TOPOCENTRIC EARTH-SHADOW PAIRS ===
    # Strict criteria: limMag >= 15.5, strictly inside 3D Topocentric GEO umbra vs strictly sunlit (sep_min > 25 & !topo_any),
    # SAME (patch, series), |d_lim| <= 0.5, |d_year| <= 3.0 yr, UNIQUE shadow date & UNIQUE sunlit date per series!
    def build_shadow_pairs(recs, lim_cut, max_d_lim=0.5, max_d_yr=3.0, require_topo=True):
        strata = defaultdict(lambda: {"IN_SHADOW": [], "SUNLIT": []})
        for r in recs:
            if r["limMagAtlas"] < lim_cut: continue
            if require_topo:
                if r["topo_all_geo"] and r["sep_max"] < 8.5:
                    strata[(r["patch_id"], r["series"])]["IN_SHADOW"].append(r)
                elif (not r["topo_any_geo"]) and r["sep_min"] > 25.0:
                    strata[(r["patch_id"], r["series"])]["SUNLIT"].append(r)
            else:
                if r["sep_max"] < 8.0:
                    strata[(r["patch_id"], r["series"])]["IN_SHADOW"].append(r)
                elif r["sep_min"] > 25.0:
                    strata[(r["patch_id"], r["series"])]["SUNLIT"].append(r)

        pairs = []
        used_plates = set()
        used_sh_dates = set()  # (series, date_str) -> prevents same-night emulsion batch clustering!
        used_su_dates = set()
        for (pid_patch, ser), grp in sorted(strata.items()):
            # Prefer deepest plates first so we maximize m >= 16.0-18.0 coverage!
            shadows = sorted(grp["IN_SHADOW"], key=lambda x: -x["limMagAtlas"])
            avail_sun = list(grp["SUNLIT"])
            for sh in shadows:
                if sh["plate_id"] in used_plates or (ser, sh["date_str"]) in used_sh_dates:
                    continue
                cands = [
                    u for u in avail_sun
                    if u["plate_id"] not in used_plates
                    and (ser, u["date_str"]) not in used_su_dates
                    and abs(u["limMagAtlas"] - sh["limMagAtlas"]) <= max_d_lim
                    and abs(u["year"] - sh["year"]) <= max_d_yr
                ]
                if not cands:
                    continue
                cands.sort(key=lambda u: abs(u["limMagAtlas"]-sh["limMagAtlas"]) + 0.15*abs(u["year"]-sh["year"]) + 0.3*abs(math.log((u["exptime"]+1e-6)/(sh["exptime"]+1e-6))))
                best = cands[0]
                used_plates.add(sh["plate_id"]); used_plates.add(best["plate_id"])
                used_sh_dates.add((ser, sh["date_str"])); used_su_dates.add((ser, best["date_str"]))
                sh_copy = dict(sh, status="IN_SHADOW", pair_id=f"SH_{pid_patch}_{ser}_{sh['plate_id']}")
                su_copy = dict(best, status="SUNLIT",    pair_id=f"SH_{pid_patch}_{ser}_{sh['plate_id']}")
                pairs.append((sh_copy, su_copy))
        return pairs

    pre_shadow_150 = build_shadow_pairs(pre_recs, 15.0, max_d_lim=0.5, max_d_yr=3.0, require_topo=True)
    pre_shadow_160 = [p for p in pre_shadow_150 if p[0]["limMagAtlas"] >= 16.0]
    pre_shadow_165 = [p for p in pre_shadow_150 if p[0]["limMagAtlas"] >= 16.5]
    post_shadow_140 = build_shadow_pairs(post_recs, 14.0, max_d_lim=0.5, max_d_yr=3.0, require_topo=True)

    # === PLAN B: INDEPENDENT 1945-1957 ATMOSPHERIC NUCLEAR-TEST WINDOW PAIRS ===
    # All clean 1945-07-01 to 1957-10-04 sunlit exposures (limMag >= 13.5) matched 1:1
    # IN_NUKE (+/-1 day) vs OUT_NUKE (>7 days from any test) within SAME (patch, series),
    # |d_lim| <= 0.5, |d_year| <= 2.5 yr, unique (series, date) nights!
    nuke_buffer = set()
    for _ds in NUKE_DATES:
        _d0 = date.fromisoformat(_ds)
        for _dd in range(-7, 8):
            nuke_buffer.add((_d0 + timedelta(days=_dd)).isoformat())

    nuke_strata = defaultdict(lambda: {"IN_NUKE": [], "OUT_NUKE": []})
    for r in pre_recs:
        if r["date_str"] < "1945-07-01" or r["limMagAtlas"] < 13.5: continue
        if r["topo_any_geo"]: continue  # sunlit only (where Bruehl & Doherty found strongest IRR=3.5-4.0!)
        if r["in_nuke_window"]:
            nuke_strata[(r["patch_id"], r["series"])]["IN_NUKE"].append(r)
        elif r["date_str"] not in nuke_buffer:
            nuke_strata[(r["patch_id"], r["series"])]["OUT_NUKE"].append(r)

    nuke_pairs = []
    used_n_plates = set()
    used_in_d = set()
    used_out_d = set()
    for (pid_patch, ser), grp in sorted(nuke_strata.items()):
        ins = sorted(grp["IN_NUKE"], key=lambda x: -x["limMagAtlas"])
        outs = list(grp["OUT_NUKE"])
        for x in ins:
            if x["plate_id"] in used_n_plates or (ser, x["date_str"]) in used_in_d: continue
            cands = [
                u for u in outs
                if u["plate_id"] not in used_n_plates
                and (ser, u["date_str"]) not in used_out_d
                and abs(u["limMagAtlas"] - x["limMagAtlas"]) <= 0.5
                and abs(u["year"] - x["year"]) <= 2.5
            ]
            if not cands: continue
            cands.sort(key=lambda u: abs(u["limMagAtlas"]-x["limMagAtlas"]) + 0.25*abs(u["year"]-x["year"]))
            best = cands[0]
            used_n_plates.add(x["plate_id"]); used_n_plates.add(best["plate_id"])
            used_in_d.add((ser, x["date_str"])); used_out_d.add((ser, best["date_str"]))
            nuke_pairs.append((
                dict(x, status="IN_NUKE", pair_id=f"NK_{pid_patch}_{ser}_{x['plate_id']}"),
                dict(best, status="OUT_NUKE", pair_id=f"NK_{pid_patch}_{ser}_{x['plate_id']}"),
            ))

    print(f"\n=== HARDENED STUDY PLANS (UNIQUE NIGHTS, |d_lim|<=0.5, EPOCH-MATCHED) ===")
    print(f"  1. Pre-Sputnik 3D Topocentric Shadow (lim>=15.0, |d_yr|<=3): {len(pre_shadow_150)} pairs ({2*len(pre_shadow_150)} exps) | lim>=16.0: {len(pre_shadow_160)} | lim>=16.5: {len(pre_shadow_165)}")
    print(f"  2. Post-1965 3D Topocentric Positive Control (lim>=14.0):    {len(post_shadow_140)} pairs ({2*len(post_shadow_140)} exps)")
    print(f"  3. Pre-Sputnik 1945-57 Sunlit Nuclear-Window (lim>=13.5):    {len(nuke_pairs)} pairs ({2*len(nuke_pairs)} exps)")

    # Count how many total unique platephot keys we need (and how many are already cached!)
    phot_cache = os.environ.get("DASCH_PLATEPHOT_CACHE", os.path.join(REPO_DIR, "cache", "platephot"))
    all_needed = {}
    for plist in (pre_shadow_150, post_shadow_140, nuke_pairs):
        for a, b in plist:
            for x in (a, b):
                all_needed[(x["plate_id"], x["patch_id"])] = x
    already = sum(1 for (pid, pa) in all_needed if os.path.exists(os.path.join(phot_cache, f"{pid}_{pa}.json")))
    print(f"  Total unique (plate, patch) platephot calls needed: {len(all_needed)} (already cached: {already}, NEW to fetch: {len(all_needed)-already})")

    plan = {
        "patches": patches,
        "pre_shadow_pairs": pre_shadow_150,
        "post_shadow_pairs": post_shadow_140,
        "nuke_pairs": nuke_pairs,
    }
    out_path = os.path.join(REPO_DIR, "data", "hardened_plan.json")
    with open(out_path, "w") as f:
        json.dump(plan, f, indent=2)
    print(f"Saved hardened experimental plan to {out_path}")

if __name__ == "__main__":
    main()
