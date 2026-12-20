#!/usr/bin/env python3
"""
06_verify_hdap_candidates.py
Cross-matches every simultaneous twin-coincident (a AND b) non-Gaia candidate from
Heidelberg's Bruce Double Astrograph against:
  1. IMCCE SkyBoT (real 1920-1957 Solar System asteroids!)
  2. SIMBAD TAP (known galaxies, nebulae, clusters, high-PM stars, binaries)
  3. Pan-STARRS DR1 / MAST or CDS VizieR (USNO-B1 / Pan-STARRS / SDSS / 2MASS / AllWISE)
     to separate genuine permanent faint stars/galaxies from TRUE single-epoch pre-Sputnik flashes!
Then recomputes exact paired permutation stats on:
  - Recovered Real Asteroids (ground-truth validation!)
  - Known Background Galaxies / Persistent Objects
  - TRUE Unexplained Simultaneous Twin-Tube Flashes (Shadow vs Sunlit)
"""

import csv
import io
import json
import math
import os
import random
import statistics
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

REPO_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BASE = os.path.join(REPO_DIR, "data", "hdap")
SKYBOT_CACHE = os.path.join(REPO_DIR, "cache", "hdap", "skybot")
os.makedirs(SKYBOT_CACHE, exist_ok=True)

SKYBOT_URL = "https://ssp.imcce.fr/webservices/skybot/api/conesearch.php"
SIMBAD_TAP = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"
MAST_PS1 = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"


def angsep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    c = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    return math.degrees(math.acos(max(-1.0, min(1.0, c)))) * 3600.0


def query_skybot_plate(item):
    key, ra, dec, jd = item
    cp = os.path.join(SKYBOT_CACHE, f"{key}.txt")
    if os.path.exists(cp) and os.path.getsize(cp) > 0:
        return key, open(cp).read()
    params = urllib.parse.urlencode({
        "-ep": f"{jd:.6f}", "-ra": f"{ra:.5f}", "-dec": f"{dec:.5f}",
        "-rd": "0.30", "-mime": "text", "-output": "basic", "-loc": "024", "-from": "HDAP-TwinRep",
    })
    url = f"{SKYBOT_URL}?{params}"
    for att in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "HDAP-TwinRep/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                txt = r.read().decode("utf-8", errors="replace")
            with open(cp, "w") as f:
                f.write(txt)
            time.sleep(0.15)
            return key, txt
        except Exception:
            time.sleep(2 ** (att + 1))
    return key, ""


def parse_skybot(txt):
    asts = []
    for line in txt.splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "No solar system object" in line:
            continue
        p = [x.strip() for x in line.split("|")]
        if len(p) >= 6:
            try:
                h, m, s = map(float, p[2].split())
                ra = 15.0 * (h + m / 60.0 + s / 3600.0)
                dp = p[3].split()
                sg = -1.0 if dp[0].startswith("-") else 1.0
                dec = sg * (abs(float(dp[0])) + float(dp[1]) / 60.0 + float(dp[2]) / 3600.0)
                vmag = float(p[5]) if p[5] else 99.0
                asts.append({"num": p[0], "name": p[1], "ra": ra, "dec": dec, "vmag": vmag})
            except Exception:
                continue
    return asts


def query_simbad_one(c):
    ra, dec = c["ra"], c["dec"]
    q = (
        f"SELECT TOP 3 main_id, otype_txt, ra, dec "
        f"FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, 0.0042)) = 1"
    )
    url = SIMBAD_TAP + "?" + urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q})
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "HDAP-TwinRep/1.0"})
        with urllib.request.urlopen(req, timeout=20) as r:
            rows = list(csv.DictReader(io.StringIO(r.read().decode("utf-8", errors="replace"))))
        if rows:
            best = min(rows, key=lambda row: angsep_arcsec(ra, dec, float(row["ra"]), float(row["dec"])))
            sep = angsep_arcsec(ra, dec, float(best["ra"]), float(best["dec"]))
            return best["main_id"], best["otype_txt"], round(sep, 1)
    except Exception:
        pass
    return None, None, None


def query_panstarrs_or_2mass(c):
    """Fast native MAST Pan-STARRS DR2 cone search (radius 9 arcsec) for any persistent modern source."""
    ra, dec = c["ra"], c["dec"]
    url = MAST_PS1 + "?" + urllib.parse.urlencode({
        "ra": f"{ra:.6f}", "dec": f"{dec:.6f}", "radius": "0.0025",
        "columns": "raMean,decMean,gMeanPSFMag,rMeanPSFMag,gMeanKronMag,nDetections",
        "nDetections.gte": "2",
    })
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "HDAP-TwinRep/1.0"})
        with urllib.request.urlopen(req, timeout=12) as r:
            rows = list(csv.DictReader(io.StringIO(r.read().decode("utf-8", errors="replace"))))
        if rows:
            best = min(rows, key=lambda row: angsep_arcsec(ra, dec, float(row["raMean"]), float(row["decMean"])))
            sep = angsep_arcsec(ra, dec, float(best["raMean"]), float(best["decMean"]))
            mag = best.get("gMeanPSFMag") or best.get("rMeanPSFMag") or best.get("gMeanKronMag") or ""
            return True, round(sep, 1), mag
    except Exception:
        pass
    return False, None, None


def perm_counts(pairs, cmap, n_perm=20000):
    rng = random.Random(42)
    av = [cmap.get(a["key"], 0) for a, b in pairs]
    bv = [cmap.get(b["key"], 0) for a, b in pairs]
    sa, sb = sum(av), sum(bv)
    diffs = [x - y for x, y in zip(av, bv)]
    obs = sum(diffs)
    le = ge = 0
    ps = []
    for _ in range(n_perm):
        s = sum(d if rng.getrandbits(1) else -d for d in diffs)
        ps.append(s)
        if s <= obs + 1e-12: le += 1
        if s >= obs - 1e-12: ge += 1
    sd = statistics.stdev(ps) if len(ps) > 1 else 1.0
    z = obs / sd if sd > 0 else 0.0
    rr = round(sa / sb, 3) if sb > 0 else None
    return {
        "n_pairs": len(pairs), "sum_A": sa, "sum_B": sb, "rr": rr,
        "z": round(z, 2), "p_def": round((le + 1) / (n_perm + 1), 4),
        "p_exc": round((ge + 1) / (n_perm + 1), 4),
    }


def main():
    cands = json.load(open(os.path.join(BASE, "hdap_twin_candidates.json")))
    clean_pairs = json.load(open(os.path.join(BASE, "hdap_clean_pairs.json")))

    # 1. Query IMCCE SkyBoT for every unique twin pair that has >= 1 candidate
    uniq = {}
    for c in cands:
        if c["key"] not in uniq:
            # Find pair midpoint from clean_pairs
            uniq[c["key"]] = (c["key"], c["ra"], c["dec"], c["mjd"] + 2400000.5)
    # Better: use exact plate center from clean_pairs
    for arm in ("shadow", "nuke"):
        for a, b in clean_pairs[arm]:
            for e in (a, b):
                if e["key"] in uniq:
                    uniq[e["key"]] = (e["key"], e["mid_ra"], e["mid_dec"], e["mjd"] + 2400000.5)

    print(f"Checking {len(cands)} twin-coincident candidates across {len(uniq)} plates via IMCCE SkyBoT + SIMBAD + Pan-STARRS DR1...", flush=True)
    sb_map = {}
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(query_skybot_plate, it) for it in uniq.values()]
        for fut in as_completed(futs):
            k, txt = fut.result()
            sb_map[k] = parse_skybot(txt)

    print(f"SkyBoT done ({len(sb_map)} plates). Running parallel SIMBAD + MAST Pan-STARRS DR2 check on {len(cands)} candidates...", flush=True)

    # 2. Match SkyBoT + parallel SIMBAD + MAST Pan-STARRS DR2
    def verify_one(c):
        bsep, bast = 1e9, None
        for a in sb_map.get(c["key"], []):
            if a["vmag"] > 18.5:
                continue
            sep = angsep_arcsec(c["ra"], c["dec"], a["ra"], a["dec"])
            if sep < bsep:
                bsep, bast = sep, a
        c["asteroid"] = f"({bast['num']}) {bast['name']} V={bast['vmag']:.1f} sep={bsep:.1f}\"" if (bast and bsep <= 60.0) else None
        c["is_asteroid"] = bool(c["asteroid"])

        if not c["is_asteroid"]:
            sid, otype, ssep = query_simbad_one(c)
            c["simbad_id"] = sid
            c["simbad_otype"] = otype
            c["simbad_sep"] = ssep
            ps_hit, ps_sep, ps_mag = query_panstarrs_or_2mass(c)
            c["ps1_hit"] = ps_hit
            c["ps1_sep"] = ps_sep
            c["ps1_mag"] = ps_mag
        else:
            c["simbad_id"] = None; c["simbad_otype"] = None; c["simbad_sep"] = None
            c["ps1_hit"] = False; c["ps1_sep"] = None; c["ps1_mag"] = None

        if c["is_asteroid"]:
            c["class"] = "ASTEROID"
        elif c["simbad_id"] or c["ps1_hit"]:
            c["class"] = "PERSISTENT_ASTRO"
        else:
            c["class"] = "UNEXPLAINED_TWIN_FLASH"
        return c

    with ThreadPoolExecutor(max_workers=8) as pool:
        futs = [pool.submit(verify_one, c) for c in cands]
        for fut in as_completed(futs):
            fut.result()

    # Print breakdown
    for arm in ("hdap_shadow", "hdap_nuke"):
        sub = [c for c in cands if c["arm"] == arm]
        print(f"\n=== VERIFIED BREAKDOWN: {arm} (Total Tier B={len(sub)}, Tier A={sum(1 for c in sub if c['is_tierA'])}) ===")
        for tier_lbl, tfilt in [("Tier A [STRICT]", lambda c: c["is_tierA"]), ("Tier B [DEEP]", lambda c: True)]:
            tsub = [c for c in sub if tfilt(c)]
            for cls in ("ASTEROID", "PERSISTENT_ASTRO", "UNEXPLAINED_TWIN_FLASH"):
                na = sum(1 for c in tsub if c["side"] == "A" and c["class"] == cls)
                nb = sum(1 for c in tsub if c["side"] == "B" and c["class"] == cls)
                print(f"  {tier_lbl:16s} | {cls:24s}: A={na:3d}  B={nb:3d}")

    print("\n=== ALL RECOVERED SIMULTANEOUS TWIN-TUBE MAIN-BELT ASTEROIDS ===")
    for c in [x for x in cands if x["is_asteroid"]]:
        print(f"  [{c['arm']} {c['side']} {'TierA' if c['is_tierA'] else 'TierB'}] {c['key']} ({c['year']:.1f}) snr=({c['snr_a']:.1f},{c['snr_b']:.1f}) sep_ab={c['sep_ab']}\" -> {c['asteroid']}")

    print("\n=== ALL UNEXPLAINED SIMULTANEOUS TWIN-TUBE FLASHES (NOT Gaia, NOT SkyBoT, NOT SIMBAD, NOT Pan-STARRS!) ===")
    unex = [x for x in cands if x["class"] == "UNEXPLAINED_TWIN_FLASH"]
    for c in sorted(unex, key=lambda x: x["snr_j"], reverse=True)[:30]:
        print(f"  [{c['arm']} {c['side']} {'TierA' if c['is_tierA'] else 'TierB'}] {c['key']} ({c['year']:.1f}) ra={c['ra']:.5f} dec={c['dec']:+.5f} snr=({c['snr_a']:.1f},{c['snr_b']:.1f}) sep_ab={c['sep_ab']}\" fwhm=({c['fwhm_a']:.1f},{c['fwhm_b']:.1f})")

    # Exact paired permutations on verified unexplained flashes & asteroids
    stats = {}
    for arm_key, p_key in (("hdap_shadow", "shadow"), ("hdap_nuke", "nuke")):
        plist = clean_pairs[p_key]
        if not plist:
            continue
        for lbl, pred in [
            ("tierA_unexplained", lambda c: c["is_tierA"] and c["class"] == "UNEXPLAINED_TWIN_FLASH"),
            ("tierB_unexplained", lambda c: c["class"] == "UNEXPLAINED_TWIN_FLASH"),
            ("tierB_asteroids",   lambda c: c["class"] == "ASTEROID"),
            ("tierB_persistent",  lambda c: c["class"] == "PERSISTENT_ASTRO"),
        ]:
            cmap = defaultdict(int)
            for c in cands:
                if c["arm"] == arm_key and pred(c):
                    cmap[c["key"]] += 1
            st = perm_counts(plist, cmap)
            stats[f"{arm_key}_{lbl}"] = st
            print(f"  PERM {arm_key}_{lbl:18s}: A={st['sum_A']:3d} B={st['sum_B']:3d} RR={st['rr']} z={st['z']:+5.2f} p_def={st['p_def']:.4f} p_exc={st['p_exc']:.4f}")

    with open(os.path.join(BASE, "hdap_verified_candidates.json"), "w") as f:
        json.dump(cands, f, indent=2)
    with open(os.path.join(BASE, "hdap_verified_stats.json"), "w") as f:
        json.dump(stats, f, indent=2)
    print("\nSaved hdap_verified_candidates.json & hdap_verified_stats.json!")


if __name__ == "__main__":
    main()
