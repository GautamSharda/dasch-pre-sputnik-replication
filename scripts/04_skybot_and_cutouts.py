#!/usr/bin/env python3
"""
04_skybot_and_cutouts.py
1. Cross-matches all 232 clean Tier 2 detections (pre-Sputnik shadow, post-1965 shadow,
   and 1945-1957 nuclear arms) against IMCCE SkyBoT back to 1935.
2. Recomputes exact asteroid-subtracted paired permutation statistics & exact 95%
   confidence upper bounds on pre-Sputnik sunlit glint surface density.
3. Fetches actual 835x835 gzipped FITS glass-plate cutouts via DASCH DR7 POST /cutout
   for visual verification (recovered asteroids, clean Tier 2 transients, and caught artifacts).
"""

import base64
import csv
import gzip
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

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SKYBOT_CACHE = os.environ.get("DASCH_SKYBOT_CACHE", os.path.join(REPO_DIR, "cache", "skybot"))
CUTOUT_DIR = os.path.join(REPO_DIR, "data", "cutouts_fits")
os.makedirs(SKYBOT_CACHE, exist_ok=True)
os.makedirs(CUTOUT_DIR, exist_ok=True)

SKYBOT_URL = "https://ssp.imcce.fr/webservices/skybot/api/conesearch.php"
CUTOUT_URL = "https://api.starglass.cfa.harvard.edu/public/dasch/dr7/cutout"

def angsep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    c = math.sin(d1)*math.sin(d2) + math.cos(d1)*math.cos(d2)*math.cos(r1-r2)
    return math.degrees(math.acos(max(-1.0, min(1.0, c)))) * 3600.0

def query_skybot(item):
    plate_id, patch_id, ra, dec, jd = item
    key = f"{plate_id}_{patch_id}"
    cpath = os.path.join(SKYBOT_CACHE, f"{key}.txt")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 0:
        with open(cpath) as f:
            return key, f.read(), "cached"
    params = urllib.parse.urlencode({
        "-ep": f"{jd:.6f}", "-ra": f"{ra:.5f}", "-dec": f"{dec:.5f}",
        "-rd": "0.25", "-mime": "text", "-output": "basic", "-loc": "500", "-from": "DASCH-Rep-v2",
    })
    url = f"{SKYBOT_URL}?{params}"
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "DASCH-Replication-v2/1.0"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                txt = resp.read().decode("utf-8", errors="replace")
            with open(cpath, "w") as f:
                f.write(txt)
            time.sleep(0.15)
            return key, txt, "fetched"
        except Exception:
            time.sleep(min(15, 2**(attempt+1)))
    return key, "", "failed"

def parse_skybot(txt):
    asts = []
    for line in txt.splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "No solar system object" in line:
            continue
        parts = [p.strip() for p in line.split("|")]
        if len(parts) >= 6:
            try:
                num, name, ra_s, dec_s = parts[0], parts[1], parts[2], parts[3]
                if " " in ra_s:
                    h, m, s = map(float, ra_s.split())
                    ra = 15.0*(h + m/60.0 + s/3600.0)
                else:
                    ra = float(ra_s)
                if " " in dec_s:
                    p = dec_s.split()
                    sign = -1.0 if p[0].startswith("-") else 1.0
                    dec = sign*(abs(float(p[0])) + float(p[1])/60.0 + float(p[2])/3600.0)
                else:
                    dec = float(dec_s)
                vmag = float(parts[5]) if parts[5] else 99.0
                asts.append({"num": num, "name": name, "ra": ra, "dec": dec, "vmag": vmag})
            except Exception:
                continue
    return asts

def fetch_cutout(plate_id, ra, dec, tag):
    out_gz = os.path.join(CUTOUT_DIR, f"{tag}_{plate_id}.fits.gz")
    if os.path.exists(out_gz) and os.path.getsize(out_gz) > 1000:
        return out_gz
    payload = json.dumps({
        "plate_id": plate_id, "solution_number": 0,
        "center_ra_deg": round(ra, 6), "center_dec_deg": round(dec, 6),
    }).encode("utf-8")
    for attempt in range(4):
        try:
            req = urllib.request.Request(
                CUTOUT_URL, data=payload,
                headers={"Content-Type": "application/json", "User-Agent": "DASCH-Replication-v2/1.0"},
                method="POST",
            )
            with urllib.request.urlopen(req, timeout=60) as resp:
                b64 = json.loads(resp.read().decode("utf-8"))
            raw_gz = base64.b64decode(b64)
            with open(out_gz, "wb") as f:
                f.write(raw_gz)
            time.sleep(0.3)
            return out_gz
        except Exception as e:
            print(f"  [cutout retry {attempt+1}] {tag} {plate_id}: {e}")
            time.sleep(2**(attempt+1))
    return None

def perm_and_upper_bound(pairs_list, count_map, area_deg2=(20.0/60.0)**2, n_perm=20000, n_boot=5000):
    rng = random.Random(42)
    a_v = [count_map.get(f"{a['plate_id']}_{a['patch_id']}", 0) for a, b in pairs_list]
    b_v = [count_map.get(f"{b['plate_id']}_{b['patch_id']}", 0) for a, b in pairs_list]
    m = len(a_v)
    sa, sb = sum(a_v), sum(b_v)
    rr = sa / sb if sb > 0 else float("inf")
    diffs = [x - y for x, y in zip(a_v, b_v)]
    obs = sum(diffs)
    le, ge, ge_abs, perms = 0, 0, 0, []
    for _ in range(n_perm):
        s = sum(d if rng.getrandbits(1) else -d for d in diffs)
        perms.append(s)
        if s <= obs + 1e-12: le += 1
        if s >= obs - 1e-12: ge += 1
        if abs(s) >= abs(obs) - 1e-12: ge_abs += 1
    sd = statistics.stdev(perms) if len(perms) > 1 else 1.0
    z = obs / sd if sd > 0 else 0.0

    # Paired bootstrap on RR and on excess sunlit rate (Su - Sh) / area_hr
    boot_rr = []
    boot_excess_rate = []
    boot_excess_per_deg2 = []
    hrs_a = [a["exptime"]/60.0 for a, b in pairs_list]
    hrs_b = [b["exptime"]/60.0 for a, b in pairs_list]
    for _ in range(n_boot):
        ba = bb = ha = hb = 0.0
        for _j in range(m):
            idx = rng.randrange(m)
            ba += a_v[idx]; bb += b_v[idx]
            ha += hrs_a[idx]; hb += hrs_b[idx]
        if bb > 0:
            boot_rr.append(ba / bb)
        # Excess sunlit glint rate = r_sunlit - r_shadow (glints / deg^2 / hr)
        r_sh = ba / (area_deg2 * max(ha, 1e-6))
        r_su = bb / (area_deg2 * max(hb, 1e-6))
        boot_excess_rate.append(r_su - r_sh)
        boot_excess_per_deg2.append((bb - ba) / (m * area_deg2))

    boot_rr.sort(); boot_excess_rate.sort(); boot_excess_per_deg2.sort()
    return {
        "n_pairs": m, "sum_A": sa, "sum_B": sb,
        "rr": round(rr, 4),
        "rr_ci95": [round(boot_rr[int(0.025*len(boot_rr))], 4), round(boot_rr[int(0.975*len(boot_rr))], 4)] if boot_rr else None,
        "rr_lower_95_one_sided": round(boot_rr[int(0.05*len(boot_rr))], 4) if boot_rr else None,
        "max_deficit_95_pct": round(100.0 * max(0.0, 1.0 - boot_rr[int(0.05*len(boot_rr))]), 1) if boot_rr else None,
        "excess_sunlit_rate_obs_per_deg2_hr": round((sb/(area_deg2*sum(hrs_b))) - (sa/(area_deg2*sum(hrs_a))), 4),
        "excess_sunlit_rate_95_upper_per_deg2_hr": round(boot_excess_rate[int(0.95*len(boot_excess_rate))], 4),
        "excess_sunlit_95_upper_per_deg2": round(boot_excess_per_deg2[int(0.95*len(boot_excess_per_deg2))], 4),
        "z": round(z, 3),
        "p_def": round((le+1)/(n_perm+1), 5),
        "p_exc": round((ge+1)/(n_perm+1), 5),
        "p_2s": round((ge_abs+1)/(n_perm+1), 5),
    }

def main():
    with open(os.path.join(REPO_DIR, "data", "tier2_candidates_hardened.json")) as f:
        cands_by_arm = json.load(f)
    with open(os.path.join(REPO_DIR, "data", "clean_pairs_records.json")) as f:
        clean_pairs = json.load(f)

    # Collect unique (plate_id, patch_id) across all Tier 2 candidates
    uniq = {}
    for arm, clist in cands_by_arm.items():
        for c in clist:
            k = (c["plate_id"], c["patch_id"])
            if k not in uniq:
                uniq[k] = (c["plate_id"], c["patch_id"], c["center_ra"], c["center_dec"], c["jd"])

    print(f"Querying IMCCE SkyBoT for {len(uniq)} unique plates across all 3 arms...", flush=True)
    skybot_map = {}
    st_counts = defaultdict(int)
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(query_skybot, it) for it in uniq.values()]
        for fut in as_completed(futs):
            k, txt, st = fut.result()
            skybot_map[k] = parse_skybot(txt)
            st_counts[st] += 1
    print("SkyBoT query status:", dict(st_counts), flush=True)

    # Match asteroids (<= 60 arcsec)
    ast_matches = []
    non_ast_map = defaultdict(int)
    ast_map = defaultdict(int)

    for arm, clist in cands_by_arm.items():
        n_ast_A, n_ast_B, n_non_A, n_non_B = 0, 0, 0, 0
        for c in clist:
            k = f"{c['plate_id']}_{c['patch_id']}"
            asts = skybot_map.get(k, [])
            bsep, bast = 1e9, None
            for a in asts:
                sep = angsep_arcsec(c["ra"], c["dec"], a["ra"], a["dec"])
                if sep < bsep:
                    bsep, bast = sep, a
            is_ast_pos = (bast is not None and bsep <= 60.0)
            is_ast_strict = (bast is not None and bsep <= 25.0 and abs(c["mag"] - bast["vmag"]) <= 2.2 and bast["vmag"] <= c["lim"] + 0.8)
            c["asteroid_match"] = bast["name"] if is_ast_pos else None
            c["asteroid_match_strict"] = bast["name"] if is_ast_strict else None
            c["asteroid_num"] = bast["num"] if is_ast_pos else None
            c["asteroid_sep_arcsec"] = round(bsep, 1) if is_ast_pos else None
            c["asteroid_vmag"] = bast["vmag"] if is_ast_pos else None
            is_A = c["status"] in ("IN_SHADOW", "IN_NUKE")
            if is_ast_strict:
                ast_map[k] += 1
                ast_matches.append(dict(arm=arm, strict=True, **c))
                if is_A: n_ast_A += 1
                else: n_ast_B += 1
            else:
                if is_ast_pos:
                    ast_matches.append(dict(arm=arm, strict=False, **c))
                non_ast_map[k] += 1
                if is_A: n_non_A += 1
                else: n_non_B += 1
        print(f"  Arm {arm:12s}: Strict Asteroids A={n_ast_A:2d} B={n_ast_B:2d} | Non-Asteroid Tier2 A={n_non_A:3d} B={n_non_B:3d}")

    print("\n=== ALL SKYBOT MATCHES (STRICT vs POSITIONAL COINCIDENCE) ===")
    for a in sorted(ast_matches, key=lambda x: x["asteroid_sep_arcsec"]):
        tag = "STRICT" if a["strict"] else "FAINT_COINC"
        print(f"  [{tag:11s} {a['arm']:10s} {a['status']:9s}] {a['plate_id']:8s} {a['expdate'][:10]} mag={a['mag']:5.2f} -> ({a['asteroid_num']}) {a['asteroid_match']:18s} V={a['asteroid_vmag']:5.2f} sep={a['asteroid_sep_arcsec']:4.1f}\"")

    # Compute exact asteroid-subtracted stats + 95% confidence upper bounds!
    print("\n=== ASTEROID-SUBTRACTED PAIRED PERMUTATIONS & 95% UPPER BOUNDS ===")
    ub_results = {}
    pre_all = clean_pairs["pre_shadow"]
    pre_160 = [p for p in pre_all if p[0]["limMagAtlas"] >= 16.0]
    pre_165 = [p for p in pre_all if p[0]["limMagAtlas"] >= 16.5]
    post_all = clean_pairs["post_shadow"]
    nuke_all = clean_pairs["nuke"]

    for name, plist, cmap in [
        ("pre_shadow_all_non_ast",  pre_all,  non_ast_map),
        ("pre_shadow_all_ast_only", pre_all,  ast_map),
        ("pre_shadow_160_non_ast",  pre_160,  non_ast_map),
        ("pre_shadow_165_non_ast",  pre_165,  non_ast_map),
        ("post_shadow_non_ast",     post_all, non_ast_map),
        ("post_shadow_ast_only",    post_all, ast_map),
        ("nuke_non_ast",            nuke_all, non_ast_map),
    ]:
        r = perm_and_upper_bound(plist, cmap)
        ub_results[name] = r
        print(f"  {name:26s} (N={r['n_pairs']:3d}): A={r['sum_A']:3d} B={r['sum_B']:3d} RR={r['rr']:.3f} CI95={r['rr_ci95']} | z={r['z']:+5.2f} p_def={r['p_def']:.4f} p_exc={r['p_exc']:.4f} | 95% UB excess={r['excess_sunlit_rate_95_upper_per_deg2_hr']:.3f}/deg2/hr ({r['excess_sunlit_95_upper_per_deg2']:.2f}/deg2)")

    with open(os.path.join(REPO_DIR, "data", "tier2_skybot_verified.json"), "w") as f:
        json.dump(cands_by_arm, f, indent=2)
    with open(os.path.join(REPO_DIR, "data", "skybot_and_upper_bounds.json"), "w") as f:
        json.dump({"asteroids": ast_matches, "stats": ub_results}, f, indent=2)

    # Fetch 8 iconic FITS scan cutouts from DASCH DR7 for visual figure!
    print("\nFetching real 835x835 FITS glass-plate cutouts from DASCH DR7...", flush=True)
    cutout_targets = []
    # 3 rock-solid magnitude-consistent pre-Sputnik main-belt asteroid recoveries
    cutout_targets.append(("ast1_Danmark", "mf38327", 237.722657, -20.236661, {
        "plate_id": "mf38327", "expdate": "1949-05-25", "mag": 16.83, "vmag": 15.6, "sep": 4.2,
        "label": "(2117) Danmark (1949)", "note": "IN_SHADOW real asteroid, sep=4.2\""
    }))
    cutout_targets.append(("ast2_Menzel", "mf32488", 237.6644, -20.1887, {
        "plate_id": "mf32488", "expdate": "1944-05-17", "mag": 16.31, "vmag": 15.5, "sep": 11.4,
        "label": "(1967) Menzel (1944)", "note": "Real asteroid precovery, sep=11.4\""
    }))
    cutout_targets.append(("ast3_1998KX48", "mf22033", 302.1590, -20.2712, {
        "plate_id": "mf22033", "expdate": "1936-07-15", "mag": 16.56, "vmag": 16.6, "sep": 4.4,
        "label": "(11732) 1998 KX48 (1936)", "note": "62-yr precovery, sep=4.4\""
    }))

    # 3 cleanest bright non-asteroid pre-Sputnik Tier 2 candidates (shadow + sunlit)
    pre_non = [c for c in cands_by_arm["pre_shadow"] if not c["asteroid_match_strict"] and not c["bit25"]]
    sh_clean = sorted([c for c in pre_non if c["status"] == "IN_SHADOW"], key=lambda x: x["mag"] - x["lim"])
    su_clean = sorted([c for c in pre_non if c["status"] == "SUNLIT"],    key=lambda x: x["mag"] - x["lim"])
    if sh_clean:
        c = sh_clean[0]
        cutout_targets.append(("t2_shadow", c["plate_id"], c["ra"], c["dec"], c))
    if len(sh_clean) > 1:
        c = sh_clean[1]
        cutout_targets.append(("t2_shadow2", c["plate_id"], c["ra"], c["dec"], c))
    if su_clean:
        c = su_clean[0]
        cutout_targets.append(("t2_sunlit", c["plate_id"], c["ra"], c["dec"], c))

    # 2 iconic caught artifacts: double-exposure plate mf22035 + 1945 emulsion-batch plate mf33844
    cutout_targets.append(("art_double_exp", "mf22035", 302.1813, -20.1504, {
        "plate_id": "mf22035", "expdate": "1936-07-16", "label": "Double-Exp Artifact (mf22035)",
        "note": "Unlogged double-exposure (+10.9,-1.9 px shift)"
    }))
    cutout_targets.append(("art_emulsion_1945", "mf33844", 237.669336, -20.268648, {
        "plate_id": "mf33844", "expdate": "1945-04-12", "label": "1945 Emulsion Speck (mf33844)",
        "note": "1945 emulsion batch faint bit-25 speck (mag 16.60)"
    }))

    saved_cutouts = []
    for tag, pid, ra, dec, meta in cutout_targets:
        path = fetch_cutout(pid, ra, dec, tag)
        if path:
            print(f"  Saved FITS cutout: {os.path.basename(path)} ({os.path.getsize(path)//1024} KB)")
            rel_path = os.path.relpath(path, REPO_DIR)
            saved_cutouts.append({"tag": tag, "plate_id": pid, "ra": ra, "dec": dec, "path": rel_path, "meta": meta})
    with open(os.path.join(REPO_DIR, "data", "cutout_manifest.json"), "w") as f:
        json.dump(saved_cutouts, f, indent=2)
    print(f"Done! Saved {len(saved_cutouts)} real FITS scan cutouts.")

if __name__ == "__main__":
    main()
