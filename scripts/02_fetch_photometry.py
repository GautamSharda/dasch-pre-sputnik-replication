#!/usr/bin/env python3
"""
02_fetch_photometry.py
Fetches DASCH DR7 plate-level photometry for all unique exposures in data/hardened_plan.json
(reusing cached JSON files in ../shadow_replication/cache_platephot).
"""

import json
import os
import time
import urllib.error
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PHOT_CACHE = os.environ.get("DASCH_PLATEPHOT_CACHE", os.path.join(REPO_DIR, "cache", "platephot"))
os.makedirs(PHOT_CACHE, exist_ok=True)

PHOT_URL = "https://api.starglass.cfa.harvard.edu/public/dasch/dr7/platephot"

def fetch_one(ex):
    key = f"{ex['plate_id']}_{ex['patch_id']}"
    cpath = os.path.join(PHOT_CACHE, f"{key}.json")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 2:
        return (key, "cached")
    payload = json.dumps({
        "plate_id": ex["plate_id"],
        "solution_number": ex["solnum"],
        "refcat": "atlas",
        "center_ra_deg": ex["ra_deg"],
        "center_dec_deg": ex["dec_deg"],
    }).encode("utf-8")
    for attempt in range(5):
        try:
            req = urllib.request.Request(
                PHOT_URL, data=payload,
                headers={"Content-Type": "application/json", "User-Agent": "DASCH-Replication-v2/1.0"},
                method="POST",
            )
            with urllib.request.urlopen(req, timeout=60) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            with open(cpath, "w") as f:
                json.dump(data, f)
            time.sleep(0.12)
            return (key, "fetched")
        except urllib.error.HTTPError as e:
            if e.code in (400, 404):
                with open(cpath, "w") as f:
                    json.dump({"error": e.code}, f)
                return (key, f"http_{e.code}")
            time.sleep(min(25, 2**(attempt+1)))
        except Exception:
            time.sleep(min(25, 2**(attempt+1)))
    return (key, "failed")

def main():
    with open(os.path.join(REPO_DIR, "data", "hardened_plan.json")) as f:
        plan = json.load(f)
    uniq = {}
    for k in ("pre_shadow_pairs", "post_shadow_pairs", "nuke_pairs"):
        for a, b in plan[k]:
            for x in (a, b):
                uniq[(x["plate_id"], x["patch_id"])] = x
    exps = list(uniq.values())
    print(f"Syncing {len(exps)} unique (plate, patch) photometry extractions (4 polite threads)...", flush=True)
    t0 = time.time()
    counts = defaultdict(int)
    done = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(fetch_one, ex) for ex in exps]
        for fut in as_completed(futs):
            _, st = fut.result()
            counts[st] += 1
            done += 1
            if done % 100 == 0 or done == len(exps):
                el = time.time() - t0
                rate = done / max(el, 0.1)
                print(f"  {done:4d}/{len(exps)} ({100*done/len(exps):5.1f}%) | {rate:.2f} exp/s | {el:.0f}s | {dict(counts)}", flush=True)
    print("Finished syncing all photometry:", dict(counts), flush=True)

if __name__ == "__main__":
    main()
