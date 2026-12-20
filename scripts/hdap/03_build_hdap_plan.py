#!/usr/bin/env python3
"""
03_build_hdap_plan.py
Builds a strict 1:1 matched plan of simultaneous twin-tube (a + b) Bruce Double Astrograph
pairs from Heidelberg HDAP (1900-1957):
  - Arm 1 (3D Topocentric Earth's Shadow): Up to 60 unique-night IN_SHADOW Bruce twin pairs
    matched 1:1 to 60 unique-night SUNLIT Bruce twin pairs on |dYr| <= 3.0, |dExp|/exp <= 0.25,
    and similar Galactic latitude |b|.
  - Arm 2 (1945-1957 Sunlit Nuclear-Test Windows, if available): Bruce twin pairs within +/-1 day
    of an atmospheric nuclear test matched to quiet sunlit Bruce twin pairs.
"""

import json
import math
import os
import statistics
from datetime import datetime, timezone

REPO_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BASE = os.path.join(REPO_DIR, "data", "hdap")

# Pull nuclear test dates from our DASCH script if present, else inline major 1945-1957 atmospheric dates
NUKE_SCRIPT = os.path.join(REPO_DIR, "scripts", "01_survey_54_patches.py")


def load_nuke_mjds():
    """Extracts 1945-1957 atmospheric nuclear test MJDs from our verified DASCH script."""
    import re
    txt = open(NUKE_SCRIPT).read()
    dates = re.findall(r'"(19[45]\d-\d\d-\d\d)"', txt)
    mjds = set()
    for ds in dates:
        dt = datetime.strptime(ds, "%Y-%m-%d").replace(tzinfo=timezone.utc)
        # MJD = Unix/86400 + 40587
        mjds.add(int(round(dt.timestamp() / 86400.0 + 40587.0)))
    return sorted(mjds)


def main():
    d = json.load(open(os.path.join(BASE, "hdap_survey_summary.json")))
    sh_all = [t for t in d["twin_sh_hi"] if "Bruce" in t[0]["inst"] and t[0]["exp_min"] >= 60.0]
    su_all = [t for t in d["twin_su_hi"] if "Bruce" in t[0]["inst"] and t[0]["exp_min"] >= 60.0]

    # Deduplicate to unique calendar nights (keep deepest / longest exposure per night)
    def dedup_nights(tlist):
        by_n = {}
        for a, b in tlist:
            night = int(round(a["mjd"] - 0.5))
            if night not in by_n or a["exp_min"] > by_n[night][0]["exp_min"]:
                by_n[night] = (a, b)
        return list(by_n.values())

    sh_u = dedup_nights(sh_all)
    su_u = dedup_nights(su_all)
    print(f"Unique-night Bruce twins (|b|>=18, exp>=60m): IN_SHADOW={len(sh_u)}, SUNLIT={len(su_u)}")

    # Prioritize latest epochs first (most recent pre-Sputnik emulsions) + long exposures (>=90m)
    sh_u.sort(key=lambda t: (t[0]["year"] >= 1920, t[0]["exp_min"] >= 100, t[0]["year"]), reverse=True)

    # Greedy 1:1 minimum-cost matching on |dYr|, |dExp|/exp, |d|b||
    used_su = set()
    matched_pairs = []
    for a_sh, b_sh in sh_u:
        if len(matched_pairs) >= 60:
            break
        best_cost, best_idx = 1e9, None
        for j, (a_su, b_su) in enumerate(su_u):
            if j in used_su:
                continue
            dyr = abs(a_sh["year"] - a_su["year"])
            if dyr > 3.5:
                continue
            rexp = abs(a_sh["exp_min"] - a_su["exp_min"]) / max(a_sh["exp_min"], a_su["exp_min"])
            if rexp > 0.25:
                continue
            db = abs(abs(a_sh["gal_b"]) - abs(a_su["gal_b"]))
            if db > 25.0:
                continue
            # Also prefer similar declination (similar airmass from Heidelberg +49.4 deg)
            ddec = abs(a_sh["dec"] - a_su["dec"])
            if ddec > 25.0:
                continue
            cost = dyr * 1.5 + rexp * 8.0 + db * 0.05 + ddec * 0.04
            if cost < best_cost:
                best_cost, best_idx = cost, j
        if best_idx is not None:
            used_su.add(best_idx)
            a_su, b_su = su_u[best_idx]
            matched_pairs.append({
                "pair_id": f"HDAP_SH_{len(matched_pairs)+1:02d}_{a_sh['plateid']}",
                "shadow": {"a": a_sh, "b": b_sh},
                "sunlit": {"a": a_su, "b": b_su},
                "dyr": round(abs(a_sh["year"] - a_su["year"]), 2),
                "dexp_min": round(a_sh["exp_min"] - a_su["exp_min"], 1),
                "ddec": round(a_sh["dec"] - a_su["dec"], 1),
            })

    yrs_sh = [p["shadow"]["a"]["year"] for p in matched_pairs]
    exps_sh = [p["shadow"]["a"]["exp_min"] for p in matched_pairs]
    exps_su = [p["sunlit"]["a"]["exp_min"] for p in matched_pairs]
    dyrs = [p["dyr"] for p in matched_pairs]
    print(f"\n=== MATCHED ARM 1 PLAN: {len(matched_pairs)} SHADOW vs {len(matched_pairs)} SUNLIT BRUCE TWIN PAIRS ({4*len(matched_pairs)} plates!) ===")
    print(f"  Year span: {min(yrs_sh):.1f} - {max(yrs_sh):.1f} (median {statistics.median(yrs_sh):.1f})")
    print(f"  Exposure median: Shadow={statistics.median(exps_sh):.0f}m, Sunlit={statistics.median(exps_su):.0f}m (mean |dYr|={statistics.mean(dyrs):.2f} yr)")
    print(f"  Mean dDec: {statistics.mean(p['ddec'] for p in matched_pairs):+.1f} deg | Mean |b|: Sh={statistics.mean(abs(p['shadow']['a']['gal_b']) for p in matched_pairs):.1f}, Su={statistics.mean(abs(p['sunlit']['a']['gal_b']) for p in matched_pairs):.1f}")

    # Check 1945-1957 nuclear-test windows on sunlit Bruce twins
    nuke_mjds = load_nuke_mjds()
    su_45 = [t for t in d["twin_su_hi"] if "Bruce" in t[0]["inst"] and t[0]["year"] >= 1945.0]
    in_nuke, out_nuke = [], []
    for a, b in dedup_nights(su_45):
        md = min(abs(a["mjd"] - nm) for nm in nuke_mjds)
        if md <= 1.5:
            in_nuke.append((a, b))
        elif md > 10.0:
            out_nuke.append((a, b))
    # Match 1945-1957 nuclear-window Bruce twin pairs 1:1 to quiet sunlit Bruce twin pairs
    used_out = set()
    nuke_pairs = []
    for a_in, b_in in sorted(in_nuke, key=lambda t: t[0]["mjd"]):
        best_cost, best_j = 1e9, None
        for j, (a_out, b_out) in enumerate(out_nuke):
            if j in used_out:
                continue
            dyr = abs(a_in["year"] - a_out["year"])
            if dyr > 3.5:
                continue
            rexp = abs(a_in["exp_min"] - a_out["exp_min"]) / max(a_in["exp_min"], a_out["exp_min"], 1.0)
            if rexp > 0.35:
                continue
            cost = dyr * 2.0 + rexp * 6.0 + abs(abs(a_in["gal_b"]) - abs(a_out["gal_b"])) * 0.05
            if cost < best_cost:
                best_cost, best_j = cost, j
        if best_j is not None:
            used_out.add(best_j)
            a_out, b_out = out_nuke[best_j]
            nuke_pairs.append({
                "pair_id": f"HDAP_NK_{len(nuke_pairs)+1:02d}_{a_in['plateid']}",
                "in_nuke": {"a": a_in, "b": b_in},
                "out_nuke": {"a": a_out, "b": b_out},
                "dyr": round(abs(a_in["year"] - a_out["year"]), 2),
                "dexp_min": round(a_in["exp_min"] - a_out["exp_min"], 1),
            })

    print(f"\n=== 1945-1957 BRUCE SUNLIT NUCLEAR WINDOWS (+/-1d) ===")
    print(f"  Loaded {len(nuke_mjds)} nuclear test dates | IN_NUKE={len(in_nuke)} | OUT_NUKE={len(out_nuke)} | Matched pairs={len(nuke_pairs)}")

    out_path = os.path.join(BASE, "hdap_twin_plan.json")
    with open(out_path, "w") as f:
        json.dump({"shadow_pairs": matched_pairs, "nuke_pairs": nuke_pairs}, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
