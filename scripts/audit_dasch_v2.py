#!/usr/bin/env python3
"""
audit_dasch_v2.py
Audits Harvard DASCH DR7 archived exposure table (data/hardened_exposures.csv)
against the manuscript description:
  - Counts pairs exceeding |Delta airmass| > 0.35 in Arms 1, 2, and 3
  - Evaluates |Delta airmass| <= 0.35 sensitivity on Tier 2 primary counts
    and paired permutation p-values directly from data/hardened_exposures.csv
  - Records verified code-vs-v1.0.2-manuscript parameter discrepancies.

Zero third-party dependencies (Python 3.9+ stdlib only).
"""

import csv
import json
import os
import random
from collections import defaultdict

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CSV_PATH = os.path.join(REPO_DIR, "data", "hardened_exposures.csv")
OUT_PATH = os.path.join(REPO_DIR, "data", "dasch_v2_audit.json")


def paired_perm_p(diffs, direction="deficit", n_perm=20000, seed=42):
    """One-sided paired sign-flip permutation p-value on (A_i - B_i)."""
    obs = sum(diffs)
    rng = random.Random(seed)
    hit = 0
    for _ in range(n_perm):
        s = sum(d if rng.getrandbits(1) else -d for d in diffs)
        if direction == "deficit" and s <= obs + 1e-12:
            hit += 1
        elif direction == "excess" and s >= obs - 1e-12:
            hit += 1
    return (hit + 1) / (n_perm + 1)


def run_audit(write_json=OUT_PATH):
    by_arm_pair = defaultdict(dict)
    with open(CSV_PATH) as f:
        for row in csv.DictReader(f):
            by_arm_pair[(row["arm"], row["pair_id"])][row["status"]] = row

    arm_specs = [
        ("pre_shadow", "IN_SHADOW", "SUNLIT", "deficit"),
        ("post_shadow", "IN_SHADOW", "SUNLIT", "deficit"),
        ("nuke", "IN_NUKE", "OUT_NUKE", "excess"),
    ]
    # Inspect actual nuclear status labels dynamically
    status_by_arm = defaultdict(set)
    for (arm, _), st_map in by_arm_pair.items():
        status_by_arm[arm].update(st_map.keys())

    arms_out = {}
    for arm, st_a, st_b, direction in arm_specs:
        if st_a not in status_by_arm[arm]:
            # Fallback to sorted statuses for nuclear arm
            sts = sorted(status_by_arm[arm])
            if len(sts) == 2:
                st_a, st_b = sts[0], sts[1]
        pairs = []
        for (a, pid), st_map in sorted(by_arm_pair.items()):
            if a == arm and st_a in st_map and st_b in st_map:
                ra, rb = st_map[st_a], st_map[st_b]
                da = abs(float(ra["airmass"]) - float(rb["airmass"]))
                pairs.append((pid, ra, rb, da))

        viol = [p for p in pairs if p[3] > 0.35]
        keep = [p for p in pairs if p[3] <= 0.35]

        def summarize(sub):
            t2_a = sum(int(p[1]["T2_starlike"]) for p in sub)
            t2_b = sum(int(p[2]["T2_starlike"]) for p in sub)
            st_a_sum = sum(int(p[1]["T_stars_bright"]) for p in sub)
            st_b_sum = sum(int(p[2]["T_stars_bright"]) for p in sub)
            diffs = [int(p[1]["T2_starlike"]) - int(p[2]["T2_starlike"]) for p in sub]
            return {
                "n_pairs": len(sub),
                "stars_A": st_a_sum,
                "stars_B": st_b_sum,
                "T2_A": t2_a,
                "T2_B": t2_b,
                "T2_rr": round(t2_a / t2_b, 4) if t2_b else None,
                "T2_perm_p": round(paired_perm_p(diffs, direction=direction), 4) if sub else None,
            }

        arms_out[arm] = {
            "status_A": st_a,
            "status_B": st_b,
            "n_pairs_total": len(pairs),
            "n_pairs_d_airmass_gt_0p35": len(viol),
            "max_d_airmass": round(max((p[3] for p in pairs), default=0.0), 4),
            "all_pairs_raw_T2": summarize(pairs),
            "airmass_le_0p35_subset_raw_T2": summarize(keep),
        }

    summary = {
        "source_csv": "data/hardened_exposures.csv",
        "note": "Raw T2_starlike counts prior to SkyBoT asteroid subtraction (which removes 3 known asteroids in Arm 1).",
        "code_vs_v1_manuscript_discrepancies": {
            "airmass_matching": "scripts/01_survey_54_patches.py does not enforce |Delta airmass| <= 0.35; 9/241 Arm 1, 2/148 Arm 2, and 4/40 Arm 3 pairs exceed 0.35.",
            "nuclear_quiet_buffer": "scripts/01_survey_54_patches.py:317 uses range(-7, 8) (>7 d), not >10 d.",
            "tier2_fwhm_window": "scripts/03_hardened_analysis.py:149 uses 0.50-2.00x median FWHM (matching docs/PROTOCOL.md:35), not 0.55-1.85x.",
            "undocumented_pair_drop": "scripts/03_hardened_analysis.py:295 excludes pairs where T2_starlike > 10 on either plate (not in docs/PROTOCOL.md; exact share of dropped pairs unverified without cache/platephot).",
            "shadow_geometry_in_dasch": "scripts/01_survey_54_patches.py uses a conical umbra across 5 exposure epochs and >25 deg sunlit separation (matching docs/PROTOCOL.md), not cylindrical 3-epoch >20 deg.",
        },
        "arms": arms_out,
    }
    if write_json:
        with open(write_json, "w") as f:
            json.dump(summary, f, indent=2)
        print(f"Wrote DASCH v2 audit to {write_json}")
    print(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    run_audit()
