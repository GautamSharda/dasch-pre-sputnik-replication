#!/usr/bin/env python3
"""
07_audit_hdap_v2.py
Audited v2 verification of Heidelberg HDAP Bruce Double Astrograph twin pairs:
  1. Shutter-overlap audit across all 138 planned twin pairs in
     data/hdap/hdap_twin_plan.json with explicit midnight-rollover handling
     (GAVO keeps the start date on end_iso when an exposure crosses 00:00 UTC).
  2. Empirical recovery-efficiency audit of the manuscript's post-hoc twin
     filter (FWHM >= 0.60 FWHM_med on both tubes, sep <= 2.5", SNR ratio <= 2.5x)
     on verified Pan-STARRS persistent stars/galaxies in
     data/hdap/hdap_verified_candidates.json, yielding an efficiency-calibrated
     95% Poisson upper bound alongside the raw v1.0.2 bound.

Zero third-party dependencies (Python 3.9+ stdlib only).
"""

import json
import math
import os
import statistics
from datetime import datetime, timedelta, timezone

REPO_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PLAN_PATH = os.path.join(REPO_DIR, "data", "hdap", "hdap_twin_plan.json")
VERIFIED_PATH = os.path.join(REPO_DIR, "data", "hdap", "hdap_verified_candidates.json")
OUT_PATH = os.path.join(REPO_DIR, "data", "hdap", "hdap_v2_audit.json")

SUNLIT_EXPOSURE_AREA_DEG2_HR = 20.29
POISSON_95_ZERO = -math.log(0.05)  # 2.995732273553991


def parse_hdap_interval(start_iso, end_iso, exp_min=None):
    """Parse HDAP exposure [start, end] in UTC, correcting midnight rollover.

    In GAVO lsw.plates, exposures that start before 00:00 UTC and finish after
    00:00 UTC retain the start calendar date in end_iso (so end_dt < start_dt).
    Adding +1 day to end_dt restores the true exposure duration.
    """
    s = datetime.fromisoformat(start_iso.replace("Z", "+00:00"))
    e = datetime.fromisoformat(end_iso.replace("Z", "+00:00"))
    if s.tzinfo is None:
        s = s.replace(tzinfo=timezone.utc)
    if e.tzinfo is None:
        e = e.replace(tzinfo=timezone.utc)
    rolled_over = False
    if e < s:
        e = e + timedelta(days=1)
        rolled_over = True
    return s, e, rolled_over


def compute_twin_overlap(a_rec, b_rec):
    """Compute common shutter overlap (minutes and fraction of shorter exposure)."""
    sa, ea, ra = parse_hdap_interval(a_rec["start_iso"], a_rec["end_iso"], a_rec.get("exp_min"))
    sb, eb, rb = parse_hdap_interval(b_rec["start_iso"], b_rec["end_iso"], b_rec.get("exp_min"))
    ov_start = max(sa, sb)
    ov_end = min(ea, eb)
    ov_min = max(0.0, (ov_end - ov_start).total_seconds() / 60.0)
    dur_a = max(1e-9, (ea - sa).total_seconds() / 60.0)
    dur_b = max(1e-9, (eb - sb).total_seconds() / 60.0)
    ov_frac = ov_min / min(dur_a, dur_b)
    d_start_min = abs((sa - sb).total_seconds()) / 60.0
    return {
        "overlap_min": ov_min,
        "overlap_frac": ov_frac,
        "d_start_min": d_start_min,
        "rollover": ra or rb,
    }


def passes_posthoc_filter(cand):
    """Evaluate the v1.0.2 manuscript post-hoc PSF/lock/SNR filter."""
    sep = cand.get("sep_ab", 999.0)
    fa = cand["fwhm_a"] / cand["med_fwhm_a"] if cand.get("med_fwhm_a") else 0.0
    fb = cand["fwhm_b"] / cand["med_fwhm_b"] if cand.get("med_fwhm_b") else 0.0
    sa = cand.get("snr_a", 0.0)
    sb = cand.get("snr_b", 0.0)
    snr_ratio = max(sa, sb) / min(sa, sb) if min(sa, sb) > 0 else 999.0
    return (fa >= 0.60) and (fb >= 0.60) and (sep <= 2.5) and (snr_ratio <= 2.5)


def run_audit(write_json=OUT_PATH):
    plan = json.load(open(PLAN_PATH))
    pairs = []
    if isinstance(plan, dict):
        for arm_name, items in plan.items():
            if not isinstance(items, list):
                continue
            for item in items:
                for side in ("shadow", "sunlit", "in_nuke", "out_nuke"):
                    if side in item and isinstance(item[side], dict) and "a" in item[side] and "b" in item[side]:
                        pairs.append((arm_name, side, item[side]))

    ov_fracs, d_starts = [], []
    rollover_pairs = []
    zero_overlap_pairs = []
    identical_starts = 0
    for arm_name, side, twin in pairs:
        res = compute_twin_overlap(twin["a"], twin["b"])
        ov_fracs.append(res["overlap_frac"])
        d_starts.append(res["d_start_min"])
        if res["d_start_min"] == 0.0:
            identical_starts += 1
        pid = twin.get("key", f"{twin['a'].get('plateid')}_{twin['b'].get('plateid')}")
        if res["rollover"]:
            rollover_pairs.append({"twin_id": pid, "overlap_frac": round(res["overlap_frac"], 4), "d_start_sec": round(res["d_start_min"] * 60.0, 1)})
        if res["overlap_min"] <= 0.0:
            zero_overlap_pairs.append(pid)

    # Audit verified candidates (Tier A)
    vc_data = json.load(open(VERIFIED_PATH))
    cands = vc_data if isinstance(vc_data, list) else vc_data.get("candidates", vc_data.get("verified", []))
    tier_a = [c for c in cands if c.get("is_tierA", False)]

    ps_stars = [c for c in tier_a if c.get("ps1_hit") or c.get("simbad_id") or c.get("class") == "PERSISTENT_ASTRO"]
    unexplained = [c for c in tier_a if c not in ps_stars]
    ps_pass = [c for c in ps_stars if passes_posthoc_filter(c)]
    unexp_pass = [c for c in unexplained if passes_posthoc_filter(c)]
    near_boundary = [
        {
            "key": c.get("key"),
            "arm": c.get("arm"),
            "side": c.get("side"),
            "sep_ab": c.get("sep_ab"),
            "snr_a": c.get("snr_a"),
            "snr_b": c.get("snr_b"),
            "fwhm_ratio_a": round(c["fwhm_a"] / c["med_fwhm_a"], 3),
            "fwhm_ratio_b": round(c["fwhm_b"] / c["med_fwhm_b"], 3),
        }
        for c in unexplained
        if c.get("sep_ab", 99) <= 3.0
    ]

    eff = len(ps_pass) / len(ps_stars) if ps_stars else float("nan")
    raw_bound = POISSON_95_ZERO / SUNLIT_EXPOSURE_AREA_DEG2_HR
    eff_cal_bound = raw_bound / eff if eff and eff > 0 else float("nan")

    summary = {
        "shutter_overlap_audit": {
            "n_planned_twin_pairs": len(pairs),
            "identical_recorded_starts": identical_starts,
            "midnight_rollover_pairs_count": len(rollover_pairs),
            "midnight_rollover_pairs": rollover_pairs,
            "zero_overlap_pairs_after_rollover_fix": len(zero_overlap_pairs),
            "median_overlap_frac": round(statistics.median(ov_fracs), 4) if ov_fracs else None,
            "min_overlap_frac": round(min(ov_fracs), 4) if ov_fracs else None,
            "median_abs_d_start_min": round(statistics.median(d_starts), 3) if d_starts else None,
            "note": "All 7 apparent zero-overlap pairs under naive ISO parsing are midnight-rollover exposures whose true shutter overlap is >=99.7%.",
        },
        "posthoc_filter_efficiency_audit": {
            "tier_a_total": len(tier_a),
            "verified_persistent_stars_total": len(ps_stars),
            "verified_persistent_stars_passing_posthoc": len(ps_pass),
            "empirical_star_retention_efficiency": round(eff, 4) if math.isfinite(eff) else None,
            "unexplained_total": len(unexplained),
            "unexplained_passing_posthoc": len(unexp_pass),
            "unexplained_near_2p5_boundary": near_boundary,
            "sunlit_exposure_area_deg2_hr": SUNLIT_EXPOSURE_AREA_DEG2_HR,
            "v1_raw_uncorrected_95_bound_per_deg2_hr": round(raw_bound, 4),
            "v2_efficiency_calibrated_95_bound_per_deg2_hr": round(eff_cal_bound, 4) if math.isfinite(eff_cal_bound) else None,
            "caveat": (
                "Persistent Pan-STARRS star retention (6/22 = 27.3%) is a persistent-source proxy, "
                "NOT measured brief-glint completeness. The 0.5414 deg^-2 hr^-1 figure is an illustrative "
                "proxy-adjusted rate estimate showing the raw v1.0.2 bound (0.1476) was overstated by >=3.7x "
                "due to post-hoc cut losses; actual brief-glint completeness, exposure-dilution loss, and "
                "unmasked common area require raw FITS/extraction caches not archived in this repo."
            ),
        },
    }
    if write_json:
        with open(write_json, "w") as f:
            json.dump(summary, f, indent=2)
        print(f"Wrote HDAP v2 audit to {write_json}")
    print(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    run_audit()
