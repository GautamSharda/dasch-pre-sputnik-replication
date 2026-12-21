"""Regression tests for v2 scientific audit fixes and reproducibility outputs."""

import importlib.util
import json
import math
import os
from datetime import datetime, timezone

import pytest

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _load_module(name, rel_path):
    spec = importlib.util.spec_from_file_location(name, os.path.join(REPO_DIR, rel_path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


setr_mod = _load_module("palomar_setr", "scripts/palomar/02_audit_palomar_setR.py")
hdap_mod = _load_module("hdap_v2", "scripts/hdap/07_audit_hdap_v2.py")
dasch_mod = _load_module("dasch_v2", "scripts/audit_dasch_v2.py")


# ---------------------------------------------------------------------------
# 1. STScI POSSI-E decimal-hour UTobservation parser
# ---------------------------------------------------------------------------
def test_stsci_decimal_hour_parser_08L9():
    # 08L9 = 1953-01-09T06:67:00 -> 06.67 hr = 06:40:12 UTC
    dt = setr_mod.parse_stsci_ut_observation("1953-01-09T06:67:00", mode="decimal_hour")
    assert dt == datetime(1953, 1, 9, 6, 40, 12, tzinfo=timezone.utc)


def test_stsci_legacy_clock_parser_preserves_v1_baseline():
    dt = setr_mod.parse_stsci_ut_observation("1953-01-09T06:67:00", mode="legacy_minutes")
    assert dt == datetime(1953, 1, 9, 7, 7, 0, tzinfo=timezone.utc)


def test_stsci_decimal_hour_boundaries():
    assert setr_mod.parse_stsci_ut_observation("1950-05-01T00:00:00") == datetime(1950, 5, 1, 0, 0, 0, tzinfo=timezone.utc)
    assert setr_mod.parse_stsci_ut_observation("1950-05-01T23:50:00") == datetime(1950, 5, 1, 23, 30, 0, tzinfo=timezone.utc)
    with pytest.raises(ValueError):
        setr_mod.parse_stsci_ut_observation("bad-timestamp")
    with pytest.raises(ValueError):
        setr_mod.parse_stsci_ut_observation("1950-05-01T06:00:00", mode="unknown")


def test_setr_v2_json_matches_expected_coverage_and_loo():
    data = json.load(open(os.path.join(REPO_DIR, "data", "palomar", "palomar_setR_audit_v2.json")))
    assert data["clock_mode"] == "decimal_hour"
    assert data["plates_north_total"] == 645
    assert data["plates_north_empty_in_setR"] == 93
    assert data["plates_north_populated_in_setR"] == 552
    sh = data["shadow_audit"]
    assert sh["shadow_plates_count"] == 9
    assert sh["observed_in_shadow"] == 63
    assert math.isclose(sh["sky_coverage_shift_pct"], 100.0 * (645 / 552 - 1), rel_tol=0.01)
    assert 0.95 < sh["omit_08L9"]["rr"] < 1.15


# ---------------------------------------------------------------------------
# 2. HDAP midnight-rollover shutter overlap & Pan-STARRS efficiency bound
# ---------------------------------------------------------------------------
def test_hdap_midnight_rollover_interval():
    s, e, rolled = hdap_mod.parse_hdap_interval("1956-10-11T22:14:00", "1956-10-11T00:30:00")
    assert rolled is True
    assert math.isclose((e - s).total_seconds() / 60.0, 136.0, abs_tol=1e-6)


def test_hdap_v2_audit_zero_false_zero_overlaps_and_efficiency_bound():
    data = json.load(open(os.path.join(REPO_DIR, "data", "hdap", "hdap_v2_audit.json")))
    ov = data["shutter_overlap_audit"]
    assert ov["n_planned_twin_pairs"] == 138
    assert ov["midnight_rollover_pairs_count"] == 7
    assert ov["zero_overlap_pairs_after_rollover_fix"] == 0
    assert ov["median_overlap_frac"] > 0.99
    for rec in ov["midnight_rollover_pairs"]:
        assert rec["overlap_frac"] >= 0.995

    eff = data["posthoc_filter_efficiency_audit"]
    assert eff["verified_persistent_stars_total"] == 22
    assert eff["verified_persistent_stars_passing_posthoc"] == 6
    assert math.isclose(eff["empirical_star_retention_efficiency"], 6 / 22, abs_tol=1e-3)
    assert eff["unexplained_passing_posthoc"] == 0
    assert math.isclose(eff["v1_raw_uncorrected_95_bound_per_deg2_hr"], 0.1476, abs_tol=1e-3)
    assert math.isclose(eff["v2_efficiency_calibrated_95_bound_per_deg2_hr"], 0.5414, abs_tol=1e-2)


# ---------------------------------------------------------------------------
# 3. DASCH v2 airmass sensitivity & discrepancy audit
# ---------------------------------------------------------------------------
def test_dasch_v2_audit_counts_and_sensitivity():
    data = json.load(open(os.path.join(REPO_DIR, "data", "dasch_v2_audit.json")))
    assert data["arms"]["pre_shadow"]["n_pairs_total"] == 241
    assert data["arms"]["pre_shadow"]["n_pairs_d_airmass_gt_0p35"] == 9
    assert data["arms"]["post_shadow"]["n_pairs_total"] == 148
    assert data["arms"]["post_shadow"]["n_pairs_d_airmass_gt_0p35"] == 2
    assert data["arms"]["nuke"]["n_pairs_total"] == 40
    assert data["arms"]["nuke"]["n_pairs_d_airmass_gt_0p35"] == 4
    # Removing high-Delta-airmass pairs leaves Arm 1 & Arm 3 nulls intact
    assert data["arms"]["pre_shadow"]["airmass_le_0p35_subset_raw_T2"]["T2_perm_p"] > 0.20
    assert data["arms"]["nuke"]["airmass_le_0p35_subset_raw_T2"]["T2_perm_p"] > 0.20


# ---------------------------------------------------------------------------
# 4. Full-catalog Palomar v2 estimand separation & unit-safe JD conversion
# ---------------------------------------------------------------------------
def test_full_catalog_estimands_and_jd_unit_safety():
    pd = pytest.importorskip("pandas")
    full_mod = _load_module("palomar_v2_full", "scripts/palomar/04_reanalyze_vasco_full_catalog.py")

    # Unit-safe JD across s, us, ns resolutions
    s_ns = pd.to_datetime(pd.Series(["1953-01-09T06:40:00"]), utc=True).dt.as_unit("ns")
    s_us = s_ns.dt.as_unit("us")
    s_s = s_ns.dt.as_unit("s")
    jd_ns = full_mod.series_to_jd(s_ns)[0]
    jd_us = full_mod.series_to_jd(s_us)[0]
    jd_s = full_mod.series_to_jd(s_s)[0]
    assert math.isclose(jd_ns, jd_us, abs_tol=1e-9)
    assert math.isclose(jd_ns, jd_s, abs_tol=1e-9)
    assert 2434386.0 < jd_ns < 2434387.0

    # Synthetic plate table verifying pooled vs matched estimand separation
    df = pd.DataFrame({
        "plate": ["P_FULL", "P_PART", "P_LIT"],
        "night": ["N1", "N2", "N3"],
        "O": [100.0, 20.0, 0.0],
        "N": [100.0, 100.0, 200.0],
        "F": [100.0, 25.0, 0.0],
        "K": [100.0, 100.0, 100.0],
    })
    pooled = full_mod.compute_shadow_estimands(df, mode="pooled")
    matched = full_mod.compute_shadow_estimands(df, mode="matched")
    # Pooled: O=120, E=400*(125/300)=166.6667 -> 0.72
    assert math.isclose(pooled["ratio"], 120.0 / (400.0 * 125.0 / 300.0), rel_tol=1e-6)
    # Matched excludes P_FULL (F/K=1.0) and P_LIT (F/K=0.0): O=20, E=25 -> 0.80
    assert matched["plates"] == 1
    assert math.isclose(matched["ratio"], 0.80, rel_tol=1e-6)


def test_full_catalog_v2_json_provenance_and_structure():
    data = json.load(open(os.path.join(REPO_DIR, "data", "palomar", "palomar_v2_full_catalog_results.json")))
    assert len(data["provenance"]["input_sha256"]) == 6
    assert data["shadow"]["catalog_counts"]["candidates"] == 107875
    assert data["shadow"]["catalog_counts"]["plates"] == 635
    assert "pooled" in data["shadow"]["topocentric_exposure_integrated_raw"]
    assert "matched_within_plate" in data["shadow"]["topocentric_exposure_integrated_raw"]
    assert "placebo_shadow_cv" in data["shadow"]["density_matched_within_plate"]["sigma_2_bins_0p2deg"]
    assert "sensitivity_no_year_dummies" in data["nuclear"]["surveyed_plates_nb_models"]["us_post_0_1_2_hill_dates"]
    assert "sensitivity_sunlit_only" in data["nuclear"]["surveyed_plates_nb_models"]["us_post_0_1_2_hill_dates"]
