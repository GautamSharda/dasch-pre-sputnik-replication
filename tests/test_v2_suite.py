#!/usr/bin/env python3
"""
Zero-dependency offline unit & invariant test suite for the v2 three-archive audit.
Run with:
    python3 -m unittest discover -s tests -v
"""

import csv
import importlib.util
import json
import os
import re
import unittest

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(REPO_DIR, "data")


def load_module(name, rel_path):
    spec = importlib.util.spec_from_file_location(name, os.path.join(REPO_DIR, rel_path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_json(path):
    with open(path) as f:
        return json.load(f)


def load_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))


SETR = load_module("setr_mod", "scripts/palomar/02_audit_palomar_setR.py")
PAL2 = load_module("pal2_mod", "scripts/palomar/04_palomar_v2_full_audit.py")
ARCH = load_module("arch_mod", "scripts/audit_archives_v2.py")


class TestParsersAndGeometry(unittest.TestCase):
    def test_stsci_decimal_hour_parser(self):
        # 06:67 in STScI SurveyPlateList.txt means 06.67 decimal hours = 06:40:12 UT
        dt_dec = SETR.parse_possi_time("1953-01-09T06:67:00.", legacy_clock=False)
        self.assertEqual((dt_dec.hour, dt_dec.minute, dt_dec.second), (6, 40, 12))
        dt_80 = SETR.parse_possi_time("1954-03-31T08:80:00.", legacy_clock=False)
        self.assertEqual((dt_80.hour, dt_80.minute, dt_80.second), (8, 48, 0))
        dt_50 = SETR.parse_possi_time("1949-11-19T06:50:00.", legacy_clock=False)
        self.assertEqual((dt_50.hour, dt_50.minute, dt_50.second), (6, 30, 0))
        # Legacy v1 buggy mode rolled 67 minutes -> 07:07:00
        dt_leg = SETR.parse_possi_time("1953-01-09T06:67:00.", legacy_clock=True)
        self.assertEqual((dt_leg.hour, dt_leg.minute, dt_leg.second), (7, 7, 0))

    def test_ast_nuke_dates_loader(self):
        dates = SETR.load_nuke_dates()
        self.assertEqual(len(dates), 157)
        self.assertEqual(dates[0], "1945-07-16")
        self.assertEqual(dates[-1], "1957-09-28")
        self.assertNotIn("1945-07-01", dates)

    def test_haversine_milliarcsec_precision(self):
        self.assertLess(PAL2.angsep_deg(123.456789, 24.567891, 123.456789, 24.567891) * 3600.0, 1e-9)
        sep_1as = PAL2.angsep_deg(10.0, 0.0, 10.0 + 1.0 / 3600.0, 0.0) * 3600.0
        self.assertAlmostEqual(sep_1as, 1.0, places=6)

    def test_c_j2000_shadow_engine(self):
        jd_08l9 = PAL2.dt_to_jd(PAL2.parse_iso_dt("1953-01-09 07:02:30"))
        jd_08rs = PAL2.dt_to_jd(PAL2.parse_iso_dt("1949-11-19 06:52:30"))
        jd_06df = PAL2.dt_to_jd(PAL2.parse_iso_dt("1955-04-15 06:39:00"))
        res = PAL2.run_shadow_batch([
            (jd_08l9, 45.0, 21, 1, 0, [(109.84622, 17.75961)]),
            (jd_08rs, 45.0, 21, 1, 0, [(49.48230, 10.69302)]),
            (jd_06df, 45.0, 21, 1, 0, [(197.93240, 29.58818)]),
        ])
        self.assertAlmostEqual(res[0][0], 1.0, places=5)
        self.assertGreater(res[1][0], 0.95)
        self.assertAlmostEqual(res[2][0], 0.0, places=5)

    def test_nb2_and_poisson_solver_synthetic(self):
        y, X, off, grp = [], [], [], []
        for g in range(20):
            for k in range(4):
                tr = 1.0 if k >= 2 else 0.0
                mu = 10.0 * (1.5 if tr else 1.0)
                y.append(int(round(mu + ((g % 3) - 1) * 2)))
                X.append([1.0, (g - 9.5) / 10.0, tr])
                off.append(0.0)
                grp.append(f"m{g:02d}")
        p_res = PAL2.fit_count_model(y, X, off, grp, "Poisson")
        nb_res = PAL2.fit_count_model(y, X, off, grp, "NB2")
        self.assertAlmostEqual(p_res["adjusted"], 1.5, delta=0.05)
        self.assertAlmostEqual(nb_res["adjusted"], 1.5, delta=0.05)
        self.assertLess(nb_res["low"], nb_res["adjusted"])
        self.assertGreater(nb_res["high"], nb_res["adjusted"])


class TestPalomarV2Invariants(unittest.TestCase):
    def test_summary_and_shadow_invariants(self):
        s = load_json(os.path.join(DATA_DIR, "palomar", "v2", "summary.json"))
        self.assertTrue(s["provenance"]["all_10_inputs_sha256_verified"])
        self.assertEqual(s["vasco"]["rows"], 107875)
        self.assertEqual(s["vasco"]["represented_plates"], 635)
        self.assertEqual(s["vasco"]["controls"], 63500)
        self.assertEqual(s["set_r"]["empty_north_plates"], 93)
        self.assertEqual(s["set_r"]["within_1arcsec_of_vasco"], 1874)
        self.assertEqual(len(s["vasco"]["five_large_date_shifts"]), 5)
        self.assertGreater(s["vasco"]["d9_plate_fano_factor"], 150.0)
        self.assertEqual(s["taurus_perseus_sparsity"]["unshadowed_neighbors_within_9deg_count"], 9)
        self.assertEqual(s["taurus_perseus_sparsity"]["neighbors_median_n"], 18)
        self.assertAlmostEqual(s["shadow_density_placebo_cv"]["median"], 0.9941, places=3)

        sh = {(r["sample"], r["contrast"]): r for r in load_csv(os.path.join(DATA_DIR, "palomar", "v2", "shadow.csv"))}
        self.assertAlmostEqual(float(sh[("integrated", "pooled")]["ratio"]), 0.580205, places=4)
        self.assertAlmostEqual(float(sh[("minus_XE472_XE532", "pooled")]["ratio"]), 0.927623, places=4)
        self.assertAlmostEqual(float(sh[("resolved", "within")]["ratio"]), 0.816946, places=4)
        self.assertAlmostEqual(float(sh[("central_density", "within")]["ratio"]), 0.949422, places=4)

    def test_nuclear_models_and_legacy_ml_invariants(self):
        mod = {(r["window"], r["sample"], r["family"], r["specification"]): r
               for r in load_csv(os.path.join(DATA_DIR, "palomar", "v2", "models.csv"))}
        self.assertAlmostEqual(float(mod[("US_days_0_2", "all_633", "NB2", "year_factors")]["adjusted"]), 1.008556, places=4)
        self.assertAlmostEqual(float(mod[("US_days_0_2", "sunlit_625", "NB2", "year_factors")]["adjusted"]), 1.025690, places=4)
        self.assertAlmostEqual(float(mod[("US_days_0_2", "all_633", "Poisson", "year_factors")]["adjusted"]), 1.035622, places=4)
        for (w, samp, fam, spec), r in mod.items():
            if fam == "NB2":
                self.assertLess(float(r["low"]), 1.0, msg=f"NB2 CI low >= 1 on {(w, samp, spec)}")
                self.assertGreater(float(r["high"]), 1.0, msg=f"NB2 CI high <= 1 on {(w, samp, spec)}")

        leg = {r["input"]: r for r in load_csv(os.path.join(DATA_DIR, "palomar", "v2", "legacy_ml.csv"))}
        self.assertEqual(int(leg["distributed_zip"]["d9_shadow"]), 22)
        self.assertEqual(int(leg["release_scores_log_dates"]["d9_shadow"]), 31)

        cuts = {r["file"]: r for r in load_csv(os.path.join(DATA_DIR, "palomar", "v2", "cutouts.csv"))}
        self.assertEqual(cuts["SU_SetR_1_red.fits"]["region"], "XE472")
        self.assertGreater(float(cuts["SU_SetR_1_red.fits"]["mean_obscuration"]), 0.98)


class TestHarvardAndHeidelbergV2Invariants(unittest.TestCase):
    def test_harvard_v2_invariants(self):
        h = {(r["arm"], r["selection"]): r for r in load_csv(os.path.join(DATA_DIR, "v2", "harvard.csv"))}
        self.assertEqual((int(h[("pre_shadow", "as_run")]["a"]), int(h[("pre_shadow", "as_run")]["b"])), (93, 100))
        self.assertEqual((int(h[("pre_shadow", "j2000_strict_all5")]["pairs"]),
                          int(h[("pre_shadow", "j2000_strict_all5")]["a"]),
                          int(h[("pre_shadow", "j2000_strict_all5")]["b"])), (223, 82, 98))
        self.assertEqual((int(h[("nuke", "quiet_gt10_dropped")]["pairs"]),
                          int(h[("nuke", "quiet_gt10_dropped")]["a"]),
                          int(h[("nuke", "quiet_gt10_dropped")]["b"])), (35, 8, 2))
        self.assertEqual((int(h[("nuke", "quiet_gt10_live_rematched")]["pairs"]),
                          int(h[("nuke", "quiet_gt10_live_rematched")]["a"]),
                          int(h[("nuke", "quiet_gt10_live_rematched")]["b"])), (39, 12, 10))
        asum = load_json(os.path.join(DATA_DIR, "v2", "archives_summary.json"))
        self.assertEqual(asum["harvard"]["t2_gt10_cut_dropped_pairs_verified_from_raw_cache"], 0)

    def test_heidelberg_v2_invariants(self):
        asum = load_json(os.path.join(DATA_DIR, "v2", "archives_summary.json"))
        hd = asum["heidelberg"]
        self.assertEqual(hd["planned_rollover_pairs"], 7)
        self.assertEqual(hd["planned_zero_overlap_after_rollover"], 0)
        self.assertEqual(hd["planned_window_changed_after_12h_shift"], 0)
        self.assertEqual((hd["tierA_persistent_total"], hd["tierA_persistent_pass_extra"]), (22, 6))
        ex = hd["hdap_exact_retained_exposure"]
        self.assertAlmostEqual(ex["hdap_shadow"]["shadow"]["exact_unmasked_deg2_hr"], 19.995, places=2)
        self.assertAlmostEqual(ex["hdap_shadow"]["sunlit"]["exact_unmasked_deg2_hr"], 20.181, places=2)
        inj = hd["hdap_synthetic_flash_injection"]
        for pair_key in ("B5113a_B5114b", "B7807a_B7808b"):
            self.assertEqual(inj[pair_key]["regimes"]["brief_glint_0p45x"]["10.0"]["rec_strict"], 0.0)
            self.assertGreater(inj[pair_key]["regimes"]["stellar_1p0x"]["10.0"]["rec_strict"], 0.80)


class TestV21BeatrizAuditInvariants(unittest.TestCase):
    def test_cond_poisson_mle_recovers_true_unattenuated_rho(self):
        p5 = load_module("p5_mod", "scripts/palomar/05_palomar_v21_beatriz_tests.py")
        # If true rho = 0.35 and f = 0.50 on n = 1000, E[k] = 1000 * (0.35*0.5)/(0.35*0.5 + 0.5) = 259.259
        # Naive within-plate gives 259.259 / 500 = 0.5185 (attenuated!), while unattenuated MLE MUST recover 0.3500!
        k_exact = 1000.0 * (0.35 * 0.5) / (0.35 * 0.5 + 0.5)
        res = p5.solve_cond_poisson_mle([(k_exact, 1000.0, 0.5)])
        self.assertAlmostEqual(res["naive_within_ratio"], 0.5185, places=3)
        self.assertAlmostEqual(res["rho_mle_unattenuated"], 0.3500, places=4)

    def test_palomar_v21_invariants(self):
        v21 = load_json(os.path.join(DATA_DIR, "palomar", "v2", "v21_beatriz_tests.json"))
        # Point 1: All-635 NB2 dust/depth/sky with ZERO plates removed
        p1 = v21["point1_all635_nb2_no_removal"]["all_plates_dust_comp_sky"]
        self.assertAlmostEqual(p1["irr_full_shadow"], 1.0275, places=3)
        self.assertGreater(p1["p_approx_2sided"], 0.50)
        # Point 2: Unattenuated empirical-density MLE
        p2 = v21["point2_unattenuated_within_mle"]["resolved_6_central_empirical_density"]
        self.assertAlmostEqual(p2["rho_mle_unattenuated"], 0.9675, places=3)
        self.assertLess(p2["ci95_profile_likelihood"][0], 1.0)
        self.assertGreater(p2["ci95_profile_likelihood"][1], 1.0)
        # Point 3: RA 100-250, Dec > 3 footprint has exactly 2 shadowed plates
        p3 = v21["point3_v25_footprint_RA100_250_Decgt3"]
        self.assertEqual(p3["v25_plate_center_level"]["pooled"]["support_plates"], 2)
        self.assertGreater(p3["v25_2plate_permutation_p_all"], 0.05)
        # Point 7: D9 within GOOD plates matches unfiltered catalog (0.58) and emp MLE spans 1.0
        self.assertAlmostEqual(p3["d9_good_quality_plates_only"]["pooled"]["ratio"], 0.5817, places=3)
        d9_mle = v21["point7_ml_decile_audit"]["d9_empirical_density_within_mle"]
        self.assertAlmostEqual(d9_mle["rho_mle_unattenuated"], 0.7354, places=3)
        self.assertGreater(d9_mle["ci95_profile_likelihood"][1], 1.0)

    def test_harvard_and_heidelberg_v21_invariants(self):
        arc = load_json(os.path.join(DATA_DIR, "v2", "v21_archives_beatriz_audit.json"))
        # Point 5: Star-free MC random-point baselines (0 ATLAS / 0 Gaia stars)
        hmc = arc["harvard_dasch_dr7"]["point5_starfree_mc_baseline"]["exposure_weighted_mc"]
        self.assertAlmostEqual(hmc["ratio"], 0.9575, places=3)
        self.assertLess(hmc["ci95_pair_boot"][0], 1.0)
        self.assertGreater(hmc["ci95_pair_boot"][1], 1.0)
        dmc = arc["heidelberg_hdap"]["point5_starfree_mc_baseline"]
        self.assertAlmostEqual(dmc["single_plate_snr45"]["ratio_obs_over_exp_mc"], 0.9597, places=3)
        self.assertAlmostEqual(dmc["tierA_all"]["ratio_obs_over_exp_mc"], 0.8796, places=3)
        # Point 6: Narrow sub-stellar bins show no deficit
        harv_sub = arc["harvard_dasch_dr7"]["point6_fwhm_strata_raw_all_unmatched"][0]
        self.assertEqual((harv_sub["shadow"], harv_sub["sunlit"]), (39, 40))
        hdap_sub = arc["heidelberg_hdap"]["point6_single_plate_fwhm_strata"][0]
        self.assertGreater(hdap_sub["ratio"], 1.0)
        # Point 4: All 24 unexplained candidates audited individually + leave-out B4447a/b = 4 vs 4
        rows24 = load_csv(os.path.join(DATA_DIR, "hdap", "hdap_24_unexplained_audit.csv"))
        self.assertEqual(len(rows24), 24)
        stamps24 = load_json(os.path.join(DATA_DIR, "hdap", "hdap_all24_stamps.json"))
        self.assertEqual(len(stamps24), 24)
        lb = arc["heidelberg_hdap"]["point4_leave_out_B4447a_B4448b"]["tierA_unexplained_49pairs"]
        self.assertEqual((lb["shadow"], lb["sunlit"]), (4, 4))

    def test_nuclear_ablation_and_weather_invariants(self):
        naw = load_json(os.path.join(DATA_DIR, "palomar", "v2", "nuclear_ablation_weather.json"))
        self.assertEqual(naw["provenance"]["n_pre_sputnik_plates"], 633)
        ab02 = {m["spec_id"]: m for m in naw["ablation_n_vasco"]["US_days_0_2"]["models"]}
        self.assertAlmostEqual(ab02["raw_no_offset"]["nb2_irr"], 1.2621, places=3)
        self.assertAlmostEqual(ab02["offset_only"]["nb2_irr"], 1.1806, places=3)
        self.assertAlmostEqual(ab02["plus_completeness"]["nb2_irr"], 1.0079, places=3)
        self.assertAlmostEqual(ab02["plus_abs_gal_b"]["nb2_irr"], 1.0279, places=3)
        self.assertAlmostEqual(ab02["plus_log1p_ebv"]["nb2_irr"], 1.0205, places=3)
        sc02 = {m["spec_id"]: m for m in naw["ml_probability_weighted_score_sum"]["US_days_0_2"]["models"]}
        self.assertLess(sc02["full_sky_dust"]["quasipoisson_low"], 1.0)
        self.assertGreater(sc02["full_sky_dust"]["quasipoisson_high"], 1.0)
        wm = naw["within_month_completeness_and_weather"]
        self.assertEqual(wm["shared_months_summary"]["n_shared_months"], 9)
        self.assertEqual(wm["shared_months_summary"]["n_positive"], 4)
        self.assertAlmostEqual(wm["fixed_effects_ols"]["exact_ym_all633_unadjusted"]["beta"], 0.0523, places=3)
        self.assertLess(abs(wm["fixed_effects_ols"]["exact_ym_excl_195503_and_195111"]["beta"]), 0.03)
        csv_rows = load_csv(os.path.join(DATA_DIR, "palomar", "v2", "nuclear_ablation.csv"))
        self.assertEqual(len(csv_rows), 36)


class TestRepoHygiene(unittest.TestCase):
    def test_figures_present_and_legacy_archived(self):
        for fn in ("fig1_fits_cutouts.png", "fig2_harvard_v2.png", "fig3_emulsion_trap.png",
                   "fig4_heidelberg_v2.png", "fig5_palomar_v2_ratios.png", "fig6_palomar_red_cutouts_v2.png",
                   "fig7_v21_beatriz_diagnostics.png", "fig8_hdap_all24_stamps.png"):
            fp = os.path.join(REPO_DIR, "figures", fn)
            self.assertTrue(os.path.exists(fp) and os.path.getsize(fp) > 50000, msg=f"Missing/empty {fn}")
        for fn in ("fig2_forest_plot.png", "fig4_heidelberg_twins.png", "fig5_palomar_audit.png", "README.md"):
            self.assertTrue(os.path.exists(os.path.join(REPO_DIR, "figures", "legacy-v1", fn)))

    def test_no_hardcoded_local_user_paths(self):
        needle = "/" + "Users/"
        for root_d, dirs, files in os.walk(REPO_DIR):
            dirs[:] = [d for d in dirs if d not in (".git", "__pycache__", "cache")]
            for fn in files:
                if fn.endswith((".py", ".md", ".cff", ".json", ".txt", ".c", ".csv")):
                    with open(os.path.join(root_d, fn), errors="ignore") as f:
                        txt = f.read()
                    self.assertNotIn(needle, txt, msg=f"Hardcoded local path found in {fn}")

    def test_only_approved_public_emails_present(self):
        allowed = {"me@gautamsharda.com"}
        email_re = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")
        for root_d, dirs, files in os.walk(REPO_DIR):
            dirs[:] = [d for d in dirs if d not in (".git", "__pycache__", "cache")]
            for fn in files:
                if fn.endswith((".py", ".md", ".cff", ".json", ".txt", ".c", ".sha256")):
                    with open(os.path.join(root_d, fn), errors="ignore") as f:
                        txt = f.read()
                    for em in email_re.findall(txt):
                        self.assertIn(em.lower(), allowed, msg=f"Unexpected email {em} in {fn}")


if __name__ == "__main__":
    unittest.main()
