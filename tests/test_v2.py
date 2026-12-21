"""Regressions for corrected endpoints using synthetic cases and the public archive."""
import unittest

import numpy as np
import pandas as pd

from scripts.v2 import archives, geometry, nuclear, shadow
from scripts.v2.resampling import DRAWS


class PalomarComparisons(unittest.TestCase):
    def test_elapsed_window_includes_detonation_and_excludes_72_hours(self):
        shots = pd.to_datetime(["1955-03-01 18:00:00"])
        starts = shots[0] + pd.to_timedelta([-1, 0, 72 * 3600 - 1, 72 * 3600], unit="s")
        np.testing.assert_array_equal(nuclear.elapsed_window(starts, shots), [False, True, True, False])

    def test_scores_follow_coordinates_and_log_dates(self):
        old = pd.DataFrame({"ra": [1., 2.], "dec": [10., 20.], "obs_date": ["1951-01-01", "1951-01-02"]})
        release = old.iloc[::-1].assign(prob=[0.8, 0.2])
        self.assertEqual(nuclear.transfer_scores(old, release).prob.tolist(), [0.2, 0.8])
        with self.assertRaises(ValueError):
            nuclear.transfer_scores(old, release.assign(obs_date="1951-01-01"))
        with self.assertRaises(ValueError):
            nuclear.transfer_scores(old.iloc[[0, 0]], release)

    def test_mean_obscuration_across_exposure(self):
        directions = np.array([[1., 0., 0.], [0., 1., 0.]])
        sun = np.array([[-1.5e8, 0., 0.], [1.5e8, 0., 0.]])
        fractions = geometry.shadow_fraction(directions, sun, np.zeros_like(sun))
        np.testing.assert_allclose(fractions, [0.5, 0.0])

    def test_only_pooled_contrast_includes_full_and_zero_yield_fields(self):
        plates = pd.DataFrame({"night": [1, 2, 3]}, index=["full", "partial", "empty"])
        points = pd.DataFrame({"Name": ["full", "partial", "partial"], "dark": [1., 1., 0.]})
        controls = pd.DataFrame({"Name": ["full", "full", "partial", "partial", "empty", "empty"],
                                 "dark": [1., 1., 1., 0., 0., 0.]})
        table = shadow.plate_totals(plates, points, controls)
        pooled = shadow.summarize(table, within=False, bootstrap=False)
        within = shadow.summarize(table, within=True, bootstrap=False)
        self.assertEqual((pooled["plates"], pooled["observed"], pooled["expected"]), (3, 2, 1.5))
        self.assertEqual((within["plates"], within["observed"], within["expected"]), (1, 1, 1))
        table.loc["partial", "dark_controls"] = 0.066
        self.assertTrue(shadow.partial_plates(table).loc["partial"])
        self.assertFalse(shadow.resolved_plates(table).loc["partial"])


class ArchiveComparisons(unittest.TestCase):
    def test_quiet_control_sensitivity(self):
        rows, summary = archives.harvard()
        comparisons = rows[rows.arm == "nuke"].set_index("selection")
        self.assertEqual(len(summary["quiet_exceptions"]), 5)
        self.assertEqual(comparisons.loc["as_run", ["pairs", "a", "b"]].tolist(), [40, 12, 10])
        strict = comparisons.loc["quiet_gt10_no_rematch"]
        self.assertEqual((strict.pairs, strict.a, strict.b, strict.paired_tail), (35, 8, 2, 0.125))

    def test_twin_rollovers_and_undefined_ratios(self):
        twins, times, _, comparisons = archives.heidelberg()
        midnight = times[times.rollover]
        self.assertEqual(len(midnight), 7)
        self.assertTrue(midnight.overlap_s.gt(0).all())
        self.assertTrue(midnight[["shift_a_s", "shift_b_s"]].eq(43200).all().all())
        self.assertFalse(times[["geometry_changed", "window_changed"]].any().any())
        self.assertEqual(times.set_index("key").at["B7662a_B7663b", "overlap_s"], 1670)
        self.assertEqual(twins.groupby("tier").passing_unexplained.sum().to_dict(), {"A": 0, "B_only": 1})
        strict = comparisons.query("tier == 'A' and selection == 'unexplained_extra'")
        self.assertEqual(strict.pairs.tolist(), [50, 7])
        self.assertTrue(strict.ratio.isna().all())
        self.assertTrue(strict.undefined.eq(DRAWS).all())
