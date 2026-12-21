"""Offline regressions for the archived POSS-I E inputs."""
import importlib
import json
import subprocess
import sys
import unittest
from pathlib import Path

audit = importlib.import_module("scripts.palomar.02_audit_palomar_setR")


class PlateLogTests(unittest.TestCase):
    def test_hundredths_on_both_sides_of_sixty(self):
        for field, expected in [
            ("00", "06:00:00"), ("05", "06:03:00"), ("50", "06:30:00"),
            ("60", "06:36:00"), ("67", "06:40:12"), ("99", "06:59:24"),
        ]:
            with self.subTest(field=field):
                stamp = audit.parse_possi_time(f"1953-01-09T06:{field}:00.")
                self.assertEqual(stamp.isoformat(), f"1953-01-09T{expected}+00:00")
        self.assertEqual(audit.parse_possi_time("1951-06-28T07:00").hour, 7)

    def test_invalid_log_fields_fail_visibly(self):
        for raw in ("1953-01-09T06:5", "1953-01-09T06:67:42", "1953-01-09T25:00", "bad"):
            with self.assertRaises(ValueError):
                audit.parse_possi_time(raw)

    def test_log_and_legacy_modes(self):
        plates = audit.parse_plate_list(archived_csv=True)
        self.assertEqual(len(plates), 937)
        self.assertEqual(sum(int(p["ut"][14:16]) >= 60 for p in plates), 360)
        target = next(p for p in plates if p["plateID"] == "08L9")
        self.assertEqual(target["region"], "XE422")
        self.assertEqual(target["dt"].isoformat(), "1953-01-09T06:40:12+00:00")
        old = audit.parse_possi_time(target["ut"], legacy_clock=True)
        self.assertEqual(old.isoformat(), "1953-01-09T07:07:00+00:00")
        self.assertNotIn("1945-07-01", audit.load_nuke_dates())

    def test_boundary_and_multiple_boxes_across_ra_zero(self):
        a, b = {"ra": 359.0, "dec": 0}, {"ra": 0.5, "dec": 0}
        hits = audit.plate_matches(0, 3.35, [a, b])
        self.assertEqual([p for distance, p in hits], [b, a])
        self.assertEqual(audit.plate_matches(0, 3.36, [a, b]), [])

    def test_set_r_audit_against_frozen_baseline(self):
        archived = json.loads((Path(audit.BASE) / "palomar_audit_results.json").read_text())
        for options, ratio, count in [
            (["--legacy-clock"], archived["shadow"]["naive_rr"], archived["shadow"]["observed_in_shadow"]),
            ([], 1.967, 63),
        ]:
            result = subprocess.check_output([sys.executable, audit.__file__, *options], text=True)
            self.assertIn("ambiguous=2255, unassigned=1", result)
            self.assertIn("IRR=0.880", result)
            self.assertIn(f"{count} / 5398", result)
            self.assertIn(f"Naive RR = {ratio:.3f}", result)
            if options:
                self.assertIn("p_def = 0.9307", result)
