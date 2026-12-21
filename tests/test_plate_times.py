import importlib.util
import json
import unittest
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def load_module(name, relative_path):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


pal = load_module("pal", "scripts/palomar/02_audit_palomar_setR.py")
hdap = load_module("hdap", "scripts/hdap/exposure_overlap.py")


class ArchiveTimeTests(unittest.TestCase):
    def test_decimal_minutes_even_below_sixty(self):
        self.assertEqual(
            pal.parse_stsci_ut("1953-01-09T06:50:00."),
            datetime(1953, 1, 9, 6, 30, tzinfo=timezone.utc),
        )

    def test_08L9_and_late_night(self):
        self.assertEqual(
            pal.parse_stsci_ut("1953-01-09T06:67:00."),
            datetime(1953, 1, 9, 6, 40, 12, tzinfo=timezone.utc),
        )
        self.assertEqual(
            pal.parse_stsci_ut("1953-01-09T23:99:00."),
            datetime(1953, 1, 9, 23, 59, 24, tzinfo=timezone.utc),
        )

    def test_malformed_is_not_silently_truncated(self):
        for bad in ("1953-01-09T06:100", "1953-01-09T24:00", "1953-01-09T06:67:33"):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                pal.parse_stsci_ut(bad)

    def test_archive_cardinality_and_08L9_metadata(self):
        rows = pal.parse_plate_list()
        self.assertEqual(len(rows), 937)
        lead = next(p for p in rows if p["plateID"] == "08L9")
        self.assertEqual(lead["dt"].isoformat(), "1953-01-09T06:40:12+00:00")


class TwinTimeTests(unittest.TestCase):
    def test_same_date_midnight_fix(self):
        a = dict(start_iso="1953-01-09T23:00:00", end_iso="1953-01-09T00:00:00")
        b = dict(start_iso="1953-01-09T23:00:12", end_iso="1953-01-10T00:00:12")
        shared, fraction, rollover = hdap.common_shutter(a, b)
        self.assertTrue(rollover)
        self.assertEqual(shared, 3588)
        self.assertAlmostEqual(fraction, 3588 / 3600)

    def test_different_hours_still_do_not_overlap(self):
        a = dict(start_iso="1953-01-09T01:00:00", end_iso="1953-01-09T02:00:00")
        b = dict(start_iso="1953-01-09T03:00:00", end_iso="1953-01-09T03:50:00")
        self.assertEqual(hdap.common_shutter(a, b), (0, 0, False))

    def test_archived_pair_is_not_exactly_simultaneous(self):
        plan = json.loads((ROOT / "data/hdap/hdap_twin_plan.json").read_text())
        match = next(
            p for p in plan["nuke_pairs"] if p["out_nuke"]["a"]["plateid"] == "B7662a"
        )
        shared, _, _ = hdap.common_shutter(
            match["out_nuke"]["a"], match["out_nuke"]["b"]
        )
        self.assertEqual(shared, 1670)


class CheckedResultTests(unittest.TestCase):
    def test_full_shadow_and_most_influential_plate(self):
        t = json.loads((ROOT / "data/palomar/v2/shadow.json").read_text())
        r = t["vasco_exposure_integrated"]["raw"]
        self.assertEqual(r["pooled"]["N"], 107875)
        self.assertEqual(r["pooled"]["controls"], 63500)
        self.assertAlmostEqual(r["pooled"]["ratio"], 0.580445, places=5)
        self.assertAlmostEqual(r["matched"]["loo_max"][1], 1.121001, places=5)
        self.assertEqual(r["matched"]["loo_max"][0], "XE415")

    def test_adjusted_and_sunlit_count_model(self):
        t = json.loads((ROOT / "data/palomar/v2/nuclear.json").read_text())[
            "us_hill_post"
        ]
        self.assertEqual(t["n"]["in_plates"] + t["n"]["out_plates"], 633)
        self.assertAlmostEqual(t["adj_raw"]["nb_rr"], 1.00856, places=5)
        self.assertAlmostEqual(
            t["sunlit_plate_sensitivity"]["adj_raw"]["nb_rr"], 1.025697, places=5
        )


if __name__ == "__main__":
    unittest.main()
