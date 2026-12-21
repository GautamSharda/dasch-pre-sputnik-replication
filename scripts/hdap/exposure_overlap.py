#!/usr/bin/env python3
"""Audit recorded common shutter time without changing archived pair membership."""

import json
from collections import Counter
from datetime import datetime, timedelta, timezone
from pathlib import Path


def interval(record):
    """Return a positive UTC interval and whether a same-date end rolled past midnight."""

    def parse(key):
        t = datetime.fromisoformat(record[key].replace("Z", "+00:00"))
        return (
            t.replace(tzinfo=timezone.utc)
            if t.tzinfo is None
            else t.astimezone(timezone.utc)
        )

    start, end = parse("start_iso"), parse("end_iso")
    rollover = end < start and end.date() == start.date()
    if rollover:
        end += timedelta(days=1)
    seconds = (end - start).total_seconds()
    if not 0 < seconds <= 25000:
        raise ValueError(
            f"Invalid HDAP shutter interval for {record.get('plateid', '?')}"
        )
    return start, end, rollover


def common_shutter(a, b):
    a0, a1, ar = interval(a)
    b0, b1, br = interval(b)
    shared = max(0.0, (min(a1, b1) - max(a0, b0)).total_seconds())
    shortest = min((a1 - a0).total_seconds(), (b1 - b0).total_seconds())
    return shared, shared / shortest, ar or br


def morphology_postfilter(row):
    return (
        row["sep_ab"] <= 2.5
        and row["fwhm_a"] >= 0.6 * row["med_fwhm_a"]
        and row["fwhm_b"] >= 0.6 * row["med_fwhm_b"]
        and min(row["snr_a"], row["snr_b"]) > 0
        and max(row["snr_a"], row["snr_b"]) <= 2.5 * min(row["snr_a"], row["snr_b"])
    )


def main():
    root = Path(__file__).resolve().parents[2] / "data" / "hdap"
    plan = json.loads((root / "hdap_twin_plan.json").read_text())
    results = []
    for arm, matches in plan.items():
        for match in matches:
            for name, pair in match.items():
                if not isinstance(pair, dict) or not {"a", "b"} <= pair.keys():
                    continue
                a, b = pair["a"], pair["b"]
                raw_a0, raw_a1 = map(
                    datetime.fromisoformat, (a["start_iso"], a["end_iso"])
                )
                raw_b0, raw_b1 = map(
                    datetime.fromisoformat, (b["start_iso"], b["end_iso"])
                )
                naive = (min(raw_a1, raw_b1) - max(raw_a0, raw_b0)).total_seconds()
                shared, share, rollover = common_shutter(a, b)
                results.append(
                    dict(
                        arm=arm,
                        side=name,
                        a=a["plateid"],
                        b=b["plateid"],
                        naive_nonoverlap=bool(naive <= 0),
                        rollover=rollover,
                        shared_s=shared,
                        shorter_overlap_fraction=share,
                    )
                )
    candidates = json.loads((root / "hdap_verified_candidates.json").read_text())
    tier_a = Counter(c["class"] for c in candidates if c["is_tierA"])
    strict = Counter(
        c["class"] for c in candidates if c["is_tierA"] and morphology_postfilter(c)
    )
    tier_b_only = [
        dict(plate_a=c["plate_a"], plate_b=c["plate_b"], snr_joint=c["snr_j"])
        for c in candidates
        if not c["is_tierA"]
        and c["class"] == "UNEXPLAINED_TWIN_FLASH"
        and morphology_postfilter(c)
    ]
    print(
        json.dumps(
            dict(
                inputs="Archived pre-QC plan and final candidate table; no new selection made.",
                pairs=results,
                tier_a=dict(tier_a),
                strict=dict(strict),
                tier_b_only_unexplained=tier_b_only,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
