"""Recount archived DASCH pairs and HDAP matches, without new image or catalogue queries."""
import importlib
import json
from collections import Counter
from datetime import datetime, timedelta

import numpy as np
import pandas as pd

from .inputs import DATA, audit
from .resampling import divide, interval, resample_totals

hdap = importlib.import_module("scripts.hdap.01_survey_hdap")
MJD_ZERO = datetime(1858, 11, 17)


def paired_tail(differences, *, excess):
    """Exact one-sided sign-flip probability by convolution over integer differences."""
    target = sum(differences)
    distribution = Counter({0: 1})
    for difference in differences:
        if not difference:
            continue
        following = Counter()
        for total, frequency in distribution.items():
            following[total - difference] += frequency
            following[total + difference] += frequency
        distribution = following
    extreme = sum(n for x, n in distribution.items() if (x >= target if excess else x <= target))
    return extreme / sum(distribution.values())


def paired_estimates(data, *, excess):
    """Paired count ratio, percentile interval and exact directional tail."""
    a, b = data.sum(axis=0)
    num, den = resample_totals(data).T
    low, high, dropped = interval(divide(num, den))
    tail = paired_tail(data[:, 0] - data[:, 1], excess=excess) if a + b else None
    return dict(pairs=len(data), a=a, b=b, ratio=a / b if b else None,
                low=low, high=high, undefined=dropped, paired_tail=tail)


def quiet_controls(clean, tests, counts):
    """Check for replacement controls in the retained records, holding valid pairs fixed."""
    def gap(record):
        return min(abs(tests - pd.Timestamp(record["expdate"][:10]))).days

    def series_date(record):
        return record["series"], record["expdate"][:10]

    retained = [(a, b) for a, b in clean["nuke"] if gap(b) > 10]
    used_dates = {series_date(b) for _, b in retained}
    used_ids = {e["plate_id"] for pair in retained for e in pair}
    # Only the sunlit sides have the requisite geometry. The retained pool
    # is incomplete and already subject to pair-level quality cuts.
    pool = [u for _, u in clean["pre_shadow"]
            if u["expdate"][:10] >= "1945-07-01" and gap(u) > 10
            and series_date(u) not in used_dates and u["plate_id"] not in used_ids]
    exceptions = []
    for a, b in clean["nuke"]:
        if gap(a) > 1 or gap(b) <= 7:
            raise ValueError("The retained pair disagrees with the as-run calendar")
        if gap(b) > 10:
            continue
        options = [u for u in pool if u["patch_id"] == a["patch_id"] and u["series"] == a["series"]
                   and abs(u["year"] - a["year"]) <= 2.5
                   and abs(u["limMagAtlas"] - a["limMagAtlas"]) <= 0.5
                   and 0.5 <= a["T_stars_bright"] / u["T_stars_bright"] <= 2]
        exceptions.append(dict(plate=b["plate_id"], gap_days=gap(b), in_count=counts[a["plate_id"]],
                               out_count=counts[b["plate_id"]], eligible_replacements=len(options)))
    return retained, exceptions


def harvard():
    clean = json.loads((DATA / "clean_pairs_records.json").read_text())
    plan = json.loads((DATA / "hardened_plan.json").read_text())
    candidates = json.loads((DATA / "tier2_skybot_verified.json").read_text())
    tests = pd.to_datetime(audit.load_nuke_dates())
    rows, exceptions, flow = [], [], {}
    all_ids = []
    for arm, pairs in clean.items():
        exposures = [e for pair in pairs for e in pair]
        ids = [e["plate_id"] for e in exposures]
        all_ids.extend(ids)
        raw = Counter(c["plate_id"] for c in candidates[arm])
        if len(set(ids)) != len(ids) or raw != Counter({e["plate_id"]: e["T2_starlike"] for e in exposures}):
            raise ValueError(f"Candidate list disagrees with retained {arm} pairs")
        usable = [c for c in candidates[arm] if not c["asteroid_match_strict"]]
        flow[arm] = dict(planned=len(plan[arm + "_pairs"]), retained=len(pairs),
                         dates=len({e["expdate"][:10] for e in exposures}),
                         patches=len({e["patch_id"] for e in exposures}),
                         airmass_gap_over_035=sum(abs(a["airmass"] - b["airmass"]) > 0.35
                                                  for a, b in pairs if None not in (a["airmass"], b["airmass"])),
                         candidates=len(candidates[arm]), strict_matches=len(candidates[arm]) - len(usable))
        counts = Counter(c["plate_id"] for c in usable)
        selections = {"as_run": (pairs, counts)}
        balanced = [(a, b) for a, b in pairs if abs(a["airmass"] - b["airmass"]) <= 0.35]
        selections["airmass_gap_le_035"] = balanced, counts
        selections["matched_stars"] = pairs, {e["plate_id"]: e["T_stars_bright"] for e in exposures}
        if arm == "pre_shadow":
            narrow = Counter(c["plate_id"] for c in usable
                             if 0.55 <= c["fwhm"] / c["med_fwhm"] <= 1.85)
            selections["narrow_width"] = pairs, narrow
            selections["shadow_limit_16.5"] = [pair for pair in pairs if pair[0]["limMagAtlas"] >= 16.5], counts
            selections["both_limit_16.5"] = [(a, b) for a, b in pairs
                                              if min(a["limMagAtlas"], b["limMagAtlas"]) >= 16.5], counts
            selections["geocentric_cut"] = [pair for pair in pairs if pair[0]["sep_max"] < 8], counts
            selections["grid_15_geocentric"] = [(a, b) for a, b in pairs
                                                  if int(a["patch_id"].split("_")[1]) % 15 == 0
                                                  and a["sep_max"] < 8], counts
            selections["before_skybot"] = pairs, raw
            selections["no_bit25"] = pairs, Counter(c["plate_id"] for c in usable if not c["bit25"])
            selections["faint_flagged"] = pairs, {e["plate_id"]: e["FB25_sharp_round"] for e in exposures}
        if arm == "nuke":
            quiet, exceptions = quiet_controls(clean, tests, counts)
            selections["quiet_gt10_no_rematch"] = quiet, counts
        for selection, (selected, counter) in selections.items():
            data = np.array([[counter[a["plate_id"]], counter[b["plate_id"]]] for a, b in selected])
            rows.append(dict(arm=arm, selection=selection, **paired_estimates(data, excess=arm == "nuke")))
    summary = dict(records=len(all_ids), distinct_plate_ids=len(set(all_ids)), flow=flow,
                   quiet_exceptions=exceptions)
    return pd.DataFrame(rows), summary


def shutter(plate):
    start = datetime.fromisoformat(plate["start_iso"])
    end = datetime.fromisoformat(plate["end_iso"])
    rollover = end < start and end.date() == start.date()
    if rollover:
        end += timedelta(days=1)
    if end <= start:
        raise ValueError(f"Unusable timestamps for {plate['plateid']}")
    return start, end, rollover


def shutter_status(plate, start, end):
    """Reapply the selection geometry at both shutter endpoints and their midpoint."""
    epochs = [start, start + (end - start) / 2, end]
    checks = [hdap.geo_shadow_check(plate["ra"], plate["dec"], (t - MJD_ZERO).total_seconds() / 86400 + 2400000.5)
              for t in epochs]
    if all(dark for dark, _, _ in checks):
        return "IN_SHADOW"
    if all(not dark and sep > 20 for dark, sep, _ in checks):
        return "SUNLIT"
    return "BOUNDARY"


def timing(plan, keys):
    """Report all planned twins. Candidate records only identify part of the retained sample."""
    test_mjd = pd.to_datetime(audit.load_nuke_dates()).to_julian_date() - 2400000.5
    for arm, sides in [("shadow_pairs", ["shadow", "sunlit"]), ("nuke_pairs", ["in_nuke", "out_nuke"])]:
        for pair in plan[arm]:
            for side in sides:
                a, b = pair[side]["a"], pair[side]["b"]
                key = a["plateid"] + "_" + b["plateid"]
                start_a, end_a, roll_a = shutter(a)
                start_b, end_b, roll_b = shutter(b)
                mid_a = start_a + (end_a - start_a) / 2
                mid_b = start_b + (end_b - start_b) / 2
                mjd_a = (mid_a - MJD_ZERO).total_seconds() / 86400
                mjd_b = (mid_b - MJD_ZERO).total_seconds() / 86400
                distance = min(abs(mjd_a - test_mjd)) if arm == "nuke_pairs" else None
                status_a = shutter_status(a, start_a, end_a)
                status_b = shutter_status(b, start_b, end_b)
                overlap = max(0, (min(end_a, end_b) - max(start_a, start_b)).total_seconds())
                yield dict(pair=pair["pair_id"], side=side, key=key, has_candidate=key in keys,
                           rollover=roll_a or roll_b, mid_a=mid_a, mid_b=mid_b,
                           shift_a_s=round((mjd_a - a["mjd"]) * 86400),
                           shift_b_s=round((mjd_b - b["mjd"]) * 86400),
                           status_a=status_a, status_b=status_b,
                           geometry_changed=(status_a != a["status"] or status_b != b["status"]),
                           window_changed=((side == "in_nuke" and distance > 1.5)
                                           or (side == "out_nuke" and distance <= 10)),
                           listed_a_min=a["exp_min"], listed_b_min=b["exp_min"],
                           span_a_s=(end_a - start_a).total_seconds(), span_b_s=(end_b - start_b).total_seconds(),
                           overlap_s=overlap, test_distance_days=distance)


def overlap_bounds(times, retained):
    """Possible summed shutter seconds given paired selection and the candidate-bearing pairs."""
    known = times.groupby("pair").has_candidate.transform("any")
    for side, group in times.groupby("side"):
        fixed = group.loc[known.loc[group.index], "overlap_s"]
        other = group.loc[~known.loc[group.index], "overlap_s"]
        vacancies = retained[side] - len(fixed)
        if not 0 <= vacancies <= len(other):
            raise ValueError(f"Inconsistent retained count for {side}")
        yield dict(side=side, planned=len(group), retained=retained[side], known_pairs=len(fixed),
                   minimum_s=fixed.sum() + other.nsmallest(vacancies).sum(),
                   maximum_s=fixed.sum() + other.nlargest(vacancies).sum())


def passes_extra_cuts(candidate):
    return (candidate["sep_ab"] <= 2.5
            and candidate["fwhm_a"] >= 0.60 * candidate["med_fwhm_a"]
            and candidate["fwhm_b"] >= 0.60 * candidate["med_fwhm_b"]
            and max(candidate["snr_a"], candidate["snr_b"]) <= 2.5 * min(candidate["snr_a"], candidate["snr_b"]))


def paired_twins(times, candidates, sides, n_pairs):
    """A retained comparison absent from the inclusive candidate file has two zeros.

    Reconstruct the unordered count vectors without inferring which zero-count
    observations survived quality cuts. Only counts can use this shortcut.
    """
    by_key = times.set_index("key")
    arm = [c for c in candidates if by_key.at[c["key"], "side"] in sides]
    observed_pairs = sorted({by_key.at[c["key"], "pair"] for c in arm})
    for label, subset in [("A", [c for c in arm if c["is_tierA"]]), ("B_inclusive", arm)]:
        missing = [c for c in subset if c["class"] == "UNEXPLAINED_TWIN_FLASH"]
        for selection, selected in [("all", subset), ("unexplained", missing),
                                    ("unexplained_extra", filter(passes_extra_cuts, missing))]:
            counts = Counter((by_key.at[c["key"], "pair"], by_key.at[c["key"], "side"]) for c in selected)
            values = np.zeros((n_pairs, 2), dtype=int)
            for i, pair in enumerate(observed_pairs):
                values[i] = [counts[pair, side] for side in sides]
            yield dict(arm=sides[0], tier=label, selection=selection,
                       **paired_estimates(values, excess=sides[0] == "in_nuke"))


def heidelberg():
    base = DATA / "hdap"
    plan = json.loads((base / "hdap_twin_plan.json").read_text())
    candidates = json.loads((base / "hdap_verified_candidates.json").read_text())
    raw = json.loads((base / "hdap_results_raw.json").read_text())
    times = pd.DataFrame(timing(plan, {c["key"] for c in candidates}))
    if not times.key.is_unique or not {c["key"] for c in candidates}.issubset(times.key):
        raise ValueError("Twin candidate keys must each map to one planned exposure")
    rows, retained, comparisons = [], {}, []
    for arm, sides in [("hdap_shadow", ["shadow", "sunlit"]), ("hdap_nuke", ["in_nuke", "out_nuke"])]:
        summary = raw[arm]["Tier A [STRICT] Twin Coincidences"]
        for letter, side in zip("AB", sides):
            retained[side] = summary["n_pairs"]
            group = [c for c in candidates if c["arm"] == arm and c["side"] == letter]
            if len(group) != raw[arm]["Tier B [DEEP] Twin Coincidences"]["sum_" + letter]:
                raise ValueError("Tier B candidates and archived totals disagree")
            if set(c["key"] for c in group) != set(times.loc[(times.side == side) & times.has_candidate, "key"]):
                raise ValueError("Candidate side disagrees with the twin plan")
            if sum(c["is_tierA"] for c in group) != summary["sum_" + letter]:
                raise ValueError("Tier A candidates and archived totals disagree")
            for tier in ("A", "B_only"):
                selected = [c for c in group if c["is_tierA"] == (tier == "A")]
                missing = [c for c in selected if c["class"] == "UNEXPLAINED_TWIN_FLASH"]
                rows.append(dict(side=side, tier=tier, twins=summary["n_pairs"], matches=len(selected),
                                 unexplained=len(missing), passing=sum(map(passes_extra_cuts, selected)),
                                 passing_unexplained=sum(map(passes_extra_cuts, missing))))
        comparisons.extend(paired_twins(times, candidates, sides, summary["n_pairs"]))
    return pd.DataFrame(rows), times, pd.DataFrame(overlap_bounds(times, retained)), pd.DataFrame(comparisons)
