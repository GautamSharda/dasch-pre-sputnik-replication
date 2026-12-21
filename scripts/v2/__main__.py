"""Rebuild the v2 tables from checked public inputs, or verify the committed results."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from . import archives, inputs, nuclear, shadow
from .resampling import DRAWS, SEED

OUTPUT = inputs.DATA / "v2"


def tables():
    sample = inputs.load()
    rates, models, omissions, flags = nuclear.models(sample)
    crosswalk = sample.plates[["plateID", "ut", "old_start", "log_start", "start", "mid", "exp",
                               "time_source", "exp_source", "n_r", "n_unique", "n"]].join(flags)
    crosswalk["in_log_window"] = sample.plates.log_start.dt.normalize().isin(inputs.CALENDAR)
    crosswalk["in_corrected_window"] = sample.plates.corrected.dt.normalize().isin(inputs.CALENDAR)
    crosswalk["represented"] = sample.plates.start.notna()
    shadow_rows, influence, stamps, hosts = shadow.run(sample)
    harvard, records = archives.harvard()
    twins, times, overlaps, comparisons = archives.heidelberg()
    summary = dict(bootstrap_draws=DRAWS, bootstrap_seed=SEED, harvard=records,
                   density_training_plates=hosts, palomar=sample.summary,
                   changed_72h=int((flags.US_days_0_2 != flags.US_hours_0_72).sum()))
    return summary, {
        "plates": crosswalk.reset_index(), "calendar": nuclear.calendars(sample),
        "rates": rates, "models": models, "campaigns": omissions, "legacy_ml": nuclear.legacy_scores(sample),
        "shadow": shadow_rows, "influence": influence, "cutouts": stamps,
        "harvard": harvard, "twins": twins, "shutters": times, "overlaps": overlaps,
        "coincidences": comparisons,
    }


def write_tables(directory):
    summary, results = tables()
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    for name, table in results.items():
        table.to_csv(directory / f"{name}.csv", index=False, float_format="%.9g")


def check(directory):
    if json.loads((directory / "summary.json").read_text()) != json.loads((OUTPUT / "summary.json").read_text()):
        raise ValueError("Summary differs")
    if {p.name for p in directory.glob("*.csv")} != {p.name for p in OUTPUT.glob("*.csv")}:
        raise ValueError("Unexpected or missing tables")
    for path in sorted(directory.glob("*.csv")):
        pd.testing.assert_frame_equal(pd.read_csv(OUTPUT / path.name), pd.read_csv(path),
                                      rtol=1e-5, atol=1e-7, obj=path.name)
    print("Verified summary and all v2 tables.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="download missing inputs at pinned commits")
    parser.add_argument("--check", action="store_true", help="compare to the archived tables without updating them")
    args = parser.parse_args()
    inputs.prepare(args.fetch)
    with TemporaryDirectory() as scratch:
        directory = Path(scratch)
        write_tables(directory)
        if args.check:
            check(directory)
        else:
            OUTPUT.mkdir(parents=True, exist_ok=True)
            for path in directory.iterdir():
                (OUTPUT / path.name).write_bytes(path.read_bytes())
            print("Wrote", OUTPUT)


if __name__ == "__main__":
    main()
