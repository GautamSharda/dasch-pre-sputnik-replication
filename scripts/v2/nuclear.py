"""The historical date endpoints and the plate-count models use different risk sets."""
from zipfile import ZipFile

import numpy as np
import pandas as pd
import statsmodels.api as sm
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree

from .inputs import CACHE, CALENDAR, WINDOW, audit, vectors
from .resampling import divide, interval, resample_totals


def dates_around(shots, offsets):
    days = pd.DatetimeIndex(shots).normalize()
    return {d + pd.Timedelta(days=k) for d in days for k in offsets}


def calendar_rows(plates, clock, window, counts=None):
    """A day is observed iff an eligible plate exists, even when its count is zero."""
    day = plates[clock].dt.normalize()
    daily = pd.DataFrame(index=CALENDAR)
    daily["days"] = 1
    daily["plates"] = day.value_counts().reindex(CALENDAR, fill_value=0)
    daily["observed"] = daily.plates.gt(0).astype(int)
    endpoints = [("schedule", "observed", "days")]
    if counts:
        daily["count"] = plates[counts].groupby(day).sum().reindex(CALENDAR, fill_value=0)
        daily["positive"] = daily["count"].gt(0).astype(int)
        endpoints.extend([("calendar", "positive", "days"), ("conditional", "positive", "observed"),
                          ("per_plate", "count", "plates")])

    # Resample the full sequence of calendar months, including those without plates.
    inside = daily.index.isin(window)
    by_arm = pd.concat([daily.mul(mask, axis=0) for mask in (inside, ~inside)], axis=1,
                       keys=["in", "out"])
    totals = by_arm.sum()
    monthly = by_arm.groupby(daily.index.to_period("M")).sum()
    boot = pd.DataFrame(resample_totals(monthly), columns=monthly.columns)
    for endpoint, numerator, denominator in endpoints:
        a, b = ("in", numerator), ("in", denominator)
        c, d = ("out", numerator), ("out", denominator)
        estimates = divide(divide(boot[a], boot[b]), divide(boot[c], boot[d]))
        low, high, dropped = interval(estimates)
        yield dict(endpoint=endpoint, in_num=totals[a], in_den=totals[b], out_num=totals[c],
                   out_den=totals[d], ratio=(totals[a] / totals[b]) / (totals[c] / totals[d]),
                   low=low, high=high, undefined=dropped)


def calendars(sample):
    local = dates_around(audit.load_nuke_dates(), [-1, 0, 1])
    published = sample.daily.index[sample.daily[WINDOW] == 1]
    north = sample.plates[sample.plates.dec >= -3.5]
    represented = north[north.start.notna()]
    rows = []
    for clock in ("log_start", "corrected"):
        for name, plates, counts, calendar, dates in [
            ("all_log", sample.log, None, "repository", local),
            ("set_r", north, "n_r", "repository", local),
            ("set_r_unique", north, "n_unique", "repository", local),
            ("set_r", north, "n_r", "published", published),
            ("full_zero_filled", north, "n", "published", published),
            ("full_represented", represented, "n", "published", published),
        ]:
            for row in calendar_rows(plates, clock, dates, counts):
                rows.append(dict(sample=name, clock=clock, window=calendar, **row))
    return pd.DataFrame(rows)


def transfer_scores(older, release):
    """Replace scores only after a bijective match within one milliarcsecond on the same log date."""
    distance, idx = cKDTree(vectors(release.ra, release.dec)).query(vectors(older.ra, older.dec))
    if (len(older) != len(release) or len(np.unique(idx)) != len(older)
            or distance.max() > np.radians(0.001 / 3600)
            or not np.array_equal(older.obs_date, release.obs_date.to_numpy()[idx])):
        raise ValueError("Strict-date rows must match one-to-one by position and date")
    return older.assign(prob=release.prob.to_numpy()[idx])


def legacy_scores(sample):
    """Replay the strict-date diagnostics using each public score lineage separately."""
    with ZipFile(CACHE / "scored_catalog.zip") as archive, archive.open("scored_catalog.csv") as source:
        older = pd.read_csv(source, usecols=["obs_date", "ra", "dec", "prob"])
    release = sample.catalog.rename(columns={"RA": "ra", "Dec": "dec"}).copy()
    release["obs_date"] = release.Name.map(sample.plates.date)
    strict = pd.read_csv(CACHE / "poss_i_observing_dates_strict.csv", parse_dates=["obs_date"])
    dates = pd.DatetimeIndex(strict.obs_date)
    older = older[pd.to_datetime(older.obs_date).isin(dates)]
    release = release[pd.to_datetime(release.obs_date).isin(dates)]
    rescored = transfer_scores(older, release)
    tests = pd.read_csv(CACHE / "nuclear_tests_1949_1957.csv")
    inside = dates.isin(dates_around(tests.loc[tests.Country == "USA", "Date"], [-1, 0, 1]))
    rows = []
    for label, use in [("distributed_zip", older), ("release_scores_log_dates", rescored)]:
        day = pd.to_datetime(use.obs_date)
        values = use.prob.groupby(day).sum().reindex(dates, fill_value=0).to_numpy()
        # The upstream permutation exchanges all date labels, keeping the window size.
        rng = np.random.default_rng(42)
        observed = values[inside].sum()
        exceed = sum(values[rng.choice(len(values), inside.sum(), replace=False)].sum() >= observed
                     for _ in range(10000))
        d9 = use[pd.qcut(use.prob.rank(method="first"), 10, labels=False) == 9]
        # Historical decile code uses a fixed geocentric cone at 08 UT per date.
        jd = pd.DatetimeIndex(d9.obs_date).to_julian_date() + 8 / 24
        sun = np.array([audit.sun_unit_vec_eci(t) for t in jd])
        cos_sep = (-sun * vectors(d9.ra, d9.dec)).sum(axis=1)
        rows.append(dict(input=label, candidates=len(use), positive=use.obs_date.nunique(),
                         in_days=inside.sum(), out_days=(~inside).sum(), in_score=observed,
                         out_score=values[~inside].sum(),
                         ratio=values[inside].mean() / values[~inside].mean(),
                         permutation_p=(1 + exceed) / 10001,
                         d9_n=len(d9), d9_shadow=(cos_sep > np.cos(np.deg2rad(8.50))).sum()))
    return pd.DataFrame(rows)


def elapsed_window(starts, shots):
    delta = np.asarray(starts)[:, None] - np.asarray(shots)[None, :]
    return ((delta >= np.timedelta64(0, "h")) & (delta < np.timedelta64(72, "h"))).any(axis=1)


def design(plates, specification):
    sky = SkyCoord(plates.ra_c.to_numpy(), plates.dec_c.to_numpy(), unit="deg")
    season = 2 * np.pi * (plates.start.dt.dayofyear - 1) / 365.25
    predictors = pd.DataFrame({"depth": plates.completeness, "sin": np.sin(season),
                               "cos": np.cos(season)}, index=plates.index)
    if specification == "year_factors":
        predictors["sin_ra"] = np.sin(sky.ra.rad)
        predictors["cos_ra"] = np.cos(sky.ra.rad)
        predictors["dec"] = sky.dec.deg
        predictors["dec_squared"] = sky.dec.deg**2
        predictors["galactic"] = abs(sky.galactic.b.deg)
        predictors["log_width"] = np.log(plates.fwhm_arcsec)
        years = pd.get_dummies(plates.start.dt.year, prefix="year", drop_first=True, dtype=float)
        predictors = predictors.join(years)
    else:
        predictors["galactic"] = abs(np.sin(sky.galactic.b.rad))
        predictors["ecliptic"] = abs(np.sin(sky.barycentricmeanecliptic.lat.rad))
        predictors["declination"] = np.sin(sky.dec.rad)
        predictors["dust"] = np.log1p(plates.ebv_plate)
        predictors["year"] = plates.start.dt.year
        predictors["width"] = plates.fwhm_arcsec
    predictors["galactic_squared"] = predictors.galactic**2
    return sm.add_constant((predictors - predictors.mean()) / predictors.std())


def fit(plates, inside, *, poisson=False, specification="sky_dust"):
    """Log mean model with a fixed exposure offset and a calendar-month sandwich."""
    x = design(plates, specification)
    x["inside"] = np.asarray(inside, dtype=float)
    months = plates.start.dt.to_period("M")
    options = dict(cov_type="cluster", cov_kwds={"groups": months.factorize()[0]}, use_t=True)
    offset = np.log(plates.exp / 45)
    if poisson:
        result = sm.GLM(plates.n, x, offset=offset, family=sm.families.Poisson()).fit(**options)
    else:
        result = sm.NegativeBinomial(plates.n, x, offset=offset).fit(
            method="bfgs", disp=False, maxiter=600, **options)
        if not result.mle_retvals["converged"]:
            raise RuntimeError("Negative binomial fit failed to converge")
    low, high = np.exp(result.conf_int().loc["inside"])
    normal = np.exp(result.params["inside"] + np.array([-1, 1]) * 1.959964 * result.bse["inside"])
    return dict(adjusted=np.exp(result.params["inside"]), low=low, high=high,
                normal_low=normal[0], normal_high=normal[1],
                alpha=result.params.get("alpha"), months=months.nunique(),
                exposed_months=months[inside].nunique())


def rate_row(plates, inside):
    a, b = plates[inside], plates[~inside]
    totals = pd.DataFrame(index=plates.index)
    for column, values in plates[["n", "exp", "score"]].assign(plates=1).items():
        totals[f"in_{column}"] = values.where(inside, 0)
        totals[f"out_{column}"] = values.where(~inside, 0)
    blocks = totals.groupby(plates.start.dt.to_period("M")).sum()
    n1, n0, e1, e0, s1, s0, p1, p0 = resample_totals(blocks).T
    low, high, dropped = interval(divide(divide(n1, e1), divide(n0, e0)))
    plate_low, plate_high, _ = interval(divide(divide(n1, p1), divide(n0, p0)))
    score_low, score_high, _ = interval(divide(divide(s1, p1), divide(s0, p0)))
    return dict(in_n=a.n.sum(), out_n=b.n.sum(), in_plates=len(a), out_plates=len(b),
                in_minutes=a.exp.sum(), out_minutes=b.exp.sum(), per_plate=a.n.mean() / b.n.mean(),
                plate_low=plate_low, plate_high=plate_high,
                per_minute=(a.n.sum() / a.exp.sum()) / (b.n.sum() / b.exp.sum()),
                minute_low=low, minute_high=high, undefined=dropped,
                in_score=a.score.sum(), out_score=b.score.sum(), score_per_plate=a.score.mean() / b.score.mean(),
                score_low=score_low, score_high=score_high)


def exposure_flags(sample, plates):
    tests = pd.read_csv(CACHE / "us_shot_times.csv")
    shots = pd.to_datetime(tests.ut_datetime, format="ISO8601", utc=True).dt.tz_localize(None).sort_values()
    starts = plates.start
    days = starts.dt.normalize()
    pacific = pd.Timedelta(hours=8)
    local_days = starts.dt.tz_localize("UTC").dt.tz_convert("America/Los_Angeles").dt.tz_localize(None)
    world = sample.daily.index[sample.daily[WINDOW] == 1]
    windows = {
        "US_days_0_2": days.isin(dates_around(shots, [0, 1, 2])),
        "US_hours_0_72": elapsed_window(starts, shots),
        "US_days_pm1": days.isin(dates_around(shots, [-1, 0, 1])),
        "US_PST_0_2": (starts - pacific).dt.normalize().isin(dates_around(shots - pacific, [0, 1, 2])),
        "US_site_0_2": local_days.dt.normalize().isin(dates_around(tests.local_date_as_listed, [0, 1, 2])),
        "published_pm1": days.isin(world),
    }
    return shots, pd.DataFrame(windows, index=plates.index)


def models(sample):
    plates = sample.plates[sample.plates.start.dt.normalize().isin(CALENDAR)].copy()
    plates["fwhm_arcsec"] = plates.fwhm_arcsec.fillna(plates.fwhm_arcsec.median())
    shots, windows = exposure_flags(sample, plates)
    rates, rows = [], []
    for name, inside in windows.items():
        rates.append(dict(window=name, **rate_row(plates, inside)))
        for spec in ("sky_dust", "year_factors"):
            for family in ("NB2", "Poisson"):
                adjusted = fit(plates, inside, poisson=family == "Poisson", specification=spec)
                rows.append(dict(window=name, family=family, specification=spec, **adjusted))
    # A single-month influence check on the symmetric Poisson comparison.
    keep = plates.start.dt.to_period("M") != "1955-03"
    rows.append(dict(window="US_days_pm1_exclude_195503", family="Poisson", specification="year_factors",
                     **fit(plates[keep], windows.US_days_pm1[keep], poisson=True, specification="year_factors")))
    rates.append(dict(window="US_days_pm1_exclude_195503", **rate_row(plates[keep], windows.US_days_pm1[keep])))
    # Leave out entire runs of US tests, including the gaps between their shots.
    days = plates.start.dt.normalize()
    omitted = []
    shot_days = shots.dt.normalize().drop_duplicates()
    for _, dates in shot_days.groupby(shot_days.diff().gt(pd.Timedelta(days=30)).cumsum()):
        first, last = dates.min(), dates.max()
        drop = days.between(first - pd.Timedelta(days=1), last + pd.Timedelta(days=2))
        if not drop.any():
            continue
        for name in ("US_days_0_2", "US_days_pm1"):
            flag = windows[name]
            for family, specification in [("NB2", "sky_dust"), ("NB2", "year_factors"),
                                          ("Poisson", "year_factors")]:
                model = fit(plates[~drop], flag[~drop], poisson=family == "Poisson",
                            specification=specification)
                omitted.append(dict(window=name, family=family, specification=specification,
                                    first=first.date(), last=last.date(), removed=drop.sum(),
                                    exposed_removed=(drop & flag).sum(), **model))
    return pd.DataFrame(rates), pd.DataFrame(rows), pd.DataFrame(omitted), windows
