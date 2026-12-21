"""Shadow-mass ratios. Whole-plate deficits can only enter the pooled contrast."""
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from scipy.ndimage import gaussian_filter

from .geometry import deproject, positions, project, shadow_fraction, tangent_basis
from .inputs import DATA, audit, vectors
from .resampling import divide, interval, resample_totals


def evaluate(points, geometry):
    directions = vectors(points.RA, points.Dec)
    dark = np.empty(len(points))
    for plate, idx in points.groupby("Name").indices.items():
        dark[idx] = shadow_fraction(directions[idx], *geometry[plate])
    return points.assign(dark=dark)


def plate_totals(plates, points, controls, weight=None):
    """Keep zero-candidate plates in the pooled universe."""
    w = points[weight] if weight else pd.Series(1, index=points.index)
    counts = pd.DataFrame({
        "mass": w.groupby(points.Name).sum(),
        "observed": (w * points.dark).groupby(points.Name).sum(),
    }).reindex(plates.index, fill_value=0)
    grouped = controls.groupby("Name").dark
    counts["controls"] = grouped.size()
    counts["dark_controls"] = grouped.sum()
    if counts.controls.isna().any() or not counts.controls.gt(0).all():
        raise ValueError("Every plate needs a control denominator")
    counts["night"] = plates.night
    return counts


def partial_plates(table):
    return (table.mass > 0) & (table.dark_controls > 0) & (table.dark_controls < table.controls)


def resolved_plates(table):
    """Require at least one control-equivalent on each side of the boundary."""
    return (table.dark_controls >= 1) & (table.controls - table.dark_controls >= 1)


def contrast(table, within):
    if within:
        table = table[partial_plates(table)]
    expected = table.mass * table.dark_controls / table.controls
    if not within:
        expected = table.mass.sum() * table.dark_controls / table.controls.sum()
    return table.assign(expected=expected)


def summarize(table, within, bootstrap=True):
    rows = contrast(table, within)
    support = rows[(rows.dark_controls > 0) | (rows.observed > 0)]
    sums = rows[["mass", "observed", "controls", "dark_controls", "expected"]]
    observed, expected = rows.observed.sum(), rows.expected.sum()
    summary = dict(plates=len(rows), support=len(support), nights=support.night.nunique(),
                   mass=rows.mass.sum(), controls=rows.controls.sum(), dark_controls=rows.dark_controls.sum(),
                   observed=observed, expected=expected, ratio=observed / expected if expected else None)
    if bootstrap:
        night_blocks = sums.groupby(rows.night).sum()
        mass, obs, control, dark, exp = resample_totals(night_blocks).T
        if not within:
            exp = mass * dark / control
        low, high, dropped = interval(divide(obs, exp))
        summary.update(low=low, high=high, undefined=dropped)
    return summary


def legacy(sample, clock):
    """Re-evaluate both STScI clocks with the same cylindrical geometry and grid."""
    rows = []
    positions_r = sample.r.groupby("Name")
    for region, plate in sample.plates.iterrows():
        jd = plate[clock].to_julian_date()
        grid = list(audit.plate_grid(plate))
        shadowed = sum(audit.in_3d_geo_shadow(ra, dec, jd) for ra, dec in grid)
        observed = 0
        if plate.n_r:
            points = positions_r.get_group(region)
            observed = sum(audit.in_3d_geo_shadow(ra, dec, jd) for ra, dec in zip(points.RA, points.Dec))
        rows.append(dict(region=region, night=plate[clock].date(), mass=plate.n_r, observed=observed,
                         controls=len(grid), dark_controls=shadowed))
    return pd.DataFrame(rows).set_index("region")


def set_r_grid(plates):
    cells = [(name, ra, dec) for name, row in plates.iterrows() for ra, dec in audit.plate_grid(row)]
    return pd.DataFrame(cells, columns=["Name", "RA", "Dec"])


def cylinder(points, plates):
    """Apply the historical binary shadow proxy at release times to either population."""
    jd = points.Name.map(plates.start.map(pd.Timestamp.to_julian_date))
    dark = [audit.in_3d_geo_shadow(ra, dec, time) for ra, dec, time in zip(points.RA, points.Dec, jd)]
    return points.assign(dark=np.asarray(dark, dtype=int))


def central_controls(plates, points, controls, geometry, support):
    """Compare three spatial nulls on identical plates and a fixed 6 x 6 degree crop."""
    basis = {name: tangent_basis(p.ra_c, p.dec_c) for name, p in plates.iterrows()}

    def crop(table):
        offsets = np.empty((len(table), 2))
        directions = vectors(table.RA, table.Dec)
        for name, idx in table.groupby("Name").indices.items():
            offsets[idx] = project(directions[idx], basis[name])
        central = (abs(offsets) < 3).all(axis=1)
        return table.assign(x=offsets[:, 0], y=offsets[:, 1])[central]

    candidates = crop(points)
    random = crop(controls)
    training = []
    for name, group in candidates.groupby("Name"):
        sun, _ = geometry[name]
        # >25 degrees from the geocentric antisolar direction throughout.
        # This leaves room for parallax, the field corners and the penumbra.
        if np.all((-sun @ basis[name][0]) / np.linalg.norm(sun, axis=1) < np.cos(np.radians(25))):
            hist, _, _ = np.histogram2d(group.x, group.y, bins=60, range=[[-3, 3], [-3, 3]])
            training.append(hist / len(group))
    density = gaussian_filter(np.mean(training, axis=0), sigma=2).ravel()
    centres = np.arange(60) / 10 - 2.95
    grid = np.stack(np.meshgrid(centres, centres, indexing="ij"), axis=-1).reshape(-1, 2)
    table = plate_totals(plates.loc[support], candidates, random)
    grid_values = np.stack([shadow_fraction(deproject(grid, basis[name]), *geometry[name]) for name in support])
    flat = table.assign(controls=len(grid), dark_controls=grid_values.sum(axis=1))
    learned = table.assign(controls=len(grid), dark_controls=len(grid) * (grid_values @ density))
    result = {"central_random": table, "central_flat": flat, "central_density": learned}
    if any(not partial_plates(t).all() for t in result.values()):
        raise ValueError("The central comparisons must use identical partially shadowed plates")
    return result, len(training)


def cutouts(plates, geometry):
    records = []
    for prefix in ("SH_08L9", "SU_SetR"):
        for number in range(1, 4):
            path = DATA / "palomar" / "dss_cutouts" / f"{prefix}_{number}_red.fits"
            records.append(cutout_record(path, plates, geometry))
    return pd.DataFrame(records)


def cutout_record(path, plates, geometry):
    header = fits.getheader(path)
    name = header["REGION"]
    if header["PLATEID"] != plates.loc[name, "plateID"]:
        raise ValueError(f"Inconsistent plate ID in {path.name}")
    target = SkyCoord(header["OBJCTRA"], header["OBJCTDEC"], unit=("hourangle", "deg"))
    direction = vectors(target.ra.deg, target.dec.deg)
    fraction = shadow_fraction(direction, *geometry[name])[0]
    return dict(file=path.name, region=name, plate=header["PLATEID"], obscuration=fraction)


def influence(name, table, plates):
    global_null = contrast(table, False)
    for region, row in global_null.iterrows():
        if row.dark_controls == 0 and row.observed == 0:
            continue
        remaining = table.drop(region)
        yield dict(sample=name, region=region, plate=plates.loc[region, "plateID"], night=row.night,
                   mass=row.mass, observed=row.observed, fraction=row.dark_controls / row.controls,
                   pooled_expected=row.expected, partial=partial_plates(table)[region],
                   pooled_without=summarize(remaining, False, False)["ratio"],
                   within_without=summarize(remaining, True, False)["ratio"])


def release_snapshots(sample, plates):
    duration = pd.to_timedelta(plates.exp, unit="min")
    for label, centres, steps in [
        ("start", plates.start, 1),
        ("midpoint", plates.start + duration / 2, 1),
        ("end", plates.start + duration, 1),
        ("release_integrated", plates.start + duration / 2, 21),
    ]:
        sun, observer = positions(centres, plates.exp, steps)
        if label == "start":
            geo = dict(zip(plates.index, zip(sun, np.zeros_like(observer))))
            yield "geocentric_start", plate_totals(plates, evaluate(sample.catalog, geo),
                                                     evaluate(sample.controls, geo))
        geometry = dict(zip(plates.index, zip(sun, observer)))
        yield label, plate_totals(plates, evaluate(sample.catalog, geometry), evaluate(sample.controls, geometry))


def run(sample):
    plates = sample.plates[sample.plates.start.notna()].copy()
    plates["night"] = plates.start.dt.date
    results, loo = [], []

    def record(label, table, *, within_only=False, inspect=False):
        for within in ([True] if within_only else [False, True]):
            results.append(dict(sample=label, contrast="within" if within else "pooled",
                                **summarize(table, within)))
        if inspect:
            loo.extend(influence(label, table, sample.plates))

    for clock in ("old_start", "log_start"):
        record("set_r_" + clock, legacy(sample, clock), inspect=True)
    assigned = sample.r[sample.r.Name.isin(plates.index)]
    binary_controls = cylinder(sample.controls, plates)
    for label, sources in [("set_r_cylinder", assigned), ("full_cylinder", sample.catalog)]:
        record(label, plate_totals(plates, cylinder(sources, plates), binary_controls))
    for label, table in release_snapshots(sample, plates):
        record(label, table)

    # Below, use only the calibrated midpoint integration and the same 635 IDs.
    sun, observer = positions(plates.mid, plates.exp, 21)
    geometry = dict(zip(plates.index, zip(sun, observer)))
    points = evaluate(sample.catalog, geometry)
    controls = evaluate(sample.controls, geometry)
    full = plate_totals(plates, points, controls)
    record("integrated", full, inspect=True)
    record("pre_sputnik", full.drop(sample.summary["post_sputnik"]))
    record("integrated_score", plate_totals(plates, points, controls, "prob"))
    top = points[pd.qcut(points.prob.rank(method="first"), 10, labels=False) == 9]
    d9 = plate_totals(plates, top, controls)
    record("integrated_d9", d9)
    r = evaluate(assigned, geometry)
    grid = evaluate(set_r_grid(plates), geometry)
    record("set_r_integrated_grid", plate_totals(plates, r, grid), inspect=True)
    record("set_r_integrated", plate_totals(plates, r, controls), inspect=True)
    record("set_r_pre_sputnik", plate_totals(plates, r, controls).drop(sample.summary["post_sputnik"]))
    record("set_r_unique", plate_totals(plates, r[r.boxes == 1], controls))
    record("minus_XE472_XE532", full.drop(["XE472", "XE532"]))
    record("minus_XE415", full.drop("XE415"))
    # Freeze the support before cropping or changing spatial weights.
    support = full.index[resolved_plates(full)]
    record("resolved", full.loc[support], within_only=True, inspect=True)
    record("resolved_d9", d9.loc[support], within_only=True)
    record("resolved_minus_XE415", full.loc[support].drop("XE415"), within_only=True)
    central, hosts = central_controls(plates, points, controls, geometry, support)
    for label, table in central.items():
        record(label, table, within_only=True)
    record("central_density_minus_XE415", central["central_density"].drop("XE415"), within_only=True)
    return pd.DataFrame(results), pd.DataFrame(loo), cutouts(plates, geometry), hosts
