"""Pin the public inputs. Only aggregate, derived results go into data/v2."""
import hashlib
import importlib
from dataclasses import dataclass
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree

audit = importlib.import_module("scripts.palomar.02_audit_palomar_setR")
ROOT = Path(audit.REPO_DIR)
CACHE = ROOT / "cache" / "v2"
DATA = ROOT / "data"
VASCO = "dca-doherty/VASCO-ML/da491087de97de4e024bb6ba4f7dbe850118e64a"
HILL = "donalhill/poss-transients/8f2fde1fa7f5f69d32e1e3f348ae59f247ae9d48"
CATALOG = "vasco_catalog_v2.0.0.csv"
CONTROL = "alina_control_sample_v2.0.0.csv"
DAILY = "merged_validation_data_2.csv"
WINDOW = "Nuclear_Testing_YN_Window_Plus_Minus_1_Day"
CALENDAR = pd.date_range("1949-11-19", "1957-04-28")

# SHA-256 of unmodified public files at the commits above. The first two also
# appear in VASCO-ML/data/SHA256SUMS_v2.0.0.txt.
SOURCES = {
    CATALOG: (VASCO, "1bcc450108aaad1a50776e3852ccef2b40235dfcc648ba3a35713e5e6f852b2d"),
    CONTROL: (VASCO, "3cc879af1edd8d0a401663bd00505dcc8b93785d676deab0c81b09f79bfdf8ea"),
    DAILY: (VASCO, "7a2e71827bcf3780e71b6121fe923886718d7deb2f661efcbf54e54b887be177"),
    "poss_i_observing_dates_strict.csv": (VASCO, "da600c77bf84184591ac4ce3abbf61e34dcf8b7434534dd1e68a2dcb58b6e7a7"),
    "nuclear_tests_1949_1957.csv": (VASCO, "bfdce719631682c86a6a2456a689b7ad32c56333a52560ceebf2842b748c8694"),
    "scored_catalog.zip": (VASCO, "47ed006dcb5c337659507e5ebed3295d3bd047d66a112ddf5d035ad1003a14df"),
    "plate_times_all.csv": (HILL, "f19d7e2aff817becebbdab105d5df30f2403ebf5a1aa7ec91911f06449965e15"),
    "plate_depth.csv": (HILL, "3b70d4546aae88f644826cefb0bbba043a9a60f321b9a06f4e1a8d4ac7bd3822"),
    "plate_dust.csv": (HILL, "9d9945a8dae26e3bee8dbbd70c7119030a709887ff36a4d85637082cd40f8db1"),
    "us_shot_times.csv": (HILL, "73f6572d1ab6b14f824a248fde97764a2a2e52751b9f0c552312568f0a46c056"),
}


def verify(name, content, expected):
    if hashlib.sha256(content).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch for {name}")


def prepare(fetch):
    for line in Path(__file__).with_name("archive.sha256").read_text().splitlines():
        digest, name = line.split()
        verify(name, (ROOT / name).read_bytes(), digest)
    CACHE.mkdir(parents=True, exist_ok=True)
    for name, (source, digest) in SOURCES.items():
        path = CACHE / name
        if path.exists():
            verify(name, path.read_bytes(), digest)
        elif fetch:
            url = f"https://raw.githubusercontent.com/{source}/data/{name}"
            print("Downloading", url, flush=True)
            with urlopen(url, timeout=120) as response:
                content = response.read()
            verify(name, content, digest)
            path.write_bytes(content)
        else:
            raise FileNotFoundError(f"Missing {name}. Run python -m scripts.v2 --fetch first.")


def vectors(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.column_stack((np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)))


def sky_summary(points):
    b = SkyCoord(points.RA.to_numpy(), points.Dec.to_numpy(), unit="deg").galactic.b.deg
    return dict(rows=len(points), low_latitude=int((abs(b) < 18).sum()),
                negative_dec=int((points.Dec < 0).sum()))


def assign_set_r(north, catalog):
    rows = []
    for ra, dec in audit.parse_setR():
        hits = audit.plate_matches(ra, dec, north)
        nearest = hits[0][1]["region"] if hits else None
        rows.append((ra, dec, nearest, len(hits)))
    r = pd.DataFrame(rows, columns=["RA", "Dec", "Name", "boxes"])
    tree = cKDTree(vectors(catalog.RA, catalog.Dec))
    distance, idx = tree.query(vectors(r.RA, r.Dec))
    r["arcsec"] = np.degrees(2 * np.arcsin(distance / 2)) * 3600
    near = r.arcsec <= 1
    r["catalog_plate"] = catalog.Name.to_numpy()[idx]
    r.loc[~near, "catalog_plate"] = None
    summary = sky_summary(r)
    summary.update(unassigned=int(r.Name.isna().sum()), multiple=int((r.boxes > 1).sum()),
                   within_arcsec=int(near.sum()), distinct_matches=len(np.unique(idx[near])),
                   discordant=int((near & r.Name.notna() & r.Name.ne(r.catalog_plate)).sum()))
    return r, summary


def check_release(catalog, controls):
    for table, size in [(catalog, 107875), (controls, 63500)]:
        if len(table) != size or table.Name.nunique() != 635 or table.isna().any().any():
            raise ValueError("Unexpected catalogue or control sample")
        if not table.groupby("Name").start.nunique().eq(1).all():
            raise ValueError("Multiple timestamps on one plate")
    if not catalog.prob.between(0, 1).all():
        raise ValueError("ML scores must be between zero and one")
    if not controls.groupby("Name").size().eq(100).all():
        raise ValueError("Expected 100 controls per plate")
    starts = catalog.groupby("Name").start.first()
    if not starts.equals(controls.groupby("Name").start.first()):
        raise ValueError("Candidate/control plate times differ")
    return starts


@dataclass
class Sample:
    log: pd.DataFrame
    plates: pd.DataFrame
    r: pd.DataFrame
    catalog: pd.DataFrame
    controls: pd.DataFrame
    daily: pd.DataFrame
    summary: dict


def load():
    # Pin the local inputs to the archived data even if a new raw log has been fetched.
    records = audit.parse_plate_list(archived_csv=True)
    north = [p for p in records if p["dec"] >= -4]
    log = pd.DataFrame(records).set_index("plateID", verify_integrity=True)
    log["log_start"] = log.dt.dt.tz_localize(None)
    log["old_start"] = log.ut.map(lambda s: audit.parse_possi_time(s, legacy_clock=True)).dt.tz_localize(None)
    plates = log[log.dec >= -4].reset_index().set_index("region", verify_integrity=True)

    catalog = pd.read_csv(CACHE / CATALOG).rename(columns={"NEW_UT": "start"})
    controls = pd.read_csv(CACHE / CONTROL).rename(columns={"true_ut": "start"})
    for table in (catalog, controls):
        table["start"] = pd.to_datetime(table.start, format="ISO8601")
    starts = check_release(catalog, controls)
    times = pd.read_csv(CACHE / "plate_times_all.csv", index_col="plate")
    times["mid"] = pd.to_datetime(times.pop("ut"), format="ISO8601")
    depth = pd.read_csv(CACHE / "plate_depth.csv", index_col="plate")
    dust = pd.read_csv(CACHE / "plate_dust.csv", index_col="plate", usecols=["plate", "ebv_plate"])
    if not starts.index.isin(plates.index).all():
        raise ValueError("Unmatched VASCO plate ID in northern log")
    for table in (times, depth, dust):
        if not table.index.sort_values().equals(starts.index):
            raise ValueError("Hill and VASCO plate lists differ")
    if times.mid.isna().any() or not times.exp.gt(0).all():
        raise ValueError("Missing exposure midpoint or invalid duration")
    plates = plates.join([starts, times, depth, dust])
    plates["n"] = catalog.groupby("Name").size().reindex(plates.index, fill_value=0)
    plates["score"] = catalog.groupby("Name").prob.sum().reindex(plates.index, fill_value=0)
    plates["corrected"] = plates.start.fillna(plates.log_start)
    # The southern log includes a repeated region. Match corrected dates via plateID.
    log["corrected"] = plates.set_index("plateID").start.reindex(log.index).fillna(log.log_start)
    r, r_summary = assign_set_r(north, catalog)
    plates["n_r"] = r.Name.value_counts().reindex(plates.index, fill_value=0)
    plates["n_unique"] = r[r.boxes == 1].Name.value_counts().reindex(plates.index, fill_value=0)

    daily = pd.read_csv(CACHE / DAILY, usecols=["Date", "Total_Transients", WINDOW],
                        parse_dates=["Date"], index_col="Date")
    totals = plates.n.groupby(plates.log_start.dt.normalize()).sum().reindex(CALENDAR, fill_value=0)
    if not totals.equals(daily.Total_Transients):
        raise ValueError("The plate crosswalk does not reconstruct all published daily counts")
    shifts = (starts.dt.normalize() - plates.log_start.loc[starts.index].dt.normalize()).dt.days
    summary = dict(set_r=r_summary, vasco=sky_summary(catalog), controls=len(controls),
                   log_plates=len(log), hundredths_ge_60=int((log.ut.str[14:16].astype(int) >= 60).sum()),
                   north=len(plates), represented=len(starts), absent=sorted(plates.index.difference(starts.index)),
                   date_changes=int(shifts.ne(0).sum()),
                   date_shifts_days={str(day): int(n) for day, n in shifts.value_counts().sort_index().items()},
                   clock_only_date_changes=int((log.log_start.dt.date != log.old_start.dt.date).sum()),
                   release_vs_mid_date_changes=int((starts.dt.date != plates.mid.reindex(starts.index).dt.date).sum()),
                   post_sputnik=plates.index[plates.corrected >= "1957-10-04 19:28:34"].tolist(),
                   daily_rows=len(daily), positive_days=int((totals > 0).sum()), daily_sum=int(totals.sum()),
                   missing_fwhm=int(depth.fwhm_arcsec.isna().sum()))
    return Sample(log, plates, r, catalog, controls, daily, summary)
