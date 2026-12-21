"""Apparent solar disc obscuration at geosynchronous radius, following Hill (2026)."""
import warnings

import astropy.units as u
import numpy as np
from astropy.coordinates import EarthLocation, get_sun
from astropy.time import Time
from astropy.utils import iers
from astropy.utils.exceptions import AstropyWarning
from erfa import ErfaWarning

from .inputs import vectors

PALOMAR = EarthLocation.from_geodetic(-116.865, 33.3563, 1706 * u.m)
ORBIT_KM = 42164.0
EARTH_KM = 6371.0
SUN_KM = 695700.0


def positions(centres, minutes, steps=1):
    """Sample the centres of equal-width time bins around each UTC midpoint."""
    offsets = (np.arange(steps) + 0.5) / steps - 0.5
    delta = (np.outer(minutes, offsets) * 60e9).round().astype("timedelta64[ns]")
    times = np.array(centres, dtype="datetime64[ns]")[:, None] + delta
    # Pre-UTC dates force ERFA and IERS extrapolation. Keep network access off
    # and restrict warning suppression to these historical time conversions.
    with iers.conf.set_temp("auto_download", False), warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=ErfaWarning, message=".*dubious year.*")
        warnings.filterwarnings("ignore", category=AstropyWarning, message=".*polar motion.*")
        t = Time(times, scale="utc")
        sun = get_sun(t).cartesian.xyz.to_value(u.km)
        observer = PALOMAR.get_gcrs(t).cartesian.xyz.to_value(u.km)
    return np.moveaxis(sun, 0, -1), np.moveaxis(observer, 0, -1)


def segment(x):
    """Area of a unit circular segment for signed chord distance x."""
    x = np.clip(x, -1, 1)
    return np.arccos(x) - x * np.sqrt(1 - x**2)


def blocked(separation, solar_radius):
    """Small-disc approximation with local curvature of Earth's limb.

    Use explicit full/empty cases to avoid cancellation and spurious support
    at the boundary. All angles are in radians.
    """
    limb = np.arcsin(EARTH_KM / ORBIT_KM)
    gap = separation - limb
    result = (gap <= -solar_radius).astype(float)
    partial = abs(gap) < solar_radius
    a = solar_radius[partial]
    b = np.tan(limb)
    distance = b + gap[partial]
    chord = (distance**2 + a**2 - b**2) / (2 * distance)
    result[partial] = (segment(chord / a) + (b / a)**2 * segment((distance - chord) / b)) / np.pi
    return np.clip(result, 0, 1)


def shadow_fraction(directions, sun, observer):
    """Mean over times for each unit sight line, all in ICRS-aligned axes."""
    # With a spherical orbit, the positive ray/sphere intersection is unique.
    projection = directions @ observer.T
    distance = np.sqrt(projection**2 + ORBIT_KM**2 - (observer**2).sum(axis=1)) - projection
    point = observer[None, :, :] + directions[:, None, :] * distance[:, :, None]
    to_sun = sun[None, :, :] - point
    solar_distance = np.linalg.norm(to_sun, axis=2)
    cosine = -(point * to_sun).sum(axis=2) / (solar_distance * ORBIT_KM)
    separation = np.arccos(cosine.clip(-1, 1))
    return blocked(separation, np.arcsin(SUN_KM / solar_distance)).mean(axis=1)


def tangent_basis(ra, dec):
    """Rows of the local basis point to the centre, east and north."""
    centre, east = vectors([ra, ra + 90], [dec, 0])
    return np.stack((centre, east, np.cross(centre, east)))


def project(directions, basis):
    local = directions @ basis.T
    return np.degrees(local[:, 1:] / local[:, :1])


def deproject(offsets, basis):
    points = basis[0] + np.radians(offsets) @ basis[1:]
    return points / np.linalg.norm(points, axis=1)[:, None]
