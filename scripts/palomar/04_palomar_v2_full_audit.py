#!/usr/bin/env python3
"""
04_palomar_v2_full_audit.py
Complete, zero-dependency (Python 3.9+ stdlib + compiled C99 v2_shadow_geom.c)
v2 exploratory reanalysis of the full 107,875-candidate Palomar POSS-I VASCO catalog
(VASCO-ML v2.0.0) paired with asteroid-calibrated exposure midpoints, durations,
completeness, FWHM, dust, and US shot times (Hill 2026, v1.4).

Outputs (written to data/palomar/v2/):
  - summary.json       : Full provenance, SHA-256 verification, sky/overlap stats,
                         D9 hyper-clustering, Taurus-Perseus neighbors, 5 large date shifts,
                         placebo-shadow CV, and disputed-date sensitivity.
  - plates.csv         : 645 northern POSS-I E plate crosswalk (635 represented + 10 absent).
  - shadow.csv         : All pooled & within-plate shadow contrasts + night-bootstrap 95% CIs.
  - influence.csv      : Leave-one-plate-out diagnostics across all shadow-supporting fields.
  - cutouts.csv        : FITS header & modeled obscuration audit of archived DSS red cutouts.
  - calendar.csv       : 2,718-day historical binary decomposition & date-calibration checks.
  - rates.csv          : Unadjusted per-plate, per-minute, and score-weighted nuclear rates.
  - models.csv         : NB2 & Poisson month-clustered regression across 6 windows x
                         {year_factors, sky_dust, no_year_dummies, sunlit_only} + placebos.
  - campaigns.csv      : Leave-one-campaign-out (8 US test periods) robustness table.
  - legacy_ml.csv      : Bijective 1-mas replay resolving the 22 vs 31 ML score-lineage split.
"""

import argparse
import csv
import hashlib
import io
import json
import math
import os
import random
import statistics
import subprocess
import sys
import urllib.request
import zipfile
from collections import Counter, defaultdict
from datetime import date, datetime, timedelta, timezone

REPO_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib.util

_spec = importlib.util.spec_from_file_location("setr_audit", os.path.join(os.path.dirname(__file__), "02_audit_palomar_setR.py"))
setr_audit = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(setr_audit)

DATA_DIR = os.path.join(REPO_DIR, "data")
OUT_DIR = os.path.join(DATA_DIR, "palomar", "v2")
GEOM_SRC = os.path.join(os.path.dirname(__file__), "v2_shadow_geom.c")
GEOM_BIN = os.path.join(os.path.dirname(__file__), "v2_shadow_geom")

VASCO_COMMIT = "dca-doherty/VASCO-ML/da491087de97de4e024bb6ba4f7dbe850118e64a"
HILL_COMMIT = "donalhill/poss-transients/8f2fde1fa7f5f69d32e1e3f348ae59f247ae9d48"

PINNED_EXTERNAL = {
    "vasco_catalog_v2.0.0.csv": (VASCO_COMMIT, "1bcc450108aaad1a50776e3852ccef2b40235dfcc648ba3a35713e5e6f852b2d"),
    "alina_control_sample_v2.0.0.csv": (VASCO_COMMIT, "3cc879af1edd8d0a401663bd00505dcc8b93785d676deab0c81b09f79bfdf8ea"),
    "merged_validation_data_2.csv": (VASCO_COMMIT, "7a2e71827bcf3780e71b6121fe923886718d7deb2f661efcbf54e54b887be177"),
    "poss_i_observing_dates_strict.csv": (VASCO_COMMIT, "da600c77bf84184591ac4ce3abbf61e34dcf8b7434534dd1e68a2dcb58b6e7a7"),
    "nuclear_tests_1949_1957.csv": (VASCO_COMMIT, "bfdce719631682c86a6a2456a689b7ad32c56333a52560ceebf2842b748c8694"),
    "scored_catalog.zip": (VASCO_COMMIT, "47ed006dcb5c337659507e5ebed3295d3bd047d66a112ddf5d035ad1003a14df"),
    "plate_times_all.csv": (HILL_COMMIT, "f19d7e2aff817becebbdab105d5df30f2403ebf5a1aa7ec91911f06449965e15"),
    "plate_depth.csv": (HILL_COMMIT, "3b70d4546aae88f644826cefb0bbba043a9a60f321b9a06f4e1a8d4ac7bd3822"),
    "plate_dust.csv": (HILL_COMMIT, "9d9945a8dae26e3bee8dbbd70c7119030a709887ff36a4d85637082cd40f8db1"),
    "us_shot_times.csv": (HILL_COMMIT, "73f6572d1ab6b14f824a248fde97764a2a2e52751b9f0c552312568f0a46c056"),
}
HILL_OPTIONAL = ["plate_date_corrections.csv", "label_readings.csv"]

CAL_START = date(1949, 11, 19)
CAL_END = date(1957, 4, 28)
CAL_ORD_START = CAL_START.toordinal()
CAL_ORD_END = CAL_END.toordinal()
CAL_DAYS = [date.fromordinal(o) for o in range(CAL_ORD_START, CAL_ORD_END + 1)]
WINDOW_COL = "Nuclear_Testing_YN_Window_Plus_Minus_1_Day"
PAL_LAT, PAL_LON, PAL_ALT = 33.3563, -116.8650, 1.706


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_geom_binary():
    if (not os.path.exists(GEOM_BIN)) or (os.path.getmtime(GEOM_SRC) > os.path.getmtime(GEOM_BIN)):
        subprocess.run(["clang", "-O3", "-lm", GEOM_SRC, "-o", GEOM_BIN], check=True)


def locate_inputs(vasco_dir, hill_dir, cache_dir, fetch=False):
    paths = {}
    os.makedirs(cache_dir, exist_ok=True)
    for fname, (repo_ref, expected_sha) in PINNED_EXTERNAL.items():
        candidates = []
        if vasco_dir and repo_ref == VASCO_COMMIT:
            candidates.append(os.path.join(vasco_dir, "data", fname))
        if hill_dir and repo_ref == HILL_COMMIT:
            candidates.append(os.path.join(hill_dir, "data", fname))
        candidates.append(os.path.join(cache_dir, fname))
        chosen = next((p for p in candidates if os.path.exists(p)), None)
        if chosen is None:
            if not fetch:
                raise FileNotFoundError(f"Missing {fname}. Pass --vasco-dir/--hill-dir or --fetch.")
            url = f"https://raw.githubusercontent.com/{repo_ref}/data/{fname}"
            print(f"Fetching {url} ...", flush=True)
            chosen = os.path.join(cache_dir, fname)
            with urllib.request.urlopen(url, timeout=120) as r:
                raw = r.read()
            open(chosen, "wb").write(raw)
        actual = sha256_file(chosen)
        if actual != expected_sha:
            raise ValueError(f"SHA-256 mismatch for {fname}: got {actual}, expected {expected_sha}")
        paths[fname] = chosen
    for fname in HILL_OPTIONAL:
        for cand in ([os.path.join(hill_dir, "data", fname)] if hill_dir else []) + [os.path.join(cache_dir, fname)]:
            if os.path.exists(cand):
                paths[fname] = cand
                break
    return paths


def parse_iso_dt(s):
    s = s.strip().replace("Z", "")
    if "." in s:
        b, f = s.split(".", 1)
        s = f"{b}.{(f + '000000')[:6]}"
    return datetime.fromisoformat(s).replace(tzinfo=timezone.utc)


def dt_to_jd(dt):
    return dt.timestamp() / 86400.0 + 2440587.5


def run_shadow_batch(jobs):
    """jobs: list of (jd_mid, exp_min, steps, topo, mode, pts[(ra,dec)]) -> list of list[float]."""
    ensure_geom_binary()
    lines = []
    for jd_mid, exp_min, steps, topo, mode, pts in jobs:
        lines.append(f"PLATE {jd_mid:.10f} {exp_min:.6f} {steps} {topo} {mode} {PAL_LAT} {PAL_LON} {PAL_ALT} {len(pts)}")
        for ra, dec in pts:
            lines.append(f"{ra:.8f} {dec:.8f}")
    proc = subprocess.run([GEOM_BIN], input="\n".join(lines), text=True, capture_output=True, check=True)
    vals = [float(x) for x in proc.stdout.splitlines()]
    out = []
    pos = 0
    for _, _, _, _, _, pts in jobs:
        n = len(pts)
        out.append(vals[pos:pos + n])
        pos += n
    return out


# ---------------- Coordinate & gnomonic helpers ----------------
def unit_vec(ra_d, dec_d):
    a, d = math.radians(ra_d), math.radians(dec_d)
    return (math.cos(d) * math.cos(a), math.cos(d) * math.sin(a), math.sin(d))


def gal_b_deg(ra_d, dec_d):
    ra, dec = math.radians(ra_d), math.radians(dec_d)
    rg, dg = math.radians(192.85948), math.radians(27.12825)
    return math.degrees(math.asin(max(-1.0, min(1.0, math.sin(dec) * math.sin(dg) + math.cos(dec) * math.cos(dg) * math.cos(ra - rg)))))


def ecl_lat_rad(ra_d, dec_d):
    ra, dec = math.radians(ra_d), math.radians(dec_d)
    eps = math.radians(23.4392911)
    s = math.sin(dec) * math.cos(eps) - math.cos(dec) * math.sin(eps) * math.sin(ra)
    return math.asin(max(-1.0, min(1.0, s)))


def tangent_basis(ra0, dec0):
    c = unit_vec(ra0, dec0)
    e = unit_vec(ra0 + 90.0, 0.0)
    n = (c[1] * e[2] - c[2] * e[1], c[2] * e[0] - c[0] * e[2], c[0] * e[1] - c[1] * e[0])
    return c, e, n


def gnomonic_project(ra, dec, basis):
    c, e, n = basis
    u = unit_vec(ra, dec)
    z = u[0] * c[0] + u[1] * c[1] + u[2] * c[2]
    if z <= 1e-6:
        return 999.0, 999.0
    x = math.degrees((u[0] * e[0] + u[1] * e[1] + u[2] * e[2]) / z)
    y = math.degrees((u[0] * n[0] + u[1] * n[1] + u[2] * n[2]) / z)
    return x, y


def gnomonic_deproject(x_deg, y_deg, basis):
    c, e, n = basis
    xr, yr = math.radians(x_deg), math.radians(y_deg)
    px = c[0] + xr * e[0] + yr * n[0]
    py = c[1] + xr * e[1] + yr * n[1]
    pz = c[2] + xr * e[2] + yr * n[2]
    norm = math.sqrt(px * px + py * py + pz * pz)
    ra = math.degrees(math.atan2(py, px)) % 360.0
    dec = math.degrees(math.asin(max(-1.0, min(1.0, pz / norm))))
    return ra, dec


def angsep_deg(ra1, dec1, ra2, dec2):
    r1, d1 = math.radians(ra1), math.radians(dec1)
    r2, d2 = math.radians(ra2), math.radians(dec2)
    sd = math.sin(0.5 * (d2 - d1))
    sr = math.sin(0.5 * (r2 - r1))
    a = sd * sd + math.cos(d1) * math.cos(d2) * sr * sr
    return math.degrees(2.0 * math.asin(min(1.0, math.sqrt(max(0.0, a)))))


def gaussian_smooth_2d(grid, sigma):
    """Exact separable Gaussian filter (mode='nearest') on a 2D list-of-lists."""
    h, w = len(grid), len(grid[0])
    rad = max(1, int(math.ceil(4.0 * sigma)))
    kern = [math.exp(-0.5 * (k / sigma) ** 2) for k in range(-rad, rad + 1)]
    ks = sum(kern)
    kern = [v / ks for v in kern]
    tmp = [[0.0] * w for _ in range(h)]
    for y in range(h):
        row = grid[y]
        for x in range(w):
            s = 0.0
            for k, kv in enumerate(kern, -rad):
                xx = 0 if x + k < 0 else (w - 1 if x + k >= w else x + k)
                s += kv * row[xx]
            tmp[y][x] = s
    out = [[0.0] * w for _ in range(h)]
    for y in range(h):
        for x in range(w):
            s = 0.0
            for k, kv in enumerate(kern, -rad):
                yy = 0 if y + k < 0 else (h - 1 if y + k >= h else y + k)
                s += kv * tmp[yy][x]
            out[y][x] = s
    return out


# ---------------- Pure-Python NB2 MLE & Poisson GLM + Clustered Sandwich ----------------
def digamma(x):
    r = 0.0
    while x < 8.0:
        r -= 1.0 / x
        x += 1.0
    inv = 1.0 / x
    inv2 = inv * inv
    return r + math.log(x) - 0.5 * inv - inv2 * (1/12 - inv2 * (1/120 - inv2 * (1/252 - inv2/240)))


def trigamma(x):
    r = 0.0
    while x < 8.0:
        r += 1.0 / (x * x)
        x += 1.0
    inv = 1.0 / x
    inv2 = inv * inv
    return r + inv + 0.5 * inv2 + inv2 * inv * (1/6 - inv2 * (1/30 - inv2 * (1/42 - inv2/30)))


def solve_linear(A, b):
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        d = M[col][col]
        if abs(d) < 1e-18:
            raise ZeroDivisionError("Singular linear system")
        for j in range(col, n + 1):
            M[col][j] /= d
        for r in range(n):
            if r == col:
                continue
            f = M[r][col]
            if f != 0.0:
                for j in range(col, n + 1):
                    M[r][j] -= f * M[col][j]
    return [M[i][n] for i in range(n)]


def inv_matrix(A):
    n = len(A)
    cols = [solve_linear(A, [1.0 if i == j else 0.0 for i in range(n)]) for j in range(n)]
    return [[cols[j][i] for j in range(n)] for i in range(n)]


_T_CACHE = {}
def t_crit_975(df):
    if df in _T_CACHE:
        return _T_CACHE[df]
    c = math.exp(math.lgamma(0.5 * (df + 1)) - math.lgamma(0.5 * df)) / math.sqrt(df * math.pi)
    def cdf_half(t):
        N = 300
        h = t / N
        s = 1.0 + (1.0 + t * t / df) ** (-0.5 * (df + 1))
        for i in range(1, N):
            x = i * h
            s += (4.0 if i % 2 else 2.0) * (1.0 + x * x / df) ** (-0.5 * (df + 1))
        return c * s * h / 3.0
    lo, hi = 1.9, 15.0
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if cdf_half(mid) < 0.475:
            lo = mid
        else:
            hi = mid
    val = 0.5 * (lo + hi)
    _T_CACHE[df] = val
    return val


def fit_count_model(y, X, offset, groups, family="NB2"):
    n = len(y)
    p = len(X[0])
    beta = [0.0] * p
    beta[0] = math.log(max(1e-3, sum(y) / sum(math.exp(o) for o in offset)))
    for _ in range(25):
        g = [0.0] * p
        H = [[0.0] * p for _ in range(p)]
        for i in range(n):
            eta = offset[i] + sum(X[i][j] * beta[j] for j in range(p))
            mu = math.exp(max(-20.0, min(20.0, eta)))
            diff = y[i] - mu
            for j in range(p):
                xij = X[i][j]
                g[j] += diff * xij
                for k in range(j, p):
                    H[j][k] += mu * xij * X[i][k]
        for j in range(p):
            for k in range(j):
                H[j][k] = H[k][j]
        step = solve_linear(H, g)
        for j in range(p):
            beta[j] += step[j]
        if max(abs(s) for s in step) < 1e-10:
            break

    if family == "Poisson":
        H = [[0.0] * p for _ in range(p)]
        scores_g = defaultdict(lambda: [0.0] * p)
        preds = []
        for i in range(n):
            eta = offset[i] + sum(X[i][j] * beta[j] for j in range(p))
            mu = math.exp(eta)
            preds.append(mu)
            diff = y[i] - mu
            sg = scores_g[groups[i]]
            for j in range(p):
                xij = X[i][j]
                sg[j] += diff * xij
                for k in range(j, p):
                    H[j][k] += mu * xij * X[i][k]
        for j in range(p):
            for k in range(j):
                H[j][k] = H[k][j]
        Hinv = inv_matrix(H)
        G = len(scores_g)
        meat = [[0.0] * p for _ in range(p)]
        for sg in scores_g.values():
            for j in range(p):
                for k in range(j, p):
                    meat[j][k] += sg[j] * sg[k]
        for j in range(p):
            for k in range(j):
                meat[j][k] = meat[k][j]
        scale = (G / (G - 1.0)) * ((n - 1.0) / (n - p))
        tmp = [[sum(Hinv[i][m] * meat[m][j] for m in range(p)) for j in range(p)] for i in range(p)]
        V = [[scale * sum(tmp[i][m] * Hinv[m][j] for m in range(p)) for j in range(p)] for i in range(p)]
        b_tr = beta[-1]
        se = math.sqrt(max(1e-18, V[-1][-1]))
        tc = t_crit_975(G - 1)
        return {
            "adjusted": math.exp(b_tr),
            "low": math.exp(b_tr - tc * se),
            "high": math.exp(b_tr + tc * se),
            "normal_low": math.exp(b_tr - 1.959964 * se),
            "normal_high": math.exp(b_tr + 1.959964 * se),
            "alpha": None,
            "months": G,
            "preds": preds,
        }

    q = p + 1
    theta = beta + [math.log(0.5)]
    def ll_grad_hess(th):
        a = math.exp(th[-1])
        r = 1.0 / a
        ll = 0.0
        g = [0.0] * q
        H = [[0.0] * q for _ in range(q)]
        ps_r = digamma(r)
        tg_r = trigamma(r)
        for i in range(n):
            eta = offset[i] + sum(X[i][j] * th[j] for j in range(p))
            mu = math.exp(max(-20.0, min(20.0, eta)))
            yi = y[i]
            am = a * mu
            denom = 1.0 + am
            ll += math.lgamma(yi + r) - math.lgamma(r) - math.lgamma(yi + 1.0) - r * math.log(denom) + yi * math.log(am / denom)
            w_g = (yi - mu) / denom
            w_h = mu * (1.0 + a * yi) / (denom * denom)
            for j in range(p):
                xij = X[i][j]
                g[j] += w_g * xij
                for k in range(j, p):
                    H[j][k] += w_h * xij * X[i][k]
            ps_yr = digamma(yi + r)
            tg_yr = trigamma(yi + r)
            g[p] += r * (math.log(denom) - (ps_yr - ps_r)) + w_g
            w_bu = am * (yi - mu) / (denom * denom)
            for j in range(p):
                H[j][p] += w_bu * X[i][j]
            d2u = -r * (math.log(denom) - (ps_yr - ps_r)) + r * (am / denom + r * (tg_yr - tg_r)) - am * (yi - mu) / (denom * denom)
            H[p][p] += -d2u
        for j in range(q):
            for k in range(j):
                H[j][k] = H[k][j]
        return ll, g, H

    ll, g, H = ll_grad_hess(theta)
    for _ in range(40):
        try:
            step = solve_linear(H, g)
        except ZeroDivisionError:
            break
        lam = 1.0
        while lam > 1e-6:
            cand = [theta[j] + lam * step[j] for j in range(q)]
            cand[-1] = max(-10.0, min(5.0, cand[-1]))
            ll2, g2, H2 = ll_grad_hess(cand)
            if ll2 >= ll - 1e-12:
                theta, ll, g, H = cand, ll2, g2, H2
                break
            lam *= 0.5
        if max(abs(x) for x in g) < 1e-9:
            break

    a = math.exp(theta[-1])
    r = 1.0 / a
    ps_r = digamma(r)
    scores_g = defaultdict(lambda: [0.0] * q)
    preds = []
    for i in range(n):
        eta = offset[i] + sum(X[i][j] * theta[j] for j in range(p))
        mu = math.exp(eta)
        preds.append(mu)
        yi = y[i]
        am = a * mu
        denom = 1.0 + am
        sg = scores_g[groups[i]]
        w_g = (yi - mu) / denom
        for j in range(p):
            sg[j] += w_g * X[i][j]
        sg[p] += r * (math.log(denom) - (digamma(yi + r) - ps_r)) + w_g
    Hinv = inv_matrix(H)
    G = len(scores_g)
    meat = [[0.0] * q for _ in range(q)]
    for sg in scores_g.values():
        for j in range(q):
            for k in range(j, q):
                meat[j][k] += sg[j] * sg[k]
    for j in range(q):
        for k in range(j):
            meat[j][k] = meat[k][j]
    scale = (G / (G - 1.0)) * ((n - 1.0) / (n - q))
    tmp = [[sum(Hinv[i][m] * meat[m][j] for m in range(q)) for j in range(q)] for i in range(q)]
    V = [[scale * sum(tmp[i][m] * Hinv[m][j] for m in range(q)) for j in range(q)] for i in range(q)]
    b_tr = theta[p - 1]
    se = math.sqrt(max(1e-18, V[p - 1][p - 1]))
    tc = t_crit_975(G - 1)
    return {
        "adjusted": math.exp(b_tr),
        "low": math.exp(b_tr - tc * se),
        "high": math.exp(b_tr + tc * se),
        "normal_low": math.exp(b_tr - 1.959964 * se),
        "normal_high": math.exp(b_tr + 1.959964 * se),
        "alpha": a,
        "months": G,
        "preds": preds,
    }


def boot_shadow(rows_dict, within, n_boot=10000, seed=20261221):
    """rows_dict: {plate: (night, mass, obs, ctrl, dark_ctrl)}."""
    if within:
        sub = {p: v for p, v in rows_dict.items() if v[1] > 0 and v[4] > 0 and v[4] < v[3]}
    else:
        sub = rows_dict
    tot_m = sum(v[1] for v in sub.values())
    tot_o = sum(v[2] for v in sub.values())
    tot_k = sum(v[3] for v in sub.values())
    tot_f = sum(v[4] for v in sub.values())
    if within:
        tot_e = sum(v[1] * (v[4] / v[3]) for v in sub.values())
    else:
        tot_e = tot_m * (tot_f / tot_k) if tot_k > 0 else 0.0
    ratio = tot_o / tot_e if tot_e > 0 else None
    supp = [v for v in sub.values() if v[2] > 0 or v[4] > 0]
    nights_supp = len({v[0] for v in supp})

    # Group by UT night; precompute within-plate expectation per plate before summing per night!
    by_night = defaultdict(lambda: [0.0, 0.0, 0.0, 0.0, 0.0])  # m, o, k, f, exp_within
    for v in sub.values():
        g = by_night[v[0]]
        g[0] += v[1]
        g[1] += v[2]
        g[2] += v[3]
        g[3] += v[4]
        g[4] += v[1] * (v[4] / v[3]) if v[3] > 0 else 0.0
    blocks = list(by_night.values())
    nb = len(blocks)
    rng = random.Random(seed)
    vals = []
    undef = 0
    for _ in range(n_boot):
        sm = so = sk = sf = se = 0.0
        for _j in range(nb):
            b = blocks[rng.randrange(nb)]
            sm += b[0]; so += b[1]; sk += b[2]; sf += b[3]; se += b[4]
        exp_b = se if within else (sm * sf / sk if sk > 0 else 0.0)
        if exp_b > 1e-12:
            vals.append(so / exp_b)
        else:
            undef += 1
    vals.sort()
    lo = vals[int(0.025 * len(vals))] if vals else None
    hi = vals[int(0.975 * len(vals))] if vals else None
    return {
        "plates": len(sub), "support": len(supp), "nights": nights_supp,
        "mass": round(tot_m, 6), "controls": round(tot_k, 6), "dark_controls": round(tot_f, 6),
        "observed": round(tot_o, 6), "expected": round(tot_e, 6),
        "ratio": round(ratio, 6) if ratio is not None else None,
        "low": round(lo, 6) if lo is not None else None,
        "high": round(hi, 6) if hi is not None else None,
        "undefined": undef,
    }


def write_csv(path, rows, fieldnames=None):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    if not rows:
        return
    if fieldnames is None:
        fieldnames = list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description="Zero-dependency unified Palomar v2 full-catalog audit.")
    ap.add_argument("--vasco-dir", default=None, help="Path to local dca-doherty/VASCO-ML checkout.")
    ap.add_argument("--hill-dir", default=None, help="Path to local donalhill/poss-transients checkout.")
    ap.add_argument("--cache-dir", default=os.path.join(REPO_DIR, "cache", "palomar_v2"), help="Cache for fetched CSVs.")
    ap.add_argument("--fetch", action="store_true", help="Download pinned external inputs if absent.")
    ap.add_argument("--out-dir", default=OUT_DIR, help="Output directory (default data/palomar/v2).")
    ap.add_argument("--n-boot", type=int, default=10000, help="Bootstrap iterations (default 10000).")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    paths = locate_inputs(args.vasco_dir, args.hill_dir, args.cache_dir, fetch=args.fetch)
    ensure_geom_binary()
    print("All 10 pinned external inputs SHA-256 verified.", flush=True)

    # ------------------------------------------------------------------
    # 1. Load STScI plate log, VASCO-ML v2.0.0 catalog & controls, Hill v1.4
    # ------------------------------------------------------------------
    log_all = setr_audit.parse_plate_list(legacy_clock=False, archived_csv=True)
    log_old = {p["plateID"]: p["dt"] for p in setr_audit.parse_plate_list(legacy_clock=True, archived_csv=True)}
    north_list = [p for p in log_all if p["dec"] >= -4.0]
    plates_by_reg = {p["region"]: p for p in north_list}
    reg_by_pid = {p["plateID"]: p["region"] for p in north_list}

    cands_by_reg = defaultdict(list)  # (ra, dec, prob, idx)
    vasco_start_str = {}
    all_cands = []
    with open(paths["vasco_catalog_v2.0.0.csv"]) as f:
        for idx, r in enumerate(csv.DictReader(f)):
            reg = r["Name"]
            ra, dec, prob = float(r["RA"]), float(r["Dec"]), float(r["prob"])
            ut = r["NEW_UT"]
            if reg in vasco_start_str and vasco_start_str[reg] != ut:
                raise ValueError(f"Multiple NEW_UT on plate {reg}")
            vasco_start_str[reg] = ut
            cands_by_reg[reg].append((ra, dec, prob, idx))
            all_cands.append((reg, ra, dec, prob, idx))
    assert len(all_cands) == 107875 and len(cands_by_reg) == 635

    ctrls_by_reg = defaultdict(list)
    with open(paths["alina_control_sample_v2.0.0.csv"]) as f:
        for r in csv.DictReader(f):
            reg = r["Name"]
            if r["true_ut"] != vasco_start_str[reg]:
                raise ValueError(f"Control true_ut mismatch on {reg}")
            ctrls_by_reg[reg].append((float(r["RA"]), float(r["Dec"])))
    assert sum(len(v) for v in ctrls_by_reg.values()) == 63500
    assert all(len(v) == 100 for v in ctrls_by_reg.values())

    hill_times = {r["plate"]: r for r in csv.DictReader(open(paths["plate_times_all.csv"]))}
    hill_depth = {r["plate"]: r for r in csv.DictReader(open(paths["plate_depth.csv"]))}
    hill_dust  = {r["plate"]: r for r in csv.DictReader(open(paths["plate_dust.csv"]))}
    assert set(hill_times.keys()) == set(cands_by_reg.keys())
    hill_dc = {}
    if "plate_date_corrections.csv" in paths:
        for r in csv.DictReader(open(paths["plate_date_corrections.csv"])):
            k = r.get("plate") or list(r.values())[0]
            hill_dc[k] = r
    hill_lbl = {}
    if "label_readings.csv" in paths:
        for r in csv.DictReader(open(paths["label_readings.csv"])):
            hill_lbl[r["plate"]] = r

    # Set R assignment + 1-arcsec overlap with VASCO v2.0.0 (via spatial grid hash!)
    setr_pts = setr_audit.parse_setR()
    cell_idx = defaultdict(list)
    for reg, ra, dec, prob, idx in all_cands:
        key = (int(math.floor(ra * 10)), int(math.floor((dec + 90) * 10)))
        cell_idx[key].append((reg, ra, dec, idx))

    setr_by_reg = defaultdict(list)
    setr_uniq_by_reg = defaultdict(list)
    sr_multi = sr_unass = sr_match1 = sr_disc = 0
    sr_matched_ids = set()
    for ra, dec in setr_pts:
        hits = setr_audit.plate_matches(ra, dec, north_list)
        nearest = hits[0][1]["region"] if hits else None
        if nearest is None:
            sr_unass += 1
        else:
            if len(hits) > 1:
                sr_multi += 1
            else:
                setr_uniq_by_reg[nearest].append((ra, dec))
            setr_by_reg[nearest].append((ra, dec))
        # Nearest VASCO candidate within 1 arcsec
        cx, cy = int(math.floor(ra * 10)), int(math.floor((dec + 90) * 10))
        best_s = 1e9
        best_hit = None
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for vreg, vra, vdec, vidx in cell_idx.get(((cx + dx) % 3600, cy + dy), ()):
                    if abs(vdec - dec) > 0.01:
                        continue
                    s = angsep_deg(ra, dec, vra, vdec) * 3600.0
                    if s < best_s:
                        best_s = s
                        best_hit = (vreg, vidx)
        if best_hit and best_s <= 1.0:
            sr_match1 += 1
            sr_matched_ids.add(best_hit[1])
            if nearest is not None and nearest != best_hit[0]:
                sr_disc += 1

    # Verify daily count reconstruction against merged_validation_data_2.csv
    daily_pub = {}
    with open(paths["merged_validation_data_2.csv"]) as f:
        for r in csv.DictReader(f):
            daily_pub[r["Date"]] = (int(r["Total_Transients"]), int(r[WINDOW_COL]))
    rebuilt_daily = Counter()
    for reg, c_list in cands_by_reg.items():
        rebuilt_daily[plates_by_reg[reg]["date"]] += len(c_list)
    for d in CAL_DAYS:
        ds = d.isoformat()
        assert rebuilt_daily[ds] == daily_pub[ds][0], f"Daily mismatch on {ds}"
    print(f"Reconstructed all {len(CAL_DAYS)} published daily counts exactly (sum={sum(daily_pub[d.isoformat()][0] for d in CAL_DAYS)}).", flush=True)

    # Build 645-plate crosswalk & audit 5 large date shifts
    plate_rows = []
    shift_counts = Counter()
    big_shifts = []
    post_sputnik = []
    represented_regs = sorted(cands_by_reg.keys())
    absent_regs = sorted(set(plates_by_reg.keys()) - set(represented_regs))

    for reg in sorted(plates_by_reg.keys()):
        p = plates_by_reg[reg]
        rep = reg in cands_by_reg
        v_dt = parse_iso_dt(vasco_start_str[reg]) if rep else None
        h_dt = parse_iso_dt(hill_times[reg]["ut"]) if rep else None
        exp = float(hill_times[reg]["exp"]) if rep else None
        corr_dt = v_dt if rep else p["dt"]
        if corr_dt >= datetime(1957, 10, 4, 19, 28, 34, tzinfo=timezone.utc):
            post_sputnik.append(reg)
        if rep:
            sh_d = (v_dt.date() - p["dt"].date()).days
            shift_counts[str(sh_d)] += 1
            if abs(sh_d) > 1:
                dc = hill_dc.get(reg, {})
                lb = hill_lbl.get(reg, {})
                big_shifts.append({
                    "region": reg, "plateID": p["plateID"],
                    "stsci_ut": p["ut"], "vasco_new_ut": vasco_start_str[reg],
                    "shift_days": sh_d, "hill_mid_ut": hill_times[reg]["ut"],
                    "hill_time_source": hill_times[reg]["time_source"],
                    "label_num": lb.get("label_read", dc.get("label", "")),
                    "label_human_checked": lb.get("human_checked", ""),
                    "label_offset_days": dc.get("label_offset", ""),
                    "palomar_log_offset_days": dc.get("log_offset", ""),
                    "label_vs_log_agree": (dc.get("label_offset", "") == dc.get("log_offset", "")) if dc else None,
                    "n_candidates": len(cands_by_reg[reg]),
                })
        plate_rows.append({
            "region": reg, "plateID": p["plateID"], "ra_stsci": p["ra"], "dec_stsci": p["dec"],
            "ut_stsci": p["ut"], "old_start": log_old[p["plateID"]].strftime("%Y-%m-%dT%H:%M:%S"),
            "log_start": p["dt"].strftime("%Y-%m-%dT%H:%M:%S"),
            "vasco_start": v_dt.strftime("%Y-%m-%dT%H:%M:%S") if rep else "",
            "hill_mid": h_dt.strftime("%Y-%m-%dT%H:%M:%S") if rep else "",
            "exp_min": exp if rep else "",
            "n_vasco": len(cands_by_reg[reg]) if rep else 0,
            "score_sum": round(sum(x[2] for x in cands_by_reg[reg]), 6) if rep else 0.0,
            "n_setr": len(setr_by_reg[reg]), "n_setr_unique": len(setr_uniq_by_reg[reg]),
            "completeness": hill_depth[reg]["completeness"] if rep else "",
            "fwhm_arcsec": hill_depth[reg]["fwhm_arcsec"] if rep else "",
            "ebv_plate": hill_dust[reg]["ebv_plate"] if rep else "",
        })
    write_csv(os.path.join(args.out_dir, "plates.csv"), plate_rows)

    # ------------------------------------------------------------------
    # 2. Full Shadow Suite (using verified C J2000 engine!)
    # ------------------------------------------------------------------
    print("Running full J2000 exposure-integrated shadow suite...", flush=True)
    # Top-decile exact rank split (top 10,788 of 107,875, breaking ties by input order)
    ranked = sorted(all_cands, key=lambda x: (x[3], x[4]))
    d9_cut_idx = len(ranked) - 10788
    d9_ids = {x[4] for x in ranked[d9_cut_idx:]}
    d9_thresh = ranked[d9_cut_idx][3]

    # D9 plate-level hyper-clustering audit!
    d9_per_plate = [sum(1 for x in cands_by_reg[reg] if x[3] in d9_ids) for reg in represented_regs]
    d9_mean = statistics.mean(d9_per_plate)
    d9_fano = statistics.variance(d9_per_plate) / d9_mean
    d9_top5 = sorted([(sum(1 for x in cands_by_reg[reg] if x[3] in d9_ids), len(cands_by_reg[reg]), reg) for reg in represented_regs], reverse=True)[:5]

    # Compute main calibrated 21-bin J2000 solar-disc obscuration for ALL candidates & controls
    jobs_main = []
    for reg in represented_regs:
        jd_mid = dt_to_jd(parse_iso_dt(hill_times[reg]["ut"]))
        exp = float(hill_times[reg]["exp"])
        pts = [(x[0], x[1]) for x in cands_by_reg[reg]] + ctrls_by_reg[reg] + setr_by_reg[reg] + list(setr_audit.plate_grid(plates_by_reg[reg]))
        jobs_main.append((jd_mid, exp, 21, 1, 0, pts))
    res_main = run_shadow_batch(jobs_main)

    # Also compute release snapshots: geocentric_start, topo_start, topo_midpoint, topo_end, release_integrated, full_cylinder
    snap_tables = {}
    for label, steps, topo, mode, shift_frac in [
        ("full_cylinder", 1, 1, 1, 0.0),
        ("geocentric_start", 1, 0, 0, 0.0),
        ("start", 1, 1, 0, 0.0),
        ("midpoint", 1, 1, 0, 0.5),
        ("end", 1, 1, 0, 1.0),
        ("release_integrated", 21, 1, 0, 0.5),
    ]:
        jobs = []
        for reg in represented_regs:
            exp = float(hill_times[reg]["exp"])
            jd0 = dt_to_jd(parse_iso_dt(vasco_start_str[reg])) + shift_frac * (exp / 1440.0)
            pts = [(x[0], x[1]) for x in cands_by_reg[reg]] + ctrls_by_reg[reg]
            jobs.append((jd0, exp, steps, topo, mode, pts))
        vals_list = run_shadow_batch(jobs)
        tbl = {}
        for reg, vs in zip(represented_regs, vals_list):
            nc = len(cands_by_reg[reg])
            night = parse_iso_dt(vasco_start_str[reg]).date().isoformat()
            tbl[reg] = (night, float(nc), sum(vs[:nc]), 100.0, sum(vs[nc:]))
        snap_tables[label] = tbl

    # Parse main calibrated results per plate
    cand_dark = {}
    ctrl_dark = {}
    full_tbl, score_tbl, d9_tbl, setr_ctrl_tbl, setr_grid_tbl, setr_uniq_tbl = {}, {}, {}, {}, {}, {}
    for reg, vs in zip(represented_regs, res_main):
        nc = len(cands_by_reg[reg])
        nk = len(ctrls_by_reg[reg])
        nsr = len(setr_by_reg[reg])
        cd = vs[:nc]
        kd = vs[nc:nc + nk]
        srd = vs[nc + nk:nc + nk + nsr]
        grd = vs[nc + nk + nsr:]
        cand_dark[reg] = cd
        ctrl_dark[reg] = kd
        night = parse_iso_dt(vasco_start_str[reg]).date().isoformat()
        full_tbl[reg] = (night, float(nc), sum(cd), float(nk), sum(kd))
        score_tbl[reg] = (night, sum(x[2] for x in cands_by_reg[reg]), sum(x[2] * d for x, d in zip(cands_by_reg[reg], cd)), float(nk), sum(kd))
        d9_m = sum(1 for x in cands_by_reg[reg] if x[3] in d9_ids)
        d9_o = sum(d for x, d in zip(cands_by_reg[reg], cd) if x[3] in d9_ids)
        d9_tbl[reg] = (night, float(d9_m), d9_o, float(nk), sum(kd))
        setr_ctrl_tbl[reg] = (night, float(nsr), sum(srd), float(nk), sum(kd))
        setr_grid_tbl[reg] = (night, float(nsr), sum(srd), float(len(grd)), sum(grd))
        # Unique box Set R
        uniq_set = set(setr_uniq_by_reg[reg])
        u_o = sum(d for pt, d in zip(setr_by_reg[reg], srd) if pt in uniq_set)
        setr_uniq_tbl[reg] = (night, float(len(setr_uniq_by_reg[reg])), u_o, float(nk), sum(kd))

    # Legacy Set R (old_start & log_start using v1 cylindrical grid)
    legacy_setr_tbls = {}
    for clk_lbl, leg_flag in [("set_r_old_start", True), ("set_r_log_start", False)]:
        pls = {p["region"]: p for p in setr_audit.parse_plate_list(legacy_clock=leg_flag, archived_csv=True) if p["dec"] >= -4.0}
        tbl = {}
        for reg, p in pls.items():
            pts_g = list(setr_audit.plate_grid(p))
            sh_g = sum(setr_audit.in_3d_geo_shadow(ra, dec, p["jd"], precess_j2000=False) for ra, dec in pts_g)
            sh_o = sum(setr_audit.in_3d_geo_shadow(ra, dec, p["jd"], precess_j2000=False) for ra, dec in setr_by_reg[reg])
            tbl[reg] = (p["date"], float(len(setr_by_reg[reg])), float(sh_o), float(len(pts_g)), float(sh_g))
        legacy_setr_tbls[clk_lbl] = tbl

    # Frozen-support 6-plate central 6x6 deg gnomonic density ladder + Clean J2000 Placebo-Shadow CV!
    resolved_regs = sorted([reg for reg, v in full_tbl.items() if v[4] >= 1.0 and (v[3] - v[4]) >= 1.0])
    bases = {reg: tangent_basis(float(hill_times[reg]["ra_c"]), float(hill_times[reg]["dec_c"])) for reg in represented_regs}

    # Find unshadowed training plates (>25 deg from geocentric antisolar direction at mid-exposure)
    train_regs = []
    train_hists = []
    cand_central_xy = {}
    for reg in represented_regs:
        jd_mid = dt_to_jd(parse_iso_dt(hill_times[reg]["ut"]))
        s_vec = setr_audit.sun_unit_vec_eci(jd_mid, precess_j2000=True)
        c_vec = bases[reg][0]
        anti_dot = -(s_vec[0]*c_vec[0] + s_vec[1]*c_vec[1] + s_vec[2]*c_vec[2])
        # Project candidates into exact gnomonic +-3 deg square
        b = bases[reg]
        pts_xy = []
        hist = [[0.0]*60 for _ in range(60)]
        for idx_c, (ra, dec, prob, _) in enumerate(cands_by_reg[reg]):
            x, y = gnomonic_project(ra, dec, b)
            if abs(x) < 3.0 and abs(y) < 3.0:
                ix = min(59, max(0, int((x + 3.0) * 10.0)))
                iy = min(59, max(0, int((y + 3.0) * 10.0)))
                hist[ix][iy] += 1.0
                pts_xy.append((ix, iy, cand_dark[reg][idx_c], prob))
        cand_central_xy[reg] = pts_xy
        if anti_dot < math.cos(math.radians(25.0)) and len(pts_xy) > 0:
            train_regs.append(reg)
            n_xy = float(len(pts_xy))
            train_hists.append([[v / n_xy for v in row] for row in hist])

    mean_hist = [[sum(h[ix][iy] for h in train_hists) / len(train_hists) for iy in range(60)] for ix in range(60)]
    dens_maps = {}
    for sig_lbl, sig in [("sigma1", 1.0), ("sigma2", 2.0), ("sigma3", 3.0)]:
        sm = gaussian_smooth_2d(mean_hist, sig)
        tot_sm = sum(v for row in sm for v in row)
        dens_maps[sig_lbl] = [[v / tot_sm for v in row] for row in sm]

    # Evaluate 60x60 gnomonic grid shadow fractions on the 6 resolved plates via C engine!
    grid_centers = [i / 10.0 - 2.95 for i in range(60)]
    jobs_grid = []
    for reg in resolved_regs:
        b = bases[reg]
        pts = [gnomonic_deproject(x, y, b) for x in grid_centers for y in grid_centers]
        jobs_grid.append((dt_to_jd(parse_iso_dt(hill_times[reg]["ut"])), float(hill_times[reg]["exp"]), 21, 1, 0, pts))
    res_grid = run_shadow_batch(jobs_grid)
    grid_dark_by_reg = {}
    central_random_tbl, central_flat_tbl = {}, {}
    central_dens_tbls = {k: {} for k in dens_maps}
    for reg, gvals in zip(resolved_regs, res_grid):
        grid_dark_by_reg[reg] = gvals
        night = parse_iso_dt(vasco_start_str[reg]).date().isoformat()
        c_pts = cand_central_xy[reg]
        o_c = sum(x[2] for x in c_pts)
        n_c = float(len(c_pts))
        # Cropped random controls
        b = bases[reg]
        kr = [d for (ra, dec), d in zip(ctrls_by_reg[reg], ctrl_dark[reg]) if abs(gnomonic_project(ra, dec, b)[0]) < 3.0 and abs(gnomonic_project(ra, dec, b)[1]) < 3.0]
        central_random_tbl[reg] = (night, n_c, o_c, float(len(kr)), sum(kr))
        central_flat_tbl[reg] = (night, n_c, o_c, 3600.0, sum(gvals))
        for sig_lbl, dm in dens_maps.items():
            dm_flat = [dm[ix][iy] for ix in range(60) for iy in range(60)]
            f_w = 3600.0 * sum(g * w for g, w in zip(gvals, dm_flat))
            central_dens_tbls[sig_lbl][reg] = (night, n_c, o_c, 3600.0, f_w)

    # Clean J2000 Placebo-Shadow Cross-Validation: apply the 6 real 60x60 shadow masks
    # to 1,000 random 6-plate draws from the 562 unshadowed training plates!
    rng_cv = random.Random(20261221)
    dm2_flat = [dens_maps["sigma2"][ix][iy] for ix in range(60) for iy in range(60)]
    mask_exp_frac = [sum(grid_dark_by_reg[reg][idx] * dm2_flat[idx] for idx in range(3600)) for reg in resolved_regs]
    masks_list = [grid_dark_by_reg[reg] for reg in resolved_regs]
    placebo_ratios = []
    for _ in range(1000):
        chosen = rng_cv.sample(train_regs, len(resolved_regs))
        obs_p = exp_p = 0.0
        for reg_u, mask, ef in zip(chosen, masks_list, mask_exp_frac):
            pts_u = cand_central_xy[reg_u]
            obs_p += sum(mask[ix * 60 + iy] for ix, iy, _, _ in pts_u)
            exp_p += len(pts_u) * ef
        if exp_p > 0:
            placebo_ratios.append(obs_p / exp_p)
    placebo_ratios.sort()
    placebo_cv = {
        "n_draws": len(placebo_ratios), "n_training_plates": len(train_regs),
        "n_masks": len(resolved_regs),
        "median": round(statistics.median(placebo_ratios), 4),
        "iqr": [round(placebo_ratios[int(0.25*len(placebo_ratios))], 4), round(placebo_ratios[int(0.75*len(placebo_ratios))], 4)],
        "p95_band": [round(placebo_ratios[int(0.025*len(placebo_ratios))], 4), round(placebo_ratios[int(0.975*len(placebo_ratios))], 4)],
    }

    # Assemble shadow.csv & influence.csv
    shadow_rows = []
    def add_sh(label, tbl, within_only=False):
        for w in ([True] if within_only else [False, True]):
            r = boot_shadow(tbl, w, n_boot=args.n_boot)
            shadow_rows.append({"sample": label, "contrast": "within" if w else "pooled", **r})

    add_sh("set_r_old_start", legacy_setr_tbls["set_r_old_start"])
    add_sh("set_r_log_start", legacy_setr_tbls["set_r_log_start"])
    for lbl in ("full_cylinder", "geocentric_start", "start", "midpoint", "end", "release_integrated"):
        add_sh(lbl, snap_tables[lbl])
    add_sh("integrated", full_tbl)
    add_sh("pre_sputnik", {k: v for k, v in full_tbl.items() if k not in post_sputnik})
    add_sh("integrated_score", score_tbl)
    add_sh("integrated_d9", d9_tbl)
    add_sh("set_r_integrated_grid", setr_grid_tbl)
    add_sh("set_r_integrated", setr_ctrl_tbl)
    add_sh("set_r_unique", setr_uniq_tbl)
    add_sh("minus_XE472_XE532", {k: v for k, v in full_tbl.items() if k not in ("XE472", "XE532")})
    add_sh("minus_XE415", {k: v for k, v in full_tbl.items() if k != "XE415"})
    add_sh("resolved", {k: full_tbl[k] for k in resolved_regs}, within_only=True)
    add_sh("resolved_d9", {k: d9_tbl[k] for k in resolved_regs}, within_only=True)
    add_sh("resolved_minus_XE415", {k: full_tbl[k] for k in resolved_regs if k != "XE415"}, within_only=True)
    add_sh("central_random", central_random_tbl, within_only=True)
    add_sh("central_flat", central_flat_tbl, within_only=True)
    add_sh("central_density_sigma1", central_dens_tbls["sigma1"], within_only=True)
    add_sh("central_density", central_dens_tbls["sigma2"], within_only=True)
    add_sh("central_density_sigma3", central_dens_tbls["sigma3"], within_only=True)
    add_sh("central_density_minus_XE415", {k: v for k, v in central_dens_tbls["sigma2"].items() if k != "XE415"}, within_only=True)
    write_csv(os.path.join(args.out_dir, "shadow.csv"), shadow_rows)

    # Leave-one-out influence table
    inf_rows = []
    for s_lbl, tbl in [("integrated", full_tbl), ("resolved", {k: full_tbl[k] for k in resolved_regs}), ("set_r_log_start", legacy_setr_tbls["set_r_log_start"])]:
        tot_m = sum(v[1] for v in tbl.values()); tot_k = sum(v[3] for v in tbl.values())
        for reg, v in sorted(tbl.items()):
            if v[2] == 0 and v[4] == 0:
                continue
            rem = {k: vv for k, vv in tbl.items() if k != reg}
            p_wo = boot_shadow(rem, False, n_boot=10)["ratio"]
            w_wo = boot_shadow(rem, True, n_boot=10)["ratio"]
            inf_rows.append({
                "sample": s_lbl, "region": reg, "plateID": plates_by_reg[reg]["plateID"], "night": v[0],
                "mass": round(v[1], 4), "observed": round(v[2], 4), "fraction": round(v[4]/v[3], 6),
                "pooled_expected": round(tot_m * v[4] / tot_k, 4),
                "partial": bool(v[1] > 0 and 0 < v[4] < v[3]),
                "pooled_without": p_wo, "within_without": w_wo,
            })
    write_csv(os.path.join(args.out_dir, "influence.csv"), inf_rows)

    # Taurus-Perseus unshadowed neighbor sparsity & dust audit around XE472 & XE532!
    shadow_supp_set = {reg for reg, v in full_tbl.items() if v[2] > 0 or v[4] > 0}
    ra472, dec472 = float(hill_times["XE472"]["ra_c"]), float(hill_times["XE472"]["dec_c"])
    ra532, dec532 = float(hill_times["XE532"]["ra_c"]), float(hill_times["XE532"]["dec_c"])
    taurus_nbrs = []
    for reg in represented_regs:
        if reg in shadow_supp_set:
            continue
        ra, dec = float(hill_times[reg]["ra_c"]), float(hill_times[reg]["dec_c"])
        sep = min(angsep_deg(ra, dec, ra472, dec472), angsep_deg(ra, dec, ra532, dec532))
        if sep < 9.0:
            taurus_nbrs.append({
                "region": reg, "sep_deg": round(sep, 2), "n": len(cands_by_reg[reg]),
                "completeness": round(float(hill_depth[reg]["completeness"]), 3),
                "ebv": round(float(hill_dust[reg]["ebv_plate"]), 3),
            })
    taurus_nbrs.sort(key=lambda x: x["n"])
    all_plate_counts = sorted(len(cands_by_reg[r]) for r in represented_regs)
    taurus_audit = {
        "XE472": {"n": len(cands_by_reg["XE472"]), "ebv": round(float(hill_dust["XE472"]["ebv_plate"]), 3), "completeness": round(float(hill_depth["XE472"]["completeness"]), 3)},
        "XE532": {"n": len(cands_by_reg["XE532"]), "ebv": round(float(hill_dust["XE532"]["ebv_plate"]), 3), "completeness": round(float(hill_depth["XE532"]["completeness"]), 3)},
        "survey_median_n": all_plate_counts[len(all_plate_counts) // 2],
        "survey_mean_n": round(statistics.mean(all_plate_counts), 2),
        "unshadowed_neighbors_within_9deg_count": len(taurus_nbrs),
        "neighbors_median_n": statistics.median([x["n"] for x in taurus_nbrs]),
        "neighbors_mean_n": round(statistics.mean([x["n"] for x in taurus_nbrs]), 2),
        "neighbors_le_35": sum(1 for x in taurus_nbrs if x["n"] <= 35),
        "neighbors": taurus_nbrs,
    }

    # DSS Red Cutouts FITS header audit (catching mislabeled SU_SetR_1 on 08RS/XE472!)
    cutout_rows = []
    cut_dir = os.path.join(DATA_DIR, "palomar", "dss_cutouts")
    cut_jobs = []
    cut_meta = []
    for prefix in ("SH_08L9", "SU_SetR"):
        for num in (1, 2, 3):
            fn = f"{prefix}_{num}_red.fits"
            fp = os.path.join(cut_dir, fn)
            raw_bytes = open(fp, "rb").read()
            hdr = {}
            pos = 0
            while pos < len(raw_bytes):
                blk = raw_bytes[pos:pos + 2880].decode("ascii", errors="ignore")
                pos += 2880
                done = False
                for i in range(0, len(blk), 80):
                    card = blk[i:i + 80]
                    if card.startswith("END "):
                        done = True
                        break
                    if "=" in card[:10]:
                        hdr[card[:8].strip()] = card[10:].split("/")[0].strip().strip("'").strip()
                if done:
                    break
            reg = hdr["REGION"]
            # Parse CRVAL1/CRVAL2 (DSS cutout center = target!) or OBJCTRA/DEC
            if "CRVAL1" in hdr and "CRVAL2" in hdr:
                tra, tdec = float(hdr["CRVAL1"]), float(hdr["CRVAL2"])
            else:
                tra, tdec = float(hill_times[reg]["ra_c"]), float(hill_times[reg]["dec_c"])
            cut_meta.append((fn, reg, hdr["PLATEID"], hdr.get("DATE-OBS", ""), tra, tdec))
            cut_jobs.append((dt_to_jd(parse_iso_dt(hill_times[reg]["ut"])), float(hill_times[reg]["exp"]), 21, 1, 0, [(tra, tdec)]))
    cut_vals = run_shadow_batch(cut_jobs)
    for (fn, reg, pid, dobs, tra, tdec), v in zip(cut_meta, cut_vals):
        cutout_rows.append({"file": fn, "region": reg, "plateID": pid, "date_obs_header": dobs, "ra_deg": round(tra, 5), "dec_deg": round(tdec, 5), "mean_obscuration": round(v[0], 6)})
    write_csv(os.path.join(args.out_dir, "cutouts.csv"), cutout_rows)

    # ------------------------------------------------------------------
    # 3. Nuclear-Test Timing Suite (Calendar, Rates, NB2/Poisson, Sunlit, Placebos, Campaign LOO)
    # ------------------------------------------------------------------
    print("Running full nuclear-test calendar, regression, sunlit, placebo, and campaign-LOO suite...", flush=True)
    repo_nuke_ords = {date.fromisoformat(s).toordinal() + off for s in setr_audit.load_nuke_dates() for off in (-1, 0, 1)}
    pub_nuke_ords  = {d.toordinal() for d in CAL_DAYS if daily_pub[d.isoformat()][1] == 1}

    def cal_endpoints(plate_list, use_corrected, win_ords, count_fn=None):
        p_by_d = Counter()
        c_by_d = Counter()
        for p in plate_list:
            reg = p["region"]
            d = parse_iso_dt(vasco_start_str[reg]).date() if (use_corrected and reg in vasco_start_str) else p["dt"].date()
            o = d.toordinal()
            if CAL_ORD_START <= o <= CAL_ORD_END:
                p_by_d[o] += 1
                if count_fn:
                    c_by_d[o] += count_fn(p)
        # Group by calendar month for month-block bootstrap
        by_mo = defaultdict(lambda: [0]*10)  # in_d, in_obs, in_pos, in_cnt, in_pl, out_d, out_obs, out_pos, out_cnt, out_pl
        for d in CAL_DAYS:
            o = d.toordinal()
            mk = (d.year, d.month)
            g = by_mo[mk]
            b = 0 if o in win_ords else 5
            g[b + 0] += 1
            if p_by_d[o] > 0:
                g[b + 1] += 1
                g[b + 4] += p_by_d[o]
                if count_fn:
                    g[b + 3] += c_by_d[o]
                    if c_by_d[o] > 0:
                        g[b + 2] += 1
        blocks = list(by_mo.values())
        tot = [sum(bl[i] for bl in blocks) for i in range(10)]
        rng = random.Random(20261221)
        nb = len(blocks)
        ep_defs = [("schedule", 1, 0, 6, 5)]
        if count_fn:
            ep_defs += [("calendar", 2, 0, 7, 5), ("conditional", 2, 1, 7, 6), ("per_plate", 3, 4, 8, 9)]
        out_r = []
        # Draw once for all endpoints in this config
        boot_sums = []
        for _ in range(args.n_boot):
            s = [0]*10
            for _j in range(nb):
                bl = blocks[rng.randrange(nb)]
                for i in range(10):
                    s[i] += bl[i]
            boot_sums.append(s)
        for ep, a_i, b_i, c_i, d_i in ep_defs:
            r_obs = (tot[a_i] / tot[b_i]) / (tot[c_i] / tot[d_i])
            vals = []
            undef = 0
            for s in boot_sums:
                if s[b_i] > 0 and s[d_i] > 0 and s[c_i] > 0:
                    vals.append((s[a_i] / s[b_i]) / (s[c_i] / s[d_i]))
                else:
                    undef += 1
            vals.sort()
            out_r.append({
                "endpoint": ep, "in_num": tot[a_i], "in_den": tot[b_i], "out_num": tot[c_i], "out_den": tot[d_i],
                "ratio": round(r_obs, 6),
                "low": round(vals[int(0.025*len(vals))], 6) if vals else None,
                "high": round(vals[int(0.975*len(vals))], 6) if vals else None,
                "undefined": undef,
            })
        return out_r

    north_35 = [p for p in log_all if p["dec"] >= -3.5]
    rep_35   = [p for p in north_35 if p["region"] in cands_by_reg]
    cal_rows = []
    for clk_lbl, use_c in [("log_start", False), ("corrected", True)]:
        for s_lbl, plist, cfn, w_lbl, w_ords in [
            ("all_log", log_all, None, "repository", repo_nuke_ords),
            ("set_r", north_35, lambda p: len(setr_by_reg[p["region"]]), "repository", repo_nuke_ords),
            ("set_r_unique", north_35, lambda p: len(setr_uniq_by_reg[p["region"]]), "repository", repo_nuke_ords),
            ("set_r", north_35, lambda p: len(setr_by_reg[p["region"]]), "published", pub_nuke_ords),
            ("full_zero_filled", north_35, lambda p: len(cands_by_reg[p["region"]]) if p["region"] in cands_by_reg else 0, "published", pub_nuke_ords),
            ("full_represented", rep_35, lambda p: len(cands_by_reg[p["region"]]), "published", pub_nuke_ords),
        ]:
            for row in cal_endpoints(plist, use_c, w_ords, cfn):
                cal_rows.append({"sample": s_lbl, "clock": clk_lbl, "window": w_lbl, **row})
    write_csv(os.path.join(args.out_dir, "calendar.csv"), cal_rows)

    # Surveyed 633-plate regression dataset
    us_shots_dt = []
    us_site_ords = set()
    with open(paths["us_shot_times.csv"]) as f:
        for r in csv.DictReader(f):
            us_shots_dt.append(parse_iso_dt(r["ut_datetime"]))
            if r.get("local_date_as_listed"):
                us_site_ords.add(date.fromisoformat(r["local_date_as_listed"][:10]).toordinal())
    us_shots_dt.sort()
    us_utc_ords = {dt.date().toordinal() for dt in us_shots_dt}
    us_pst_ords = {(dt - timedelta(hours=8)).date().toordinal() for dt in us_shots_dt}

    # Historical Pacific civil time (DST vs PST for Los Angeles 1949-1957: California DST started last Sun Apr -> last Sun Sep/Oct)
    def to_palomar_civil_date(dt_utc):
        # Use standard zoneinfo if available (Python 3.9+ has zoneinfo!)
        try:
            from zoneinfo import ZoneInfo
            return dt_utc.astimezone(ZoneInfo("America/Los_Angeles")).date()
        except Exception:
            return (dt_utc - timedelta(hours=8)).date()

    in_cal_regs = [reg for reg in represented_regs if CAL_ORD_START <= parse_iso_dt(vasco_start_str[reg]).date().toordinal() <= CAL_ORD_END]
    assert len(in_cal_regs) == 633
    fwhms_ok = sorted(float(hill_depth[reg]["fwhm_arcsec"]) for reg in in_cal_regs if hill_depth[reg]["fwhm_arcsec"])
    med_fwhm = fwhms_ok[len(fwhms_ok) // 2]

    surv = []
    for reg in in_cal_regs:
        st_dt = parse_iso_dt(vasco_start_str[reg])
        d_ord = st_dt.date().toordinal()
        pst_ord = (st_dt - timedelta(hours=8)).date().toordinal()
        civ_ord = to_palomar_civil_date(st_dt).toordinal()
        in_72h = any(0.0 <= (st_dt - sdt).total_seconds() < 72.0 * 3600.0 for sdt in us_shots_dt)
        ra_c, dec_c, exp = float(hill_times[reg]["ra_c"]), float(hill_times[reg]["dec_c"]), float(hill_times[reg]["exp"])
        comp = float(hill_depth[reg]["completeness"])
        fw = float(hill_depth[reg]["fwhm_arcsec"]) if hill_depth[reg]["fwhm_arcsec"] else med_fwhm
        ebv = float(hill_dust[reg]["ebv_plate"])
        surv.append({
            "reg": reg, "dt": st_dt, "ord": d_ord, "yr": st_dt.year, "mo": f"{st_dt.year}-{st_dt.month:02d}",
            "doy": st_dt.timetuple().tm_yday, "ra_c": ra_c, "dec_c": dec_c, "exp": exp,
            "comp": comp, "fwhm": fw, "ebv": ebv,
            "n": len(cands_by_reg[reg]), "score": sum(x[2] for x in cands_by_reg[reg]),
            "has_shadow": (reg in shadow_supp_set),
            "US_days_0_2": any((d_ord - k) in us_utc_ords for k in (0, 1, 2)),
            "US_hours_0_72": in_72h,
            "US_days_pm1": any((d_ord - k) in us_utc_ords for k in (-1, 0, 1)),
            "US_PST_0_2": any((pst_ord - k) in us_pst_ords for k in (0, 1, 2)),
            "US_site_0_2": any((civ_ord - k) in us_site_ords for k in (0, 1, 2)),
            "published_pm1": d_ord in pub_nuke_ords,
        })

    def build_X(sub_rows, spec_name, treat_flags):
        yrs = sorted({r["yr"] for r in sub_rows})[1:]
        raw_feats = []
        for r in sub_rows:
            ang = 2.0 * math.pi * (r["doy"] - 1) / 365.25
            gb = abs(gal_b_deg(r["ra_c"], r["dec_c"]))
            if spec_name in ("year_factors", "no_year_dummies"):
                f = [r["comp"], math.sin(ang), math.cos(ang), math.sin(math.radians(r["ra_c"])), math.cos(math.radians(r["ra_c"])),
                     r["dec_c"], r["dec_c"]**2, gb, math.log(r["fwhm"]), gb**2]
                if spec_name == "year_factors":
                    f.extend([1.0 if r["yr"] == y else 0.0 for y in yrs])
            else:  # sky_dust
                gsin = abs(math.sin(math.radians(gb)))
                esin = abs(math.sin(ecl_lat_rad(r["ra_c"], r["dec_c"])))
                f = [r["comp"], math.sin(ang), math.cos(ang), gsin, esin, math.sin(math.radians(r["dec_c"])),
                     math.log1p(r["ebv"]), float(r["yr"]), r["fwhm"], gsin**2]
            raw_feats.append(f)
        nf = len(raw_feats[0])
        means = [sum(row[j] for row in raw_feats) / len(raw_feats) for j in range(nf)]
        sds = [math.sqrt(sum((row[j] - means[j])**2 for row in raw_feats) / (len(raw_feats) - 1)) or 1.0 for j in range(nf)]
        return [[1.0] + [(raw_feats[i][j] - means[j]) / sds[j] for j in range(nf)] + [1.0 if treat_flags[i] else 0.0] for i in range(len(sub_rows))]

    def rate_summary(sub_rows, flags):
        in_r = [r for r, f in zip(sub_rows, flags) if f]
        out_r = [r for r, f in zip(sub_rows, flags) if not f]
        by_m = defaultdict(lambda: [0.0]*8)  # n1,n0,e1,e0,s1,s0,p1,p0
        for r, f in zip(sub_rows, flags):
            g = by_m[r["mo"]]
            i = 0 if f else 1
            g[0+i] += r["n"]; g[2+i] += r["exp"]; g[4+i] += r["score"]; g[6+i] += 1.0
        blocks = list(by_m.values()); nb = len(blocks); rng = random.Random(20261221)
        bp, bm, bs = [], [], []; undef = 0
        for _ in range(args.n_boot):
            s = [0.0]*8
            for _j in range(nb):
                bl = blocks[rng.randrange(nb)]
                for k in range(8): s[k] += bl[k]
            if s[6] > 0 and s[7] > 0 and s[1] > 0:
                bp.append((s[0]/s[6])/(s[1]/s[7]))
                bm.append((s[0]/s[2])/(s[1]/s[3]))
                bs.append((s[4]/s[6])/(s[5]/s[7]))
            else:
                undef += 1
        bp.sort(); bm.sort(); bs.sort()
        return {
            "in_n": sum(r["n"] for r in in_r), "out_n": sum(r["n"] for r in out_r),
            "in_plates": len(in_r), "out_plates": len(out_r),
            "in_minutes": round(sum(r["exp"] for r in in_r), 1), "out_minutes": round(sum(r["exp"] for r in out_r), 1),
            "per_plate": round((sum(r["n"] for r in in_r)/len(in_r))/(sum(r["n"] for r in out_r)/len(out_r)), 6),
            "plate_low": round(bp[int(0.025*len(bp))], 6), "plate_high": round(bp[int(0.975*len(bp))], 6),
            "per_minute": round((sum(r["n"] for r in in_r)/sum(r["exp"] for r in in_r))/(sum(r["n"] for r in out_r)/sum(r["exp"] for r in out_r)), 6),
            "minute_low": round(bm[int(0.025*len(bm))], 6), "minute_high": round(bm[int(0.975*len(bm))], 6),
            "score_per_plate": round((sum(r["score"] for r in in_r)/len(in_r))/(sum(r["score"] for r in out_r)/len(out_r)), 6),
            "score_low": round(bs[int(0.025*len(bs))], 6), "score_high": round(bs[int(0.975*len(bs))], 6),
            "undefined": undef,
        }

    # Shifted-calendar placebo test (preserves relative dates inside each campaign!)
    def shifted_placebo(sub_rows, base_ords, shifts_tuple, obs_flags, base_preds):
        y = [r["n"] for r in sub_rows]
        def rr_pred(fl):
            num = sum(yi for yi, f in zip(y, fl) if f) / max(1e-9, sum(pi for pi, f in zip(base_preds, fl) if f))
            den = sum(yi for yi, f in zip(y, fl) if not f) / max(1e-9, sum(pi for pi, f in zip(base_preds, fl) if not f))
            return num / den
        adj0 = rr_pred(obs_flags)
        clear = [not any((r["ord"] - k) in base_ords for k in range(-14, 15)) for r in sub_rows]
        n_obs = sum(obs_flags)
        cals = []
        for yr_sh in (-5, -4, -3, -2, -1, 1, 2, 3, 4, 5):
            for d_sh in range(-60, 61, 2):
                sh_ords = {o + yr_sh * 365 + d_sh + k for o in base_ords for k in shifts_tuple}
                fl = [(r["ord"] in sh_ords) and cl for r, cl in zip(sub_rows, clear)]
                nf_in = sum(fl)
                if 0.7 * n_obs <= nf_in <= 1.3 * n_obs:
                    cals.append(rr_pred(fl))
        p_pl = (1 + sum(1 for v in cals if v >= adj0)) / (len(cals) + 1) if cals else None
        return round(adj0, 4), len(cals), round(p_pl, 4) if p_pl is not None else None

    rates_rows, model_rows = [], []
    sunlit_surv = [r for r in surv if not r["has_shadow"]]
    assert len(sunlit_surv) == 625

    win_meta = [
        ("US_days_0_2", us_utc_ords, (0, 1, 2)),
        ("US_hours_0_72", us_utc_ords, (0, 1, 2)),
        ("US_days_pm1", us_utc_ords, (-1, 0, 1)),
        ("US_PST_0_2", us_pst_ords, (0, 1, 2)),
        ("US_site_0_2", us_site_ords, (0, 1, 2)),
        ("published_pm1", pub_nuke_ords, (0,)),
    ]

    # Fit null pointing model once for placebo denominator
    X0_all = [row[:-1] for row in build_X(surv, "year_factors", [False]*len(surv))]
    y_all = [r["n"] for r in surv]; off_all = [math.log(r["exp"]/45.0) for r in surv]; g_all = [r["mo"] for r in surv]
    null_preds_all = fit_count_model(y_all, X0_all, off_all, g_all, "NB2")["preds"]

    for wname, b_ords, sh_tup in win_meta:
        fl = [r[wname] for r in surv]
        rates_rows.append({"window": wname, **rate_summary(surv, fl)})
        adj0, n_pl, p_pl = shifted_placebo(surv, b_ords, sh_tup, fl, null_preds_all)
        for spec_name in ("year_factors", "sky_dust", "no_year_dummies"):
            X = build_X(surv, spec_name, fl)
            for fam in ("NB2", "Poisson"):
                if spec_name == "no_year_dummies" and fam == "Poisson":
                    continue
                res = fit_count_model(y_all, X, off_all, g_all, fam)
                model_rows.append({
                    "window": wname, "sample": "all_633", "family": fam, "specification": spec_name,
                    "adjusted": round(res["adjusted"], 6), "low": round(res["low"], 6), "high": round(res["high"], 6),
                    "normal_low": round(res["normal_low"], 6), "normal_high": round(res["normal_high"], 6),
                    "alpha": round(res["alpha"], 6) if res["alpha"] is not None else "",
                    "months": res["months"], "exposed_months": len({r["mo"] for r, f in zip(surv, fl) if f}),
                    "placebo_calendars": n_pl if (spec_name == "year_factors" and fam == "NB2") else "",
                    "placebo_p": p_pl if (spec_name == "year_factors" and fam == "NB2") else "",
                })
        # Direct sunlit-only fit (625 plates with zero modeled obscuration!)
        fl_su = [r[wname] for r in sunlit_surv]
        y_su = [r["n"] for r in sunlit_surv]; off_su = [math.log(r["exp"]/45.0) for r in sunlit_surv]; g_su = [r["mo"] for r in sunlit_surv]
        for spec_name in ("year_factors", "sky_dust"):
            X_su = build_X(sunlit_surv, spec_name, fl_su)
            res = fit_count_model(y_su, X_su, off_su, g_su, "NB2")
            model_rows.append({
                "window": wname, "sample": "sunlit_625", "family": "NB2", "specification": spec_name,
                "adjusted": round(res["adjusted"], 6), "low": round(res["low"], 6), "high": round(res["high"], 6),
                "normal_low": round(res["normal_low"], 6), "normal_high": round(res["normal_high"], 6),
                "alpha": round(res["alpha"], 6), "months": res["months"],
                "exposed_months": len({r["mo"] for r, f in zip(sunlit_surv, fl_su) if f}),
                "placebo_calendars": "", "placebo_p": "",
            })

    # March 1955 influence check on borderline US_days_pm1 Poisson
    sub_no5503 = [r for r in surv if r["mo"] != "1955-03"]
    fl_no5503 = [r["US_days_pm1"] for r in sub_no5503]
    rates_rows.append({"window": "US_days_pm1_exclude_195503", **rate_summary(sub_no5503, fl_no5503)})
    res_p55 = fit_count_model([r["n"] for r in sub_no5503], build_X(sub_no5503, "year_factors", fl_no5503),
                              [math.log(r["exp"]/45.0) for r in sub_no5503], [r["mo"] for r in sub_no5503], "Poisson")
    model_rows.append({
        "window": "US_days_pm1_exclude_195503", "sample": "no_195503", "family": "Poisson", "specification": "year_factors",
        "adjusted": round(res_p55["adjusted"], 6), "low": round(res_p55["low"], 6), "high": round(res_p55["high"], 6),
        "normal_low": round(res_p55["normal_low"], 6), "normal_high": round(res_p55["normal_high"], 6),
        "alpha": "", "months": res_p55["months"], "exposed_months": len({r["mo"] for r, f in zip(sub_no5503, fl_no5503) if f}),
        "placebo_calendars": "", "placebo_p": "",
    })

    # Sensitivity: flip the 2 label-vs-Palomar-log disputed large date shifts (XE098, XE128) back to Palomar log (+1d) dates!
    surv_alt = [dict(r) for r in surv]
    alt_dates = {"XE098": date(1955, 3, 17), "XE128": date(1955, 2, 14)}
    for r in surv_alt:
        if r["reg"] in alt_dates:
            nd = alt_dates[r["reg"]]
            r["ord"] = nd.toordinal(); r["yr"] = nd.year; r["mo"] = f"{nd.year}-{nd.month:02d}"; r["doy"] = nd.timetuple().tm_yday
            r["US_days_0_2"] = any((r["ord"] - k) in us_utc_ords for k in (0, 1, 2))
            r["US_days_pm1"] = any((r["ord"] - k) in us_utc_ords for k in (-1, 0, 1))
    disputed_sens = {}
    for wn in ("US_days_0_2", "US_days_pm1"):
        fl_a = [r[wn] for r in surv_alt]
        res_a = fit_count_model([r["n"] for r in surv_alt], build_X(surv_alt, "year_factors", fl_a),
                                [math.log(r["exp"]/45.0) for r in surv_alt], [r["mo"] for r in surv_alt], "NB2")
        disputed_sens[wn] = {"adjusted": round(res_a["adjusted"], 4), "ci95": [round(res_a["low"], 4), round(res_a["high"], 4)]}

    write_csv(os.path.join(args.out_dir, "rates.csv"), rates_rows)
    write_csv(os.path.join(args.out_dir, "models.csv"), model_rows)

    # Leave-one-campaign-out (split US shot dates at gaps > 30 days)
    us_ords_sorted = sorted(us_utc_ords)
    campaigns = []
    cur = [us_ords_sorted[0]]
    for o in us_ords_sorted[1:]:
        if o - cur[-1] > 30:
            campaigns.append((cur[0], cur[-1]))
            cur = [o]
        else:
            cur.append(o)
    campaigns.append((cur[0], cur[-1]))
    camp_rows = []
    for c0, c1 in campaigns:
        kept = [r for r in surv if not (c0 - 1 <= r["ord"] <= c1 + 2)]
        removed = len(surv) - len(kept)
        if removed == 0:
            continue
        yk = [r["n"] for r in kept]; ok = [math.log(r["exp"]/45.0) for r in kept]; gk = [r["mo"] for r in kept]
        for wn in ("US_days_0_2", "US_days_pm1"):
            flk = [r[wn] for r in kept]
            exp_rem = sum(1 for r in surv if (c0 - 1 <= r["ord"] <= c1 + 2) and r[wn])
            for fam, sp in [("NB2", "sky_dust"), ("NB2", "year_factors"), ("Poisson", "year_factors")]:
                res = fit_count_model(yk, build_X(kept, sp, flk), ok, gk, fam)
                camp_rows.append({
                    "window": wn, "family": fam, "specification": sp,
                    "first": date.fromordinal(c0).isoformat(), "last": date.fromordinal(c1).isoformat(),
                    "removed": removed, "exposed_removed": exp_rem,
                    "adjusted": round(res["adjusted"], 6), "low": round(res["low"], 6), "high": round(res["high"], 6),
                })
    write_csv(os.path.join(args.out_dir, "campaigns.csv"), camp_rows)

    # ------------------------------------------------------------------
    # 4. Legacy ML Score-Lineage Audit (resolving 22 vs 31 bijectively!)
    # ------------------------------------------------------------------
    strict_dates = [r["obs_date"].strip() for r in csv.DictReader(open(paths["poss_i_observing_dates_strict.csv"]))]
    strict_set = set(strict_dates)
    us_legacy_ords = set()
    with open(paths["nuclear_tests_1949_1957.csv"]) as f:
        for r in csv.DictReader(f):
            if r["Country"].strip().upper() == "USA":
                o = date.fromisoformat(r["Date"].strip()[:10]).toordinal()
                for k in (-1, 0, 1):
                    us_legacy_ords.add(o + k)
    strict_in_win = [date.fromisoformat(d).toordinal() in us_legacy_ords for d in strict_dates]

    # Load scored_catalog.zip & match bijectively within 1 mas to v2.0.0 release scores!
    with zipfile.ZipFile(paths["scored_catalog.zip"]) as zf, zf.open("scored_catalog.csv") as fh:
        older_rows = []
        for r in csv.DictReader(io.TextIOWrapper(fh, encoding="utf-8")):
            if r["obs_date"] in strict_set:
                older_rows.append((r["obs_date"], float(r["ra"]), float(r["dec"]), float(r["prob"])))
    # Release rows on strict STScI log dates
    rel_by_date_cell = defaultdict(list)
    n_rel_strict = 0
    for reg, ra, dec, prob, idx in all_cands:
        ld = plates_by_reg[reg]["date"]
        if ld in strict_set:
            n_rel_strict += 1
            rel_by_date_cell[(ld, int(round(ra * 1000)), int(round((dec + 90) * 1000)))].append((ra, dec, prob, idx))
    assert len(older_rows) == n_rel_strict == 99933

    rescored_rows = []
    used_rel = set()
    for od, ra, dec, op in older_rows:
        kx, ky = int(round(ra * 1000)), int(round((dec + 90) * 1000))
        best = None
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for rra, rdec, rprob, ridx in rel_by_date_cell.get((od, kx + dx, ky + dy), ()):
                    if ridx in used_rel:
                        continue
                    if angsep_deg(ra, dec, rra, rdec) * 3600.0 <= 0.001:
                        best = (rprob, ridx)
                        break
                if best:
                    break
            if best:
                break
        if best is None:
            raise ValueError("Bijective 1-mas score match failed")
        used_rel.add(best[1])
        rescored_rows.append((od, ra, dec, best[0]))

    leg_rows = []
    for lbl, rows_l in [("distributed_zip", older_rows), ("release_scores_log_dates", rescored_rows)]:
        by_d = Counter()
        for od, _, _, pr in rows_l:
            by_d[od] += pr
        vals_d = [by_d[d] for d in strict_dates]
        in_vals = [v for v, f in zip(vals_d, strict_in_win) if f]
        out_vals = [v for v, f in zip(vals_d, strict_in_win) if not f]
        obs_sum = sum(in_vals)
        rng = random.Random(42)
        n_in_d = len(in_vals)
        exc = 0
        for _ in range(10000):
            if sum(rng.sample(vals_d, n_in_d)) >= obs_sum - 1e-12:
                exc += 1
        # Top decile (top 9,994 breaking ties by input order) at fixed geocentric 8.50 deg cone at 08 UT
        idx_ranked = sorted(range(len(rows_l)), key=lambda i: (rows_l[i][3], i))
        d9_l = [rows_l[i] for i in idx_ranked[len(rows_l) - 9994:]]
        cos85 = math.cos(math.radians(8.50))
        d9_sh = 0
        for od, ra, dec, _ in d9_l:
            jd08 = datetime.fromisoformat(od).replace(tzinfo=timezone.utc).timestamp() / 86400.0 + 2440587.5 + 8.0 / 24.0
            s = setr_audit.sun_unit_vec_eci(jd08, precess_j2000=False)
            u = unit_vec(ra, dec)
            if -(s[0]*u[0] + s[1]*u[1] + s[2]*u[2]) > cos85:
                d9_sh += 1
        leg_rows.append({
            "input": lbl, "candidates": len(rows_l), "positive_days": sum(1 for v in vals_d if v > 0),
            "in_days": n_in_d, "out_days": len(out_vals),
            "in_score": round(obs_sum, 4), "out_score": round(sum(out_vals), 4),
            "ratio": round((obs_sum / n_in_d) / (sum(out_vals) / len(out_vals)), 6),
            "permutation_p": round((1 + exc) / 10001, 5),
            "d9_n": len(d9_l), "d9_shadow": d9_sh,
        })
    write_csv(os.path.join(args.out_dir, "legacy_ml.csv"), leg_rows)

    # Save master summary.json
    summary = {
        "provenance": {"vasco_commit": VASCO_COMMIT, "hill_commit": HILL_COMMIT, "all_10_inputs_sha256_verified": True},
        "set_r": {
            "rows": len(setr_pts), "unassigned": sr_unass, "multi_box": sr_multi,
            "empty_north_plates": sum(1 for r in plates_by_reg if len(setr_by_reg[r]) == 0),
            "low_galactic_lat_lt18": sum(1 for ra, dec in setr_pts if abs(gal_b_deg(ra, dec)) < 18.0),
            "within_1arcsec_of_vasco": sr_match1, "distinct_matches": len(sr_matched_ids),
            "discordant_plate_id": sr_disc,
        },
        "vasco": {
            "rows": len(all_cands), "represented_plates": len(represented_regs), "absent_north_plates": absent_regs,
            "low_galactic_lat_lt18": sum(1 for _, ra, dec, _, _ in all_cands if abs(gal_b_deg(ra, dec)) < 18.0),
            "controls": 63500, "post_sputnik_plates": post_sputnik,
            "date_shifts_days": dict(sorted(shift_counts.items(), key=lambda kv: int(kv[0]))),
            "five_large_date_shifts": big_shifts,
            "disputed_XE098_XE128_nb_sensitivity": disputed_sens,
            "d9_threshold": round(d9_thresh, 6),
            "d9_plate_fano_factor": round(d9_fano, 2),
            "d9_zero_plates": sum(1 for x in d9_per_plate if x == 0),
            "d9_top5_plates": [{"region": r, "d9": d, "total": tot, "d9_pct": round(100*d/tot, 1)} for d, tot, r in d9_top5],
            "d9_top5_share_pct": round(100.0 * sum(x[0] for x in d9_top5) / 10788.0, 2),
        },
        "shadow_density_placebo_cv": placebo_cv,
        "taurus_perseus_sparsity": taurus_audit,
        "changed_72h_vs_days_0_2": sum(1 for r in surv if r["US_days_0_2"] != r["US_hours_0_72"]),
    }
    with open(os.path.join(args.out_dir, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Wrote complete Palomar v2 outputs to {args.out_dir}!", flush=True)


if __name__ == "__main__":
    main()
