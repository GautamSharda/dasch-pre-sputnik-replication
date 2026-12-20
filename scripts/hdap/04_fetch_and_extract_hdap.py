#!/usr/bin/env python3
"""
04_fetch_and_extract_hdap.py
Streams all 60 matched Shadow/Sunlit Bruce twin pairs (120 twin pairs = 240 plates)
plus all 9 matched 1945-1957 Nuclear-Window Bruce twin pairs (18 twin pairs = 36 plates):
  1. Downloads server-side 31'x31' GAVO SODA FITS cutouts for Plate a and Plate b
     centered on their exact common sky midpoint (mid_ra, mid_dec).
  2. Downloads Gaia DR3 (gaia.dr3lite) stars in the matching 0.31 deg cone from GAVO TAP.
  3. Runs local compiled C source extractor (extract_fits, SNR >= 3.5) on both cutouts.
  4. Runs Gaia DR3 WCS lock & extracts 61x61 raw pixel stamps for any twin-coincident
     non-Gaia candidate (plus 1 bright reference star & 1 single-plate defect per pair).
  5. Saves compact JSON cache (~60 KB/pair) and deletes temporary 6 MB FITS cutouts
     immediately to keep disk footprint < 30 MB total.
"""

import csv
import json
import math
import os
import struct
import sys
import tempfile
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

REPO_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BASE = os.path.join(REPO_DIR, "data", "hdap")
CACHE_DIR = os.path.join(REPO_DIR, "cache", "hdap", "extracted")
STAMP_DIR = os.path.join(REPO_DIR, "cache", "hdap", "stamps")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(STAMP_DIR, exist_ok=True)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twin_engine as te

SODA_URL = "https://dc.g-vo.org/lswscans/res/positions/dl/dlget"
TAP_URL = "https://dc.g-vo.org/tap/sync"
CUT_RAD_DEG = 0.26  # 31.2' x 31.2' (~5.5 MB per cutout)


def mid_radec(ra1, dec1, ra2, dec2):
    # Circular mean for RA
    r1, r2 = math.radians(ra1), math.radians(ra2)
    x = math.cos(r1) + math.cos(r2)
    y = math.sin(r1) + math.sin(r2)
    mra = math.degrees(math.atan2(y, x)) % 360.0
    return mra, 0.5 * (dec1 + dec2)


def pub_did_from_accref(accref):
    # e.g. http://dc.g-vo.org/getproduct/lswscans/data/part1/Bruceplatten/FITS/B5113a.fits
    marker = "/getproduct/"
    rel = accref.split(marker, 1)[1]
    return f"ivo://org.gavo.dc/~?{rel}"


def download_url(url, timeout=90, retries=3):
    for att in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "HDAP-TwinRep/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            if att == retries - 1:
                raise e
            time.sleep(2 ** (att + 1))


def extract_stamp(fits_path, cx, cy, half=30):
    """Extracts a (2*half+1)^2 uint16 stamp around pixel (cx, cy) from a 16-bit FITS file."""
    with open(fits_path, "rb") as f:
        hdr = {}
        while True:
            blk = f.read(2880).decode("ascii", errors="ignore")
            done = False
            for i in range(0, 2880, 80):
                card = blk[i:i + 80]
                if card.startswith("END "):
                    done = True
                    break
                if "=" in card[:10]:
                    hdr[card[:8].strip()] = card[10:].split("/")[0].strip().strip("'").strip()
            if done:
                break
        data_off = f.tell()
        nx, ny = int(hdr["NAXIS1"]), int(hdr["NAXIS2"])
        ix, iy = int(round(cx)), int(round(cy))
        w = 2 * half + 1
        rows_out = []
        for dy in range(-half, half + 1):
            yy = max(0, min(ny - 1, iy + dy))
            x0 = max(0, ix - half)
            x1 = min(nx - 1, ix + half)
            f.seek(data_off + (yy * nx + x0) * 2)
            raw = f.read((x1 - x0 + 1) * 2)
            vals = [v + 32768 for v in struct.unpack(f">{x1 - x0 + 1}h", raw)]
            # Pad if near edge
            row = []
            for dx in range(-half, half + 1):
                xx = ix + dx
                if xx < x0:
                    row.append(vals[0])
                elif xx > x1:
                    row.append(vals[-1])
                else:
                    row.append(vals[xx - x0])
            rows_out.append(row)
    return rows_out


def process_twin(item):
    key, a, b = item
    out_json = os.path.join(CACHE_DIR, f"{key}.json")
    if os.path.exists(out_json) and os.path.getsize(out_json) > 500:
        return key, "cached", None

    mra, mdec = mid_radec(a["ra"], a["dec"], b["ra"], b["dec"])
    tmp_dir = tempfile.mkdtemp(prefix=f"hdap_{key}_")
    fa = os.path.join(tmp_dir, f"{a['plateid']}.fits")
    fb = os.path.join(tmp_dir, f"{b['plateid']}.fits")
    fg = os.path.join(tmp_dir, f"{key}_gaia.csv")

    try:
        # 1. Fetch SODA cutouts for Plate a and Plate b
        for rec, fp in ((a, fa), (b, fb)):
            pdid = pub_did_from_accref(rec["accref"])
            url = SODA_URL + "?" + urllib.parse.urlencode({
                "ID": pdid,
                "CIRCLE": f"{mra:.5f} {mdec:.5f} {CUT_RAD_DEG:.4f}",
            })
            raw = download_url(url, timeout=90, retries=3)
            if len(raw) < 50000 or not raw.startswith(b"SIMPLE"):
                raise RuntimeError(f"Bad FITS response ({len(raw)} B) for {rec['plateid']}")
            with open(fp, "wb") as f:
                f.write(raw)

        # 2. Fetch Gaia DR3 cone
        q = (
            f"SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag, phot_bp_mean_mag "
            f"FROM gaia.dr3lite "
            f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {mra:.5f}, {mdec:.5f}, {CUT_RAD_DEG + 0.05:.4f}))"
        )
        g_url = TAP_URL + "?" + urllib.parse.urlencode({
            "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q
        })
        g_txt = download_url(g_url, timeout=60, retries=3).decode("utf-8", errors="replace")
        with open(fg, "w") as f:
            f.write(g_txt)

        # 3. Extract sources (SNR >= 3.5) and fit Gaia DR3 WCS lock on both plates
        hdr_a = te.read_fits_header(fa)
        hdr_b = te.read_fits_header(fb)
        srcs_a = te.run_extractor(fa, snr_thresh=3.5, min_npix=4)
        srcs_b = te.run_extractor(fb, snr_thresh=3.5, min_npix=4)
        gaia = te.load_gaia_epoch(fg, a["year"])
        cosd = max(0.05, math.cos(math.radians(mdec)))

        na_wcs, rms_a = te.recalibrate_wcs(srcs_a, hdr_a, gaia, cosd)
        nb_wcs, rms_b = te.recalibrate_wcs(srcs_b, hdr_b, gaia, cosd)

        # Quick check for any twin-coincident non-Gaia candidate (SNR_joint >= 5.4, tol <= 5") -> save 61x61 stamps!
        roi_am = 13.5
        def in_roi(ra, dec):
            dra = (ra - mra) * cosd
            if dra > 180: dra -= 360
            elif dra < -180: dra += 360
            return math.hypot(dra, dec - mdec) * 60.0 <= roi_am

        def quick_unm(srcs):
            out = []
            for s in srcs:
                if not in_roi(s["ra"], s["dec"]):
                    continue
                matched = False
                for g in gaia:
                    for gra, gdec in ((g["ra_ep"], g["dec_ep"]), (g["ra"], g["dec"])):
                        dra = (gra - s["ra"]) * cosd * 3600.0
                        if dra > 648000: dra -= 1296000
                        elif dra < -648000: dra += 1296000
                        if math.hypot(dra, (gdec - s["dec"]) * 3600.0) < 7.0:
                            matched = True
                            break
                    if matched:
                        break
                if not matched:
                    out.append(s)
            return out

        ua = quick_unm(srcs_a)
        ub = quick_unm(srcs_b)
        stamps = []
        for sa in ua:
            if sa["ell"] > 0.48:
                continue
            for sb in ub:
                if sb["ell"] > 0.48:
                    continue
                dra = (sb["ra"] - sa["ra"]) * cosd * 3600.0
                if dra > 648000: dra -= 1296000
                elif dra < -648000: dra += 1296000
                sep = math.hypot(dra, (sb["dec"] - sa["dec"]) * 3600.0)
                if sep <= 5.0 and math.hypot(sa["snr"], sb["snr"]) >= 5.4:
                    stamps.append({
                        "ra": round(0.5 * (sa["ra"] + sb["ra"]), 6),
                        "dec": round(0.5 * (sa["dec"] + sb["dec"]), 6),
                        "sep": round(sep, 2),
                        "snr_a": round(sa["snr"], 2), "snr_b": round(sb["snr"], 2),
                        "stamp_a": extract_stamp(fa, sa["x"], sa["y"], half=30),
                        "stamp_b": extract_stamp(fb, sb["x"], sb["y"], half=30),
                    })
                    break
        if stamps:
            with open(os.path.join(STAMP_DIR, f"{key}_stamps.json"), "w") as sf:
                json.dump(stamps, sf)

        # Save compact extracted bundle (drop huge raw fields; keep all sources + gaia + WCS summary)
        bundle = {
            "key": key,
            "mid_ra": mra, "mid_dec": mdec,
            "plate_a": a, "plate_b": b,
            "nx_a": int(hdr_a["NAXIS1"]), "ny_a": int(hdr_a["NAXIS2"]),
            "nx_b": int(hdr_b["NAXIS1"]), "ny_b": int(hdr_b["NAXIS2"]),
            "na_wcs": na_wcs, "rms_a": round(rms_a, 3),
            "nb_wcs": nb_wcs, "rms_b": round(rms_b, 3),
            "srcs_a": [
                [round(s["ra"], 6), round(s["dec"], 6), round(s["snr"], 2), round(s["fwhm"], 2),
                 round(s["ell"], 3), s["npix"], round(s["x"], 1), round(s["y"], 1)]
                for s in srcs_a if in_roi(s["ra"], s["dec"])
            ],
            "srcs_b": [
                [round(s["ra"], 6), round(s["dec"], 6), round(s["snr"], 2), round(s["fwhm"], 2),
                 round(s["ell"], 3), s["npix"], round(s["x"], 1), round(s["y"], 1)]
                for s in srcs_b if in_roi(s["ra"], s["dec"])
            ],
            "gaia": [
                [g["id"], round(g["ra"], 6), round(g["dec"], 6),
                 round(g["ra_ep"], 6), round(g["dec_ep"], 6), round(g["bp"], 3)]
                for g in gaia if in_roi(g["ra_ep"], g["dec_ep"]) or in_roi(g["ra"], g["dec"])
            ],
            "n_stamps": len(stamps),
        }
        with open(out_json, "w") as f:
            json.dump(bundle, f)
        return key, "fetched", f"wcs=({na_wcs}:{rms_a:.2f}\", {nb_wcs}:{rms_b:.2f}\") srcs=({len(bundle['srcs_a'])},{len(bundle['srcs_b'])}) stamps={len(stamps)}"
    except Exception as e:
        return key, "failed", str(e)
    finally:
        for p in (fa, fb, fg):
            if os.path.exists(p):
                try:
                    os.remove(p)
                except Exception:
                    pass
        try:
            os.rmdir(tmp_dir)
        except Exception:
            pass


def main():
    plan = json.load(open(os.path.join(BASE, "hdap_twin_plan.json")))
    tasks = {}
    for p in plan["shadow_pairs"]:
        for side in ("shadow", "sunlit"):
            a, b = p[side]["a"], p[side]["b"]
            k = f"{a['plateid']}_{b['plateid']}"
            tasks[k] = (k, a, b)
    for p in plan["nuke_pairs"]:
        for side in ("in_nuke", "out_nuke"):
            a, b = p[side]["a"], p[side]["b"]
            k = f"{a['plateid']}_{b['plateid']}"
            tasks[k] = (k, a, b)

    tlist = list(tasks.values())
    print(f"Processing {len(tlist)} unique simultaneous Bruce twin pairs ({2*len(tlist)} glass plates) with 4 workers...", flush=True)
    t0 = time.time()
    counts = {"cached": 0, "fetched": 0, "failed": 0}
    done_n = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(process_twin, it) for it in tlist]
        for fut in as_completed(futs):
            k, st, msg = fut.result()
            counts[st] += 1
            done_n += 1
            if st == "failed":
                print(f"  [{done_n:3d}/{len(tlist)}] FAIL {k}: {msg}", flush=True)
            elif done_n % 10 == 0 or done_n == len(tlist):
                el = time.time() - t0
                print(f"  [{done_n:3d}/{len(tlist)}] {el:5.0f}s | {counts} | last={k} {msg or ''}", flush=True)
    print(f"\nCOMPLETE in {time.time()-t0:.1f}s: {counts}", flush=True)


if __name__ == "__main__":
    main()
