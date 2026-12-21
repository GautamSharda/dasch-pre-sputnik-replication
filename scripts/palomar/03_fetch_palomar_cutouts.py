#!/usr/bin/env python3
"""
03_fetch_palomar_cutouts.py
Pulls 6 real raw Palomar POSS-I Red (E) and Blue (O) 2.5'x2.5' FITS cutouts directly from
STScI MAST DSS for 3 Set R objects on fully-shadowed plate 08L9/XE422 (1953-01-09) and
3 additional Set R objects (`SU_SetR_1`..`3`).

v2 Audit Note: In v1.0.2, `SU_SetR_1` was queried near `(49.95, 12.44)` — the center of
plate `08RS/XE472` (`1949-11-19`), which is actually 98.6% obscured by Earth's shadow rather
than sunlit. Coordinates are kept unchanged here so the archived FITS files remain reproducible;
v2 figures (`figures/fig6_palomar_red_cutouts_v2.png`) and `data/palomar/v2/cutouts.csv`
explicitly report the true FITS header plate ID and modeled obscuration of every cutout.
"""

import math
import os
import struct
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zlib

REPO_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BASE = os.path.join(REPO_DIR, "data", "palomar")
CUT_DIR = os.path.join(BASE, "dss_cutouts")
os.makedirs(CUT_DIR, exist_ok=True)

DSS_URL = "https://archive.stsci.edu/cgi-bin/dss_search"


def get_setR_near(ra0, dec0, n=3):
    tree = ET.parse(os.path.join(BASE, "setR_cs.xml"))
    root = tree.getroot()
    fields = [el.attrib.get("name") for el in root.iter() if el.tag.endswith("FIELD")]
    hits = []
    for tr in root.iter():
        if tr.tag.endswith("TR"):
            row = dict(zip(fields, [td.text for td in tr]))
            ra, dec = float(row["RA"]), float(row["DEC"])
            if abs(dec - dec0) < 2.5:
                dra = (ra - ra0) * math.cos(math.radians(dec0))
                if abs(dra) < 2.5:
                    hits.append((math.hypot(dra, dec - dec0), ra, dec))
    hits.sort()
    return [(ra, dec) for _, ra, dec in hits[:n]]


def fetch_dss(survey, ra, dec, out_fits):
    if os.path.exists(out_fits) and os.path.getsize(out_fits) > 5000:
        return out_fits
    # DSS wants RA in degrees 0..360 (or h m s) — pass explicit h m s and d m s so DSS never complains!
    rh = int(ra / 15.0)
    rm = int((ra / 15.0 - rh) * 60.0)
    rs = ((ra / 15.0 - rh) * 60.0 - rm) * 60.0
    dsign = "-" if dec < 0 else "+"
    ad = abs(dec)
    dd = int(ad)
    dm = int((ad - dd) * 60.0)
    ds = ((ad - dd) * 60.0 - dm) * 60.0
    params = urllib.parse.urlencode({
        "v": survey,
        "r": f"{rh:02d} {rm:02d} {rs:05.2f}",
        "d": f"{dsign}{dd:02d} {dm:02d} {ds:04.1f}",
        "e": "J2000", "h": "2.5", "w": "2.5", "f": "fits", "c": "none",
    })
    url = f"{DSS_URL}?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "PalomarAudit/1.0"})
    with urllib.request.urlopen(req, timeout=30) as r:
        data = r.read()
    if not data.startswith(b"SIMPLE"):
        raise RuntimeError(f"Non-FITS from DSS {survey}: {data[:200]}")
    with open(out_fits, "wb") as f:
        f.write(data)
    return out_fits


def read_fits_norm(path):
    raw = open(path, "rb").read()
    hdr = {}; pos = 0
    while True:
        blk = raw[pos:pos + 2880].decode("ascii", errors="ignore"); pos += 2880
        done = False
        for i in range(0, 2880, 80):
            c = blk[i:i + 80]
            if c.startswith("END "): done = True; break
            if "=" in c[:10]: hdr[c[:8].strip()] = c[10:].split("/")[0].strip().strip("'").strip()
        if done: break
    nx, ny = int(hdr["NAXIS1"]), int(hdr["NAXIS2"])
    data = struct.unpack(f">{nx * ny}h", raw[pos:pos + nx * ny * 2])
    # Center 61x61 crop
    cx, cy = nx // 2, ny // 2
    half = min(30, cx, cy)
    grid = []
    flat = []
    for dy in range(half, -half - 1, -1):
        row = [data[(cy + dy) * nx + (cx + dx)] for dx in range(-half, half + 1)]
        grid.append(row); flat.extend(row)
    sv = sorted(flat)
    med = sv[len(sv) // 2]
    mad = sorted(abs(v - med) for v in flat)[len(flat) // 2]
    sig = max(1.4826 * mad, 50.0)
    lo, hi = med - 1.5 * sig, med + 9.0 * sig
    out = [[max(0, min(255, int(245 - 235 * (v - lo) / max(hi - lo, 1)))) for v in row] for row in grid]
    return out


def save_png(path, w, h, pix):
    def ch(t, d): return struct.pack(">I", len(d)) + t + d + struct.pack(">I", zlib.crc32(t + d) & 0xffffffff)
    raw = bytearray()
    for y in range(h): raw.append(0); raw.extend(pix[y * w:(y + 1) * w])
    open(path, "wb").write(b"\x89PNG\r\n\x1a\n" + ch(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 0, 0, 0, 0)) + ch(b"IDAT", zlib.compress(bytes(raw), 6)) + ch(b"IEND", b""))


def main():
    # 3 targets on 100%-shadowed plate 08L9 (1953-01-09, ra=110.06, dec=+17.70)
    # 3 targets on sunlit burst plate 08BW (1953-01-10, ra=94.7?, let's pick near 07WD 1952-07-19 & 08L9)
    sh_pts = get_setR_near(110.06, 17.70, 3)
    # Also find center of 08BW and 07WD from SurveyPlateList.txt
    su_pts = get_setR_near(49.95, 12.44, 1) + get_setR_near(200.0, 30.0, 2)
    targets = [(f"SH_08L9_{i+1}", ra, dec) for i, (ra, dec) in enumerate(sh_pts)] + \
              [(f"SU_SetR_{i+1}", ra, dec) for i, (ra, dec) in enumerate(su_pts)]

    rows = []
    for tag, ra, dec in targets:
        fr = fetch_dss("poss1_red", ra, dec, os.path.join(CUT_DIR, f"{tag}_red.fits"))
        fb = fetch_dss("poss1_blue", ra, dec, os.path.join(CUT_DIR, f"{tag}_blue.fits"))
        print(f"Fetched {tag} ({ra:.4f}, {dec:+.4f}): Red + Blue FITS OK")
        rows.append((tag, read_fits_norm(fr), read_fits_norm(fb)))

    # Render 6 rows x 2 cols (Left = POSS-I Red E, Right = POSS-I Blue O), 2x zoomed (122x122 each)
    W = 260
    H = len(rows) * 130
    canvas = bytearray([235] * (W * H))
    for r_idx, (tag, nr, nb) in enumerate(rows):
        y0 = r_idx * 130 + 4
        for j, img in enumerate((nr, nb)):
            x0 = 4 + j * 130
            hh, ww = len(img), len(img[0])
            for yy in range(hh):
                for xx in range(ww):
                    v = img[yy][xx]
                    for dy in (0, 1):
                        for dx in (0, 1):
                            if y0 + yy * 2 + dy < H and x0 + xx * 2 + dx < W:
                                canvas[(y0 + yy * 2 + dy) * W + (x0 + xx * 2 + dx)] = v
    out_png = os.path.join(BASE, "palomar_setR_red_vs_blue.png")
    save_png(out_png, W, H, bytes(canvas))
    print("Saved", out_png)


if __name__ == "__main__":
    main()
