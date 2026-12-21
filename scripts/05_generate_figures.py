#!/usr/bin/env python3
"""
05_generate_figures.py
Historical v1 figure renderer; outputs are not figures for the revised manuscript.

Generates archival figures (vector .svg and high-DPI .png):
  1. figures/fig1_fits_cutouts.{png,svg}  - 2x4 gallery of real 1936-1952 Harvard DASCH FITS glass-plate cutouts
  2. figures/fig2_forest_plot.{png,svg}   - Forest plot of Rate Ratios & 95% CIs across all hardened replication arms
  3. figures/fig3_emulsion_trap.{png,svg} - Forensic breakdown of the emulsion-batch false-positive mechanism

Pure Python stdlib generates the FITS crops and standalone SVGs; on macOS, Swift CoreGraphics/CoreText
renders crisp anti-aliased high-DPI PNGs with zero third-party Python dependencies.
"""

import base64
import csv
import gzip
import json
import math
import os
import statistics
import struct
import subprocess
import tempfile
import zlib

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(REPO_DIR, "data")
FIG_DIR = os.path.join(REPO_DIR, "figures", "legacy-v1")
os.makedirs(FIG_DIR, exist_ok=True)


def write_png_gray(path, width, height, pixels_u8):
    """Pure-Python 8-bit grayscale PNG writer."""
    def chunk(tag, data):
        crc = zlib.crc32(tag + data) & 0xFFFFFFFF
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", crc)
    raw = bytearray()
    for y in range(height):
        raw.append(0)
        raw.extend(pixels_u8[y * width:(y + 1) * width])
    ihdr = struct.pack(">IIBBBBB", width, height, 8, 0, 0, 0, 0)
    png = (
        b"\x89PNG\r\n\x1a\n"
        + chunk(b"IHDR", ihdr)
        + chunk(b"IDAT", zlib.compress(bytes(raw), 6))
        + chunk(b"IEND", b"")
    )
    if path:
        with open(path, "wb") as f:
            f.write(png)
    return png


def read_fits_crop(fits_gz_path, cx=417, cy=417, half=55):
    """Reads a DASCH BITPIX=16 gzipped FITS cutout and returns an inverted astronomical grayscale crop."""
    raw = gzip.open(fits_gz_path, "rb").read()
    hdr = {}
    pos = 0
    while True:
        blk = raw[pos:pos + 2880].decode("ascii", errors="ignore")
        pos += 2880
        done = False
        for i in range(0, 2880, 80):
            card = blk[i:i + 80]
            if card.startswith("END "):
                done = True
                break
            if "=" in card[:10]:
                k = card[:8].strip()
                v = card[10:].split("/")[0].strip().strip("'").strip()
                hdr[k] = v
        if done:
            break
    nx = int(hdr["NAXIS1"])
    ny = int(hdr["NAXIS2"])
    data = struct.unpack(f">{nx * ny}h", raw[pos:pos + nx * ny * 2])

    # Extract box [cy-half .. cy+half] x [cx-half .. cx+half], flip Y so North is UP
    w = 2 * half + 1
    h = 2 * half + 1
    crop_vals = []
    for dy in range(half, -half - 1, -1):
        yy = max(0, min(ny - 1, cy + dy))
        row_off = yy * nx
        for dx in range(-half, half + 1):
            xx = max(0, min(nx - 1, cx + dx))
            crop_vals.append(data[row_off + xx])

    # Robust local sky background & noise estimation via MAD
    svals = sorted(crop_vals)
    med = svals[len(svals) // 2]
    mad = sorted(abs(v - med) for v in crop_vals)[len(crop_vals) // 2]
    sigma = max(1.4826 * mad, 40.0)

    # Inverted astronomical stretch (asinh for graceful dynamic range: sky ~242, bright stars ~12)
    lo = med - 1.5 * sigma
    scale = 3.5 * sigma
    hi_asinh = math.asinh((14.0 * sigma) / scale)
    pixels = bytearray(w * h)
    for i, v in enumerate(crop_vals):
        t = (v - lo) / scale
        if t <= 0.0:
            norm = 0.0
        else:
            norm = min(1.0, math.asinh(t) / hi_asinh)
        # Invert: dark ink on light photographic paper
        pixels[i] = int(round(246.0 - 236.0 * norm))
    return w, h, bytes(pixels)


def build_figure_data():
    """Assembles exact verified numbers and FITS crops for all 3 figures."""
    with open(os.path.join(DATA_DIR, "hardened_results.json")) as f:
        res = json.load(f)
    with open(os.path.join(DATA_DIR, "skybot_and_upper_bounds.json")) as f:
        sb = json.load(f)
    with open(os.path.join(DATA_DIR, "clean_pairs_records.json")) as f:
        cp = json.load(f)
    with open(os.path.join(DATA_DIR, "cutout_manifest.json")) as f:
        man = json.load(f)

    # Read exposure table for Figure 3 waterfall (pre_shadow lim >= 16.0 FB25_sharp_round)
    rows = {}
    with open(os.path.join(DATA_DIR, "hardened_exposures.csv")) as f:
        for r in csv.DictReader(f):
            rows[(r["arm"], r["plate_id"], r["patch_id"])] = r

    diffs_160 = []
    for a, b in cp["pre_shadow"]:
        if a["limMagAtlas"] >= 16.0:
            ra = rows[("pre_shadow", a["plate_id"], a["patch_id"])]
            rb = rows[("pre_shadow", b["plate_id"], b["patch_id"])]
            fa, fb = int(ra["FB25_sharp_round"]), int(rb["FB25_sharp_round"])
            diffs_160.append({
                "diff": fb - fa,
                "sh": fa, "su": fb,
                "sh_plate": a["plate_id"], "su_plate": b["plate_id"],
                "su_yr": b["expdate"][:4],
                "series": a["series"],
            })
    diffs_160.sort(key=lambda x: x["diff"], reverse=True)

    # Extract 8 FITS crops into temp PNG files for CoreGraphics + base64 for SVGs
    crop_dir = tempfile.mkdtemp(prefix="dasch_crops_")
    by_tag = {it["tag"]: it for it in man}
    panel_specs = [
        ("ast1_Danmark",      417, 417, 52, True,  "(a) Asteroid (2117) Danmark", "mf38327 · 1949-05-25 · IN SHADOW", "m = 16.83 (V = 15.6) · sep = 4.2\"", "#0b6e4f"),
        ("ast2_Menzel",       417, 417, 52, True,  "(b) Asteroid (1967) Menzel",  "mf32488 · 1944-05-17 · IN SHADOW", "m = 16.31 (V = 15.5) · sep = 11.4\"", "#0b6e4f"),
        ("ast3_1998KX48",     417, 417, 52, True,  "(c) (11732) 1998 KX48",       "mf22033 · 1936-07-15 · IN SHADOW", "62-yr precovery · m = 16.56 · 4.4\"", "#0b6e4f"),
        ("t2_shadow2",        417, 417, 52, True,  "(d) Shadow Tier 2 Candidate", "mf40372 · 1952-11-09 · IN SHADOW", "m = 13.53 (lim 15.7) · bit25 = 0", "#1d4ed8"),
        ("t2_shadow",         417, 417, 52, True,  "(e) Bright Shadow Tier 2",    "b69963 · 1944-11-10 · IN SHADOW",  "m = 12.87 (lim 16.2) · bit25 = 0", "#1d4ed8"),
        ("t2_sunlit",         417, 417, 52, True,  "(f) Sunlit Tier 2 (Coarse PSF)", "rb11796 · 1942-08-13 · SUNLIT",   "m = 12.85 · broad smudge / 3-in lens", "#b45309"),
        ("art_double_exp",    373, 581, 66, False, "(g) Caught Double-Exposure",  "mf22035 · 1936-07-16 · REJECTED",  "Unlogged (+10.9, -1.9) px ghosting", "#b91c1c"),
        ("art_emulsion_1945", 417, 417, 52, True,  "(h) 1945 Emulsion Speck",     "mf33844 · 1945-04-12 · SUNLIT",    "m = 16.60 · faint bit25 defect batch", "#b91c1c"),
    ]

    crops = []
    for tag, cx, cy, half, reticle, title, sub1, sub2, accent in panel_specs:
        it = by_tag[tag]
        fpath = it["path"] if os.path.isabs(it["path"]) else os.path.join(REPO_DIR, it["path"])
        w, h, pix = read_fits_crop(fpath, cx=cx, cy=cy, half=half)
        cpath = os.path.join(crop_dir, f"{tag}.png")
        png_bytes = write_png_gray(cpath, w, h, pix)
        crops.append({
            "tag": tag, "png_path": cpath, "b64": base64.b64encode(png_bytes).decode("ascii"),
            "w": w, "h": h, "half": half, "reticle": reticle,
            "title": title, "sub1": sub1, "sub2": sub2, "accent": accent,
        })

    # Forest plot rows
    pre = res["pre_shadow_all"]
    pre160 = res["pre_shadow_160"]
    pre165 = res["pre_shadow_165"]
    nuke = res["nuke_window_all"]
    st = sb["stats"]

    forest_rows = [
        {"kind": "header", "label": "PHOTOMETRIC CALIBRATION CONTROLS (Arm 1, N = 241 unique-night pairs, 482 plates)"},
        {"kind": "row", "label": "Matched ATLAS Reference Stars", "n": "8,725 / 8,901", "rr": pre["Control: Matched ATLAS Stars"]["rr"], "lo": pre["Control: Matched ATLAS Stars"]["ci95_lo"], "hi": pre["Control: Matched ATLAS Stars"]["ci95_hi"], "p": "p = 0.21 (2s)", "color": "#475569", "bold": False},
        {"kind": "row", "label": "Matched Faint Stars (≤ 1 mag above limit)", "n": "3,009 / 3,075", "rr": pre["Control: Matched FAINT Stars"]["rr"], "lo": pre["Control: Matched FAINT Stars"]["ci95_lo"], "hi": pre["Control: Matched FAINT Stars"]["ci95_hi"], "p": "p = 0.50 (2s)", "color": "#475569", "bold": False},

        {"kind": "header", "label": "ARM 1: PRE-SPUTNIK 3D TOPOCENTRIC EARTH'S SHADOW (1935–1953, lim ≥ 15.0, N = 241 pairs)"},
        {"kind": "row", "label": "Tier 0: All Unmatched Detections", "n": "1,431 / 1,453", "rr": pre["Tier 0: All Unmatched"]["rr"], "lo": pre["Tier 0: All Unmatched"]["ci95_lo"], "hi": pre["Tier 0: All Unmatched"]["ci95_hi"], "p": "p = 0.459", "color": "#2563eb", "bold": False},
        {"kind": "row", "label": "Tier 1b: Unmatched Non-Defect (bit25 = 0)", "n": "522 / 440", "rr": pre["Tier 1b: Unmatched (No bit25)"]["rr"], "lo": pre["Tier 1b: Unmatched (No bit25)"]["ci95_lo"], "hi": pre["Tier 1b: Unmatched (No bit25)"]["ci95_hi"], "p": "p = 0.804", "color": "#2563eb", "bold": False},
        {"kind": "row", "label": "Tier 2 [PRIMARY]: Bright Round PSF (Ast-Sub)", "n": "93 / 100", "rr": st["pre_shadow_all_non_ast"]["rr"], "lo": st["pre_shadow_all_non_ast"]["rr_ci95"][0], "hi": st["pre_shadow_all_non_ast"]["rr_ci95"][1], "p": "p = 0.395", "color": "#0f172a", "bold": True},
        {"kind": "row", "label": "Tier 2: Binary Plate Presence (≥ 1 detection)", "n": "48 / 49", "rr": pre["Tier 2: Binary Presence (>=1)"]["rr"], "lo": pre["Tier 2: Binary Presence (>=1)"]["ci95_lo"], "hi": pre["Tier 2: Binary Presence (>=1)"]["ci95_hi"], "p": "p = 0.498", "color": "#2563eb", "bold": False},
        {"kind": "row", "label": "Tier 2c: Star-like + Non-Defect (bit25 = 0)", "n": "36 / 43", "rr": pre["Tier 2c: Starlike + No bit25"]["rr"], "lo": pre["Tier 2c: Starlike + No bit25"]["ci95_lo"], "hi": pre["Tier 2c: Starlike + No bit25"]["ci95_hi"], "p": "p = 0.351", "color": "#2563eb", "bold": False},
        {"kind": "row", "label": "Tier 2b: Ultra-Bright (≥ 1 mag, ell ≤ 0.25)", "n": "17 / 20", "rr": pre["Tier 2b: Ultra-Bright (>=1m,e<.25)"]["rr"], "lo": pre["Tier 2b: Ultra-Bright (>=1m,e<.25)"]["ci95_lo"], "hi": pre["Tier 2b: Ultra-Bright (>=1m,e<.25)"]["ci95_hi"], "p": "p = 0.385", "color": "#2563eb", "bold": False},

        {"kind": "header", "label": "ARM 1 ULTRA-DEEP SUBSETS (Approaching POSS-I Depth, Asteroid-Subtracted Tier 2)"},
        {"kind": "row", "label": "Deep Plates: lim ≥ 16.0 (N = 86 pairs)", "n": "43 / 47", "rr": st["pre_shadow_160_non_ast"]["rr"], "lo": st["pre_shadow_160_non_ast"]["rr_ci95"][0], "hi": st["pre_shadow_160_non_ast"]["rr_ci95"][1], "p": "p = 0.415", "color": "#0d9488", "bold": False},
        {"kind": "row", "label": "Ultra-Deep: lim ≥ 16.5 up to 18.2 (N = 56)", "n": "37 / 39", "rr": st["pre_shadow_165_non_ast"]["rr"], "lo": st["pre_shadow_165_non_ast"]["rr_ci95"][0], "hi": st["pre_shadow_165_non_ast"]["rr_ci95"][1], "p": "p = 0.471", "color": "#0d9488", "bold": False},

        {"kind": "header", "label": "ARM 3: 1945–1957 SUNLIT ATMOSPHERIC NUCLEAR-TEST WINDOWS (±1 day, N = 40 pairs)"},
        {"kind": "row", "label": "Matched ATLAS Stars (Nuclear Control)", "n": "959 / 942", "rr": nuke["Control: Matched ATLAS Stars"]["rr"], "lo": nuke["Control: Matched ATLAS Stars"]["ci95_lo"], "hi": nuke["Control: Matched ATLAS Stars"]["ci95_hi"], "p": "p = 0.49 (2s)", "color": "#475569", "bold": False},
        {"kind": "row", "label": "Tier 0: All Unmatched (In vs Out Window)", "n": "113 / 154", "rr": nuke["Tier 0: All Unmatched"]["rr"], "lo": nuke["Tier 0: All Unmatched"]["ci95_lo"], "hi": nuke["Tier 0: All Unmatched"]["ci95_hi"], "p": "p_exc = 0.802", "color": "#d97706", "bold": False},
        {"kind": "row", "label": "Tier 2 [PRIMARY]: Bright Round PSF", "n": "12 / 10", "rr": nuke["Tier 2 [PRIMARY]: Bright Round PSF"]["rr"], "lo": nuke["Tier 2 [PRIMARY]: Bright Round PSF"]["ci95_lo"], "hi": min(nuke["Tier 2 [PRIMARY]: Bright Round PSF"]["ci95_hi"], 5.8), "hi_clip": True, "hi_true": nuke["Tier 2 [PRIMARY]: Bright Round PSF"]["ci95_hi"], "p": "p_exc = 0.441", "color": "#b45309", "bold": True},
        {"kind": "row", "label": "Tier 2c: Star-like + Non-Defect (bit25 = 0)", "n": "5 / 8", "rr": nuke["Tier 2c: Starlike + No bit25"]["rr"], "lo": max(nuke["Tier 2c: Starlike + No bit25"]["ci95_lo"], 0.16), "lo_clip": True, "hi": min(nuke["Tier 2c: Starlike + No bit25"]["ci95_hi"], 5.8), "hi_clip": True, "hi_true": nuke["Tier 2c: Starlike + No bit25"]["ci95_hi"], "p": "p_exc = 0.626", "color": "#d97706", "bold": False},
    ]

    trap_steps = [
        {"title": "1. Naive Pairing (Pilot)", "sub": "Multi-plate nights + cross-decade pairs (N = 135)", "counts": "167 vs 285", "rr": 0.586, "lo": 0.41, "hi": 0.84, "stat": "z = −2.63, p = 0.0045*", "color": "#dc2626"},
        {"title": "2. Unique-Night + |Δyr| ≤ 3 yr", "sub": "Same pilot data, deduplicated (N = 100)", "counts": "90 vs 104", "rr": 0.865, "lo": 0.57, "hi": 1.31, "stat": "z = −0.65, p = 0.28 (NS)", "color": "#2563eb"},
        {"title": "3. Hardened 54-Patch Survey", "sub": "Out-of-sample unique-night pairs (N = 241)", "counts": "315 vs 373", "rr": 0.845, "lo": 0.632, "hi": 1.127, "stat": "70/70 pairs, p = 0.134 (NS)", "color": "#0d9488"},
        {"title": "4. Deep Subset Binary Presence", "sub": "Plates with ≥ 1 speck, lim ≥ 16.0 (N = 86)", "counts": "49/86 vs 46/86", "rr": 1.065, "lo": 0.83, "hi": 1.37, "stat": "Sh > Su, 30 vs 28 pairs (NS)", "color": "#0f766e"},
    ]

    # Figure 4: Heidelberg simultaneous twin-tube stamps (Plate A vs Plate B)
    hdap_stamps_path = os.path.join(DATA_DIR, "hdap", "hdap_fig4_stamps.json")
    hdap_panels = []
    if os.path.exists(hdap_stamps_path):
        hs = json.load(open(hdap_stamps_path))

        def stamp_to_png(grid, path, asinh_k=3.5):
            h = len(grid)
            w = len(grid[0])
            flat = [v for row in grid for v in row]
            sv = sorted(flat)
            med = sv[len(sv) // 2]
            mad = sorted(abs(v - med) for v in flat)[len(flat) // 2]
            sig = max(1.4826 * mad, 150.0)
            lo = med - 1.5 * sig
            scale = asinh_k * sig
            hi_a = math.asinh((12.0 * sig) / scale)
            pix = bytearray(w * h)
            idx = 0
            for row in reversed(grid):
                for v in row:
                    t = (v - lo) / scale
                    norm = 0.0 if t <= 0 else min(1.0, math.asinh(t) / hi_a)
                    pix[idx] = int(round(246.0 - 236.0 * norm))
                    idx += 1
            write_png_gray(path, w, h, bytes(pix))
            return w, h

        specs4 = [
            ("real_1", hs["real_1"]["stamp"]["stamp_a"], hs["real_1"]["stamp"]["stamp_b"], True,
             "1. Real Sky Object (Verified Pan-STARRS)",
             "B4475a vs. B4476b · 1921 · IN SHADOW",
             "m = 12.3 · locked to 0.27\" on BOTH plates", "#0b6e4f"),
            ("real_2", hs["real_2"]["stamp"]["stamp_a"], hs["real_2"]["stamp"]["stamp_b"], True,
             "2. Real Persistent Binary / Galaxy",
             "B7662a vs. B7663b · 1957 · SUNLIT",
             "Confirmed on 2 nights · locked to 0.96\"", "#0b6e4f"),
            ("flaw_rej", hs["flaw_rejection"]["stamp_a"], hs["flaw_rejection"]["stamp_b"], False,
             "3. Film Flaws Killed by Twin Hardware",
             "B5113a vs. B5114b · 1926 · 5' × 5' crop",
             "Giant scratch + specks on A vanish on B; real stars match", "#1d4ed8"),
            ("pinhole", hs["pinhole"]["stamp"]["stamp_a"], hs["pinhole"]["stamp"]["stamp_b"], True,
             "4. Rejected Loose Pinhole Overlap",
             "B4447a vs. B4448b · 1921 · Orion (886 flaws)",
             "Tiny 4-px pinholes (2.9\" off) · matches shifted bg (5.3)", "#b91c1c"),
        ]
        for tag, ga, gb, ret, title, sub1, sub2, accent in specs4:
            pa = os.path.join(crop_dir, f"hdap_{tag}_a.png")
            pb = os.path.join(crop_dir, f"hdap_{tag}_b.png")
            stamp_to_png(ga, pa)
            stamp_to_png(gb, pb)
            hdap_panels.append({
                "tag": tag, "png_a": pa, "png_b": pb, "reticle": ret,
                "title": title, "sub1": sub1, "sub2": sub2, "accent": accent,
            })

    # Figure 5: Palomar POSS-I Red (E) vs Blue (O) DSS FITS cutouts
    pal_dir = os.path.join(DATA_DIR, "palomar", "dss_cutouts")
    pal_panels = []
    if os.path.isdir(pal_dir):
        def dss_fits_to_png(fpath, out_png):
            raw = open(fpath, "rb").read()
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
            cx, cy = nx // 2, ny // 2
            half = min(30, cx, cy)
            vals = []
            for dy in range(half, -half - 1, -1):
                for dx in range(-half, half + 1):
                    vals.append(data[(cy + dy) * nx + (cx + dx)])
            sv = sorted(vals)
            med = sv[len(sv) // 2]
            mad = sorted(abs(v - med) for v in vals)[len(vals) // 2]
            sig = max(1.4826 * mad, 50.0)
            lo, hi = med - 1.5 * sig, med + 9.0 * sig
            w = 2 * half + 1
            pix = bytes(max(0, min(255, int(245 - 235 * (v - lo) / max(hi - lo, 1)))) for v in vals)
            write_png_gray(out_png, w, w, pix)

        pspecs = [
            ("SH_08L9_1", "1. Set R Inside 100% Shadow", "Plate 08L9 · 1953-01-09 · IN SHADOW", "Sharp Red-only dot; absent on Blue O", "#1d4ed8"),
            ("SH_08L9_2", "2. Set R Inside 100% Shadow", "Plate 08L9 · 1953-01-09 · 38 dots on plate", "Identical Red-only speck in umbra", "#1d4ed8"),
            ("SU_SetR_1", "3. Set R in Full Sunlight",   "Sunlit POSS-I field · Set R vetted", "Crisp isolated Red-only dot; empty Blue O", "#b45309"),
            ("SU_SetR_2", "4. Set R in Full Sunlight",   "Sunlit POSS-I field · Set R vetted", "Indistinguishable from shadowed 08L9", "#b45309"),
        ]
        for tag, title, sub1, sub2, accent in pspecs:
            fr = os.path.join(pal_dir, f"{tag}_red.fits")
            fb = os.path.join(pal_dir, f"{tag}_blue.fits")
            if os.path.exists(fr) and os.path.exists(fb):
                pr = os.path.join(crop_dir, f"pal_{tag}_r.png")
                pb = os.path.join(crop_dir, f"pal_{tag}_b.png")
                dss_fits_to_png(fr, pr)
                dss_fits_to_png(fb, pb)
                pal_panels.append({
                    "tag": tag, "png_r": pr, "png_b": pb,
                    "title": title, "sub1": sub1, "sub2": sub2, "accent": accent,
                })

    return {"crops": crops, "forest_rows": forest_rows, "trap_steps": trap_steps, "diffs_160": diffs_160, "hdap_panels": hdap_panels, "pal_panels": pal_panels}


def write_svgs(fdata):
    """Writes standalone vector SVG versions of all 3 figures (zero dependencies)."""
    # 1. SVG Figure 1 (FITS gallery)
    W, H = 1600, 940
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="48" y="48" font-family="Helvetica Neue, Arial, sans-serif" font-size="24" font-weight="700" fill="#0f172a">Figure 1. Real Harvard DASCH DR7 Glass-Plate FITS Scan Verification (1936-1952)</text>',
        '<text x="48" y="74" font-family="Helvetica Neue, Arial, sans-serif" font-size="14" fill="#475569">Inverted astronomical grayscale (asinh stretch, North up, East left, 1.44"/px; ~2.5\' x 2.5\' crops). Open reticles mark catalog coordinates.</text>',
    ]
    pw, ph = 350, 380
    for idx, c in enumerate(fdata["crops"]):
        col, row = idx % 4, idx // 4
        x0 = 48 + col * 384
        y0 = 104 + row * 408
        img_sz = 280
        ix, iy = x0 + 35, y0 + 12
        parts.append(f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" rx="8" fill="#f8fafc" stroke="#e2e8f0" stroke-width="1.2"/>')
        parts.append(f'<image x="{ix}" y="{iy}" width="{img_sz}" height="{img_sz}" href="data:image/png;base64,{c["b64"]}" image-rendering="pixelated"/>')
        parts.append(f'<rect x="{ix}" y="{iy}" width="{img_sz}" height="{img_sz}" fill="none" stroke="#94a3b8" stroke-width="1"/>')
        if c["reticle"]:
            rcx, rcy = ix + img_sz / 2, iy + img_sz / 2
            parts.append(f'<line x1="{rcx-20}" y1="{rcy}" x2="{rcx-8}" y2="{rcy}" stroke="{c["accent"]}" stroke-width="2"/>')
            parts.append(f'<line x1="{rcx+8}" y1="{rcy}" x2="{rcx+20}" y2="{rcy}" stroke="{c["accent"]}" stroke-width="2"/>')
            parts.append(f'<line x1="{rcx}" y1="{rcy-20}" x2="{rcx}" y2="{rcy-8}" stroke="{c["accent"]}" stroke-width="2"/>')
            parts.append(f'<line x1="{rcx}" y1="{rcy+8}" x2="{rcx}" y2="{rcy+20}" stroke="{c["accent"]}" stroke-width="2"/>')
        # 30 arcsec scale bar (~20.8 FITS px)
        sb_px = (30.0 / 1.44) * (img_sz / c["w"])
        parts.append(f'<line x1="{ix+14}" y1="{iy+img_sz-14}" x2="{ix+14+sb_px:.1f}" y2="{iy+img_sz-14}" stroke="#0f172a" stroke-width="3"/>')
        parts.append(f'<text x="{ix+14+sb_px/2:.1f}" y="{iy+img_sz-20}" text-anchor="middle" font-family="Helvetica Neue, Arial" font-size="11" font-weight="700" fill="#0f172a">30"</text>')
        parts.append(f'<text x="{x0+14}" y="{iy+img_sz+26}" font-family="Helvetica Neue, Arial" font-size="14" font-weight="700" fill="{c["accent"]}">{c["title"].replace("&","&amp;")}</text>')
        parts.append(f'<text x="{x0+14}" y="{iy+img_sz+46}" font-family="Helvetica Neue, Arial" font-size="12" fill="#334155">{c["sub1"].replace("&","&amp;")}</text>')
        parts.append(f'<text x="{x0+14}" y="{iy+img_sz+64}" font-family="Helvetica Neue, Arial" font-size="12" fill="#64748b">{c["sub2"].replace("&","&amp;")}</text>')
    parts.append("</svg>")
    with open(os.path.join(FIG_DIR, "fig1_fits_cutouts.svg"), "w") as f:
        f.write("\n".join(parts))


def render_pngs_with_swift(fdata):
    """Uses native macOS CoreGraphics + CoreText via Swift to render publication-grade Retina PNGs."""
    payload_path = os.path.join(tempfile.gettempdir(), "dasch_fig_payload.json")
    with open(payload_path, "w") as f:
        json.dump(fdata, f)

    swift_code = r'''
import Foundation
import CoreGraphics
import CoreText
import ImageIO

func hexColor(_ hex: String, alpha: CGFloat = 1.0) -> CGColor {
    let s = hex.replacingOccurrences(of: "#", with: "")
    var v: UInt64 = 0
    Scanner(string: s).scanHexInt64(&v)
    let r = CGFloat((v >> 16) & 0xFF) / 255.0
    let g = CGFloat((v >> 8) & 0xFF) / 255.0
    let b = CGFloat(v & 0xFF) / 255.0
    return CGColor(red: r, green: g, blue: b, alpha: alpha)
}

func makeCtx(_ w: Int, _ h: Int) -> CGContext {
    let cs = CGColorSpaceCreateDeviceRGB()
    let ctx = CGContext(data: nil, width: w, height: h, bitsPerComponent: 8, bytesPerRow: 0,
                        space: cs, bitmapInfo: CGImageAlphaInfo.premultipliedLast.rawValue)!
    ctx.setAllowsAntialiasing(true)
    ctx.setShouldAntialias(true)
    ctx.setAllowsFontSmoothing(true)
    // Flip to top-down coordinates
    ctx.translateBy(x: 0, y: CGFloat(h))
    ctx.scaleBy(x: 1, y: -1)
    ctx.setFillColor(hexColor("#ffffff"))
    ctx.fill(CGRect(x: 0, y: 0, width: w, height: h))
    return ctx
}

func drawText(_ ctx: CGContext, _ text: String, x: CGFloat, y: CGFloat, size: CGFloat,
              bold: Bool = false, color: String = "#0f172a", align: String = "left") {
    let fname = bold ? "HelveticaNeue-Bold" : "HelveticaNeue"
    let font = CTFontCreateWithName(fname as CFString, size, nil)
    let attrs: [CFString: Any] = [kCTFontAttributeName: font, kCTForegroundColorAttributeName: hexColor(color)]
    let astr = CFAttributedStringCreate(nil, text as CFString, attrs as CFDictionary)!
    let line = CTLineCreateWithAttributedString(astr)
    let bounds = CTLineGetBoundsWithOptions(line, [])
    var dx = x
    if align == "center" { dx = x - bounds.width / 2.0 }
    else if align == "right" { dx = x - bounds.width }
    ctx.saveGState()
    ctx.textMatrix = CGAffineTransform(scaleX: 1, y: -1)
    ctx.textPosition = CGPoint(x: dx, y: y)
    CTLineDraw(line, ctx)
    ctx.restoreGState()
}

func savePNG(_ ctx: CGContext, _ path: String) {
    let img = ctx.makeImage()!
    let dest = CGImageDestinationCreateWithURL(URL(fileURLWithPath: path) as CFURL, "public.png" as CFString, 1, nil)!
    CGImageDestinationAddImage(dest, img, nil)
    if !CGImageDestinationFinalize(dest) { fatalError("Failed saving \(path)") }
}

func loadPNG(_ path: String) -> CGImage {
    let src = CGImageSourceCreateWithURL(URL(fileURLWithPath: path) as CFURL, nil)!
    return CGImageSourceCreateImageAtIndex(src, 0, nil)!
}

func drawRoundRect(_ ctx: CGContext, _ rect: CGRect, r: CGFloat, fill: String?, stroke: String?, lw: CGFloat = 1.0) {
    let p = CGPath(roundedRect: rect, cornerWidth: r, cornerHeight: r, transform: nil)
    ctx.addPath(p)
    if let f = fill {
        ctx.setFillColor(hexColor(f))
        if stroke != nil { ctx.fillPath() ; ctx.addPath(p) } else { ctx.fillPath() }
    }
    if let s = stroke {
        ctx.setStrokeColor(hexColor(s))
        ctx.setLineWidth(lw)
        ctx.strokePath()
    }
}

let args = CommandLine.arguments
let payloadURL = URL(fileURLWithPath: args[1])
let figDir = args[2]
let rawData = try! Data(contentsOf: payloadURL)
let root = try! JSONSerialization.jsonObject(with: rawData) as! [String: Any]

// =========================================================================
// FIGURE 1: 2x4 Real Harvard DASCH FITS Glass-Plate Cutout Gallery
// =========================================================================
do {
    let W = 1920, H = 1170
    let ctx = makeCtx(W, H)
    drawText(ctx, "Figure 1. Real Harvard DASCH DR7 Glass-Plate FITS Scan Verification (1936–1952)",
             x: 56, y: 56, size: 28, bold: true, color: "#0f172a")
    drawText(ctx, "Inverted astronomical grayscale (asinh stretch, North up, East left, 1.44\"/px; ~2.5' × 2.5' crops). Open reticles mark catalog source coordinates.",
             x: 56, y: 88, size: 16, bold: false, color: "#475569")

    let crops = root["crops"] as! [[String: Any]]
    let pw: CGFloat = 432, ph: CGFloat = 468, gapX: CGFloat = 26, gapY: CGFloat = 28
    for (idx, c) in crops.enumerated() {
        let col = CGFloat(idx % 4)
        let row = CGFloat(idx / 4)
        let x0: CGFloat = 56 + col * (pw + gapX)
        let y0: CGFloat = 116 + row * (ph + gapY)
        drawRoundRect(ctx, CGRect(x: x0, y: y0, width: pw, height: ph), r: 10, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.4)

        let imgSz: CGFloat = 340
        let ix = x0 + (pw - imgSz) / 2.0
        let iy = y0 + 16
        let cgImg = loadPNG(c["png_path"] as! String)
        ctx.saveGState()
        ctx.interpolationQuality = .none
        // Unflip locally when drawing CGImage so North stays UP
        ctx.translateBy(x: ix, y: iy + imgSz)
        ctx.scaleBy(x: 1, y: -1)
        ctx.draw(cgImg, in: CGRect(x: 0, y: 0, width: imgSz, height: imgSz))
        ctx.restoreGState()

        ctx.setStrokeColor(hexColor("#64748b"))
        ctx.setLineWidth(1.2)
        ctx.stroke(CGRect(x: ix, y: iy, width: imgSz, height: imgSz))

        let accent = c["accent"] as! String
        if (c["reticle"] as! Bool) {
            let rcx = ix + imgSz / 2.0
            let rcy = iy + imgSz / 2.0
            ctx.setStrokeColor(hexColor(accent, alpha: 0.92))
            ctx.setLineWidth(2.4)
            ctx.move(to: CGPoint(x: rcx - 24, y: rcy)); ctx.addLine(to: CGPoint(x: rcx - 10, y: rcy))
            ctx.move(to: CGPoint(x: rcx + 10, y: rcy)); ctx.addLine(to: CGPoint(x: rcx + 24, y: rcy))
            ctx.move(to: CGPoint(x: rcx, y: rcy - 24)); ctx.addLine(to: CGPoint(x: rcx, y: rcy - 10))
            ctx.move(to: CGPoint(x: rcx, y: rcy + 10)); ctx.addLine(to: CGPoint(x: rcx, y: rcy + 24))
            ctx.strokePath()
        } else {
            // Double-exposure shift ellipse framing both doubled stellar images
            ctx.setStrokeColor(hexColor(accent))
            ctx.setLineWidth(2.6)
            ctx.strokeEllipse(in: CGRect(x: ix + imgSz/2 - 44, y: iy + imgSz/2 - 30, width: 88, height: 60))
        }

        // 30" scale bar
        let wFits = CGFloat(c["w"] as! Int)
        let sbPx = (30.0 / 1.44) * (imgSz / wFits)
        drawRoundRect(ctx, CGRect(x: ix + 10, y: iy + imgSz - 36, width: sbPx + 20, height: 28), r: 4, fill: "#ffffff", stroke: nil)
        ctx.setStrokeColor(hexColor("#0f172a"))
        ctx.setLineWidth(3.0)
        ctx.move(to: CGPoint(x: ix + 20, y: iy + imgSz - 15))
        ctx.addLine(to: CGPoint(x: ix + 20 + sbPx, y: iy + imgSz - 15))
        ctx.strokePath()
        drawText(ctx, "30\"", x: ix + 20 + sbPx/2.0, y: iy + imgSz - 21, size: 12, bold: true, color: "#0f172a", align: "center")

        // Labels
        drawText(ctx, c["title"] as! String, x: x0 + 18, y: iy + imgSz + 28, size: 17, bold: true, color: accent)
        drawText(ctx, c["sub1"] as! String, x: x0 + 18, y: iy + imgSz + 52, size: 14, bold: false, color: "#334155")
        drawText(ctx, c["sub2"] as! String, x: x0 + 18, y: iy + imgSz + 74, size: 13.5, bold: false, color: "#64748b")
    }
    drawText(ctx, "Top row: Three recovered pre-Sputnik main-belt asteroids proving WCS/epoch accuracy (a–c) and a clean in-shadow Tier 2 detection (d).",
             x: 56, y: 1114, size: 14, bold: false, color: "#475569")
    drawText(ctx, "Bottom row: Bright shadow detection (e), coarse sunlit smudge on 3-inch patrol plate rb11796 (f), unlogged double-exposure mf22035 rejected by vector-shift QC (g), and 1945 emulsion-batch speck mf33844 (h).",
             x: 56, y: 1138, size: 14, bold: false, color: "#475569")
    savePNG(ctx, figDir + "/fig1_fits_cutouts.png")
}

// =========================================================================
// FIGURE 2: Publication Forest Plot (All Hardened Arms)
// =========================================================================
do {
    let W = 1920, H = 1040
    let ctx = makeCtx(W, H)
    drawText(ctx, "Figure 2. Pre-Sputnik Shadow & Nuclear-Window Replication on Harvard DASCH DR7",
             x: 56, y: 54, size: 28, bold: true, color: "#0f172a")
    drawText(ctx, "Paired Rate Ratios (RR = Condition A / Control B) with 95% paired bootstrap confidence intervals across 54 Ecliptic patches (858 unique exposures, 108.7 deg²·hr).",
             x: 56, y: 84, size: 15.5, bold: false, color: "#475569")

    // Plot box x-axis (log scale from 0.16 to 6.0)
    let plotL: CGFloat = 710, plotR: CGFloat = 1420
    let logMin = log10(0.16), logMax = log10(6.0)
    func xOf(_ v: Double) -> CGFloat {
        let clamped = max(0.16, min(6.0, v))
        let frac = (log10(clamped) - logMin) / (logMax - logMin)
        return plotL + CGFloat(frac) * (plotR - plotL)
    }

    let rows = root["forest_rows"] as! [[String: Any]]
    let yTop: CGFloat = 142
    let yBot: CGFloat = 878

    // Shaded benchmark bands: POSS-I Shadow Deficit (0.27-0.58) & Nuclear Excess (3.53-3.98)
    ctx.setFillColor(hexColor("#fee2e2", alpha: 0.65))
    ctx.fill(CGRect(x: xOf(0.27), y: yTop, width: xOf(0.58) - xOf(0.27), height: yBot - yTop))
    ctx.setFillColor(hexColor("#fef3c7", alpha: 0.75))
    ctx.fill(CGRect(x: xOf(3.53), y: yTop, width: xOf(3.98) - xOf(3.53), height: yBot - yTop))

    // Band labels at top
    drawText(ctx, "POSS-I Claimed", x: (xOf(0.27)+xOf(0.58))/2, y: yTop - 22, size: 12.5, bold: true, color: "#b91c1c", align: "center")
    drawText(ctx, "Shadow Deficit", x: (xOf(0.27)+xOf(0.58))/2, y: yTop - 7, size: 12, bold: false, color: "#b91c1c", align: "center")
    drawText(ctx, "POSS-I Claimed", x: (xOf(3.53)+xOf(3.98))/2, y: yTop - 22, size: 12.5, bold: true, color: "#b45309", align: "center")
    drawText(ctx, "Nuclear IRR", x: (xOf(3.53)+xOf(3.98))/2, y: yTop - 7, size: 12, bold: false, color: "#b45309", align: "center")

    // Vertical gridlines
    let ticks: [Double] = [0.2, 0.35, 0.5, 1.0, 2.0, 4.0]
    for t in ticks {
        let tx = xOf(t)
        ctx.saveGState()
        if t == 1.0 {
            ctx.setStrokeColor(hexColor("#0f172a"))
            ctx.setLineWidth(2.0)
            ctx.setLineDash(phase: 0, lengths: [6, 4])
        } else {
            ctx.setStrokeColor(hexColor("#e2e8f0"))
            ctx.setLineWidth(1.0)
        }
        ctx.move(to: CGPoint(x: tx, y: yTop))
        ctx.addLine(to: CGPoint(x: tx, y: yBot))
        ctx.strokePath()
        ctx.restoreGState()
        let lbl = (t == 1.0) ? "1.0 (Null)" : String(format: "%g", t)
        drawText(ctx, lbl, x: tx, y: yBot + 24, size: 14, bold: t == 1.0, color: t == 1.0 ? "#0f172a" : "#64748b", align: "center")
    }
    // Axis line
    ctx.setStrokeColor(hexColor("#94a3b8"))
    ctx.setLineWidth(1.2)
    ctx.move(to: CGPoint(x: plotL, y: yBot)); ctx.addLine(to: CGPoint(x: plotR, y: yBot)); ctx.strokePath()
    drawText(ctx, "Paired Rate Ratio (RR, log scale)  ← Deficit in Shadow/Window  |  Excess in Shadow/Window →",
             x: (plotL + plotR)/2, y: yBot + 50, size: 14, bold: true, color: "#334155", align: "center")

    // Column headers
    drawText(ctx, "Metric / Replication Arm", x: 56, y: yTop - 10, size: 14, bold: true, color: "#334155")
    drawText(ctx, "Counts (A / B)", x: 690, y: yTop - 10, size: 14, bold: true, color: "#334155", align: "right")
    drawText(ctx, "RR [95% Bootstrap CI]", x: 1455, y: yTop - 10, size: 14, bold: true, color: "#334155")
    drawText(ctx, "Perm. p", x: 1860, y: yTop - 10, size: 14, bold: true, color: "#334155", align: "right")

    var y: CGFloat = yTop + 18
    for r in rows {
        let kind = r["kind"] as! String
        if kind == "header" {
            y += 10
            ctx.setFillColor(hexColor("#f1f5f9"))
            ctx.fill(CGRect(x: 48, y: y - 16, width: 1824, height: 28))
            drawText(ctx, r["label"] as! String, x: 56, y: y + 3, size: 13.5, bold: true, color: "#1e293b")
            y += 32
            continue
        }
        let bold = r["bold"] as! Bool
        if bold {
            ctx.setFillColor(hexColor("#eff6ff", alpha: 0.75))
            ctx.fill(CGRect(x: 48, y: y - 17, width: 1824, height: 34))
        }
        let color = r["color"] as! String
        let rr = r["rr"] as! Double
        let lo = r["lo"] as! Double
        let hi = r["hi"] as! Double
        let hiTrue = (r["hi_true"] as? Double) ?? hi
        let loClip = (r["lo_clip"] as? Bool) ?? false
        let hiClip = (r["hi_clip"] as? Bool) ?? false

        drawText(ctx, r["label"] as! String, x: 64, y: y + 5, size: 15, bold: bold, color: bold ? "#0f172a" : "#1e293b")
        drawText(ctx, r["n"] as! String, x: 690, y: y + 5, size: 14.5, bold: bold, color: "#334155", align: "right")

        // CI whisker
        let xLo = xOf(lo), xHi = xOf(hi), xRR = xOf(rr)
        ctx.setStrokeColor(hexColor(color))
        ctx.setLineWidth(bold ? 3.2 : 2.2)
        ctx.move(to: CGPoint(x: xLo, y: y)); ctx.addLine(to: CGPoint(x: xHi, y: y)); ctx.strokePath()
        // End caps or arrows
        if !loClip {
            ctx.move(to: CGPoint(x: xLo, y: y - 6)); ctx.addLine(to: CGPoint(x: xLo, y: y + 6)); ctx.strokePath()
        } else {
            drawText(ctx, "◄", x: xLo - 4, y: y + 5, size: 13, bold: true, color: color, align: "center")
        }
        if !hiClip {
            ctx.move(to: CGPoint(x: xHi, y: y - 6)); ctx.addLine(to: CGPoint(x: xHi, y: y + 6)); ctx.strokePath()
        } else {
            drawText(ctx, "►", x: xHi + 4, y: y + 5, size: 13, bold: true, color: color, align: "center")
        }
        // Point marker
        let rad: CGFloat = bold ? 7.5 : 5.5
        ctx.setFillColor(hexColor(color))
        ctx.fillEllipse(in: CGRect(x: xRR - rad, y: y - rad, width: rad*2, height: rad*2))
        if bold {
            ctx.setStrokeColor(hexColor("#ffffff"))
            ctx.setLineWidth(1.8)
            ctx.strokeEllipse(in: CGRect(x: xRR - rad, y: y - rad, width: rad*2, height: rad*2))
        }

        let loStr = loClip ? "0.00" : String(format: "%.2f", lo)
        let rrTxt = String(format: "%.3f  [%@, %.2f]", rr, loStr, hiTrue)
        drawText(ctx, rrTxt, x: 1455, y: y + 5, size: 14.5, bold: bold, color: bold ? "#0f172a" : "#334155")
        drawText(ctx, r["p"] as! String, x: 1860, y: y + 5, size: 14.5, bold: bold, color: "#475569", align: "right")
        y += 40
    }

    // Bottom summary box (2 clean lines, zero clipping)
    drawRoundRect(ctx, CGRect(x: 48, y: 944, width: 1824, height: 70), r: 8, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.2)
    drawText(ctx, "Key Quantitative Bound (95% CL): Pre-Sputnik sunlit transient excess at m ≤ 16.5 is ≤ 1.22 glints deg⁻² hr⁻¹ (max shadow deficit ≤ 36.4%, ruling out a 65% POSS-I deficit at m ~ 15–17).",
             x: 68, y: 972, size: 14.5, bold: true, color: "#0f172a")
    drawText(ctx, "Arm 2 post-1965 Damon patrol control (N = 148 pairs, shallow lim ~ 14.5): 13 vs 3 detections (RR = 4.33, p_def = 0.973; sparse single-plate counts on dsb00264).",
             x: 68, y: 998, size: 14, bold: false, color: "#475569")
    savePNG(ctx, figDir + "/fig2_forest_plot.png")
}

// =========================================================================
// FIGURE 3: Emulsion-Batch False-Positive Trap (2-Panel Forensic Breakdown)
// =========================================================================
do {
    let W = 1920, H = 990
    let ctx = makeCtx(W, H)
    drawText(ctx, "Figure 3. Anatomy of a False Positive: How Plate-Clustered Emulsion Defects Mimic an Earth's-Shadow Deficit",
             x: 56, y: 54, size: 26, bold: true, color: "#0f172a")
    drawText(ctx, "Forensic analysis of faint near-limit SUSPECTED_DEFECT (bit 25) sharp-round specks across pilot and hardened Harvard DASCH samples.",
             x: 56, y: 84, size: 15.5, bold: false, color: "#475569")

    // --- LEFT PANEL: Escalating Controls Collapse the Mirage ---
    let lx0: CGFloat = 56, ly0: CGFloat = 122, lw: CGFloat = 880, lh: CGFloat = 760
    drawRoundRect(ctx, CGRect(x: lx0, y: ly0, width: lw, height: lh), r: 10, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.4)
    drawText(ctx, "A. Mirage Collapse Under Unique-Night & Epoch Controls", x: lx0 + 24, y: ly0 + 38, size: 19, bold: true, color: "#0f172a")
    drawText(ctx, "Shadow / Sunlit Rate Ratio (RR) with 95% CI on faint bit-25 specks", x: lx0 + 24, y: ly0 + 62, size: 14, bold: false, color: "#64748b")

    let pL = lx0 + 48, pR = lx0 + lw - 48, pTop = ly0 + 105, pBot = ly0 + lh - 90
    let minRR = 0.25, maxRR = 1.50
    func xRR(_ v: Double) -> CGFloat {
        return pL + CGFloat((v - minRR) / (maxRR - minRR)) * (pR - pL)
    }

    // Null line at 1.0
    ctx.saveGState()
    ctx.setStrokeColor(hexColor("#0f172a")); ctx.setLineWidth(2.0); ctx.setLineDash(phase: 0, lengths: [6, 4])
    ctx.move(to: CGPoint(x: xRR(1.0), y: pTop)); ctx.addLine(to: CGPoint(x: xRR(1.0), y: pBot)); ctx.strokePath()
    ctx.restoreGState()

    for t in [0.4, 0.6, 0.8, 1.0, 1.2, 1.4] {
        let tx = xRR(t)
        if t != 1.0 {
            ctx.setStrokeColor(hexColor("#e2e8f0")); ctx.setLineWidth(1.0)
            ctx.move(to: CGPoint(x: tx, y: pTop)); ctx.addLine(to: CGPoint(x: tx, y: pBot)); ctx.strokePath()
        }
        drawText(ctx, t == 1.0 ? "1.0 (Null)" : String(format: "%.1f", t), x: tx, y: pBot + 24, size: 13.5, bold: t == 1.0, color: t == 1.0 ? "#0f172a" : "#64748b", align: "center")
    }
    ctx.setStrokeColor(hexColor("#94a3b8")); ctx.setLineWidth(1.2)
    ctx.move(to: CGPoint(x: pL, y: pBot)); ctx.addLine(to: CGPoint(x: pR, y: pBot)); ctx.strokePath()
    drawText(ctx, "Shadow / Sunlit Rate Ratio (RR)", x: (pL + pR)/2, y: pBot + 54, size: 14, bold: true, color: "#334155", align: "center")

    let steps = root["trap_steps"] as! [[String: Any]]
    for (i, st) in steps.enumerated() {
        let cy = pTop + 65 + CGFloat(i) * 136
        let col = st["color"] as! String
        let rr = st["rr"] as! Double
        let lo = st["lo"] as! Double
        let hi = st["hi"] as! Double

        // Highlight box for row 0 (false positive)
        if i == 0 {
            drawRoundRect(ctx, CGRect(x: lx0 + 22, y: cy - 46, width: lw - 44, height: 112), r: 8, fill: "#fef2f2", stroke: "#fecaca", lw: 1.4)
        }
        drawText(ctx, st["title"] as! String, x: lx0 + 36, y: cy - 22, size: 16.5, bold: true, color: col)
        drawText(ctx, st["sub"] as! String, x: lx0 + 36, y: cy - 2, size: 13.5, bold: false, color: "#475569")

        // Draw CI bar at cy + 28
        let by = cy + 28
        ctx.setStrokeColor(hexColor(col)); ctx.setLineWidth(3.5)
        ctx.move(to: CGPoint(x: xRR(lo), y: by)); ctx.addLine(to: CGPoint(x: xRR(hi), y: by)); ctx.strokePath()
        ctx.move(to: CGPoint(x: xRR(lo), y: by - 8)); ctx.addLine(to: CGPoint(x: xRR(lo), y: by + 8)); ctx.strokePath()
        ctx.move(to: CGPoint(x: xRR(hi), y: by - 8)); ctx.addLine(to: CGPoint(x: xRR(hi), y: by + 8)); ctx.strokePath()
        ctx.setFillColor(hexColor(col))
        ctx.fillEllipse(in: CGRect(x: xRR(rr) - 8, y: by - 8, width: 16, height: 16))

        let txt = String(format: "RR = %.3f  (%@)  ·  %@", rr, st["counts"] as! String, st["stat"] as! String)
        drawText(ctx, txt, x: lx0 + 36, y: by + 26, size: 13.5, bold: i == 0 || i == 3, color: "#1e293b")
    }

    // --- RIGHT PANEL: Ranked Pair-Difference Waterfall (lim >= 16.0, N = 86 pairs) ---
    let rx0: CGFloat = 968, ry0: CGFloat = 122, rw: CGFloat = 896, rh: CGFloat = 760
    drawRoundRect(ctx, CGRect(x: rx0, y: ry0, width: rw, height: rh), r: 10, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.4)
    drawText(ctx, "B. Plate-Clustered Overdispersion in Deep Pairs (lim ≥ 16.0, N = 86)", x: rx0 + 24, y: ry0 + 38, size: 19, bold: true, color: "#0f172a")
    drawText(ctx, "Ranked (Sunlit − Shadow) faint bit-25 speck difference per pair. 4 outlier plates create 78% of the count sum!", x: rx0 + 24, y: ry0 + 62, size: 14, bold: false, color: "#64748b")

    let diffs = root["diffs_160"] as! [[String: Any]]
    let bL = rx0 + 72, bR = rx0 + rw - 36, bTop = ry0 + 112, bBot = ry0 + rh - 96
    let maxVal: Double = 26.0, minVal: Double = -12.0
    func yVal(_ v: Double) -> CGFloat {
        return bBot - CGFloat((v - minVal) / (maxVal - minVal)) * (bBot - bTop)
    }

    // Horizontal gridlines
    for gv in [-10.0, -5.0, 0.0, 5.0, 10.0, 15.0, 20.0, 25.0] {
        let gy = yVal(gv)
        ctx.setStrokeColor(hexColor(gv == 0.0 ? "#0f172a" : "#e2e8f0"))
        ctx.setLineWidth(gv == 0.0 ? 1.8 : 1.0)
        ctx.move(to: CGPoint(x: bL, y: gy)); ctx.addLine(to: CGPoint(x: bR, y: gy)); ctx.strokePath()
        drawText(ctx, String(format: "%+.0f", gv), x: bL - 10, y: gy + 5, size: 13, bold: gv == 0.0, color: "#475569", align: "right")
    }
    drawText(ctx, "Sunlit − Shadow (specks)", x: rx0 + 22, y: bTop - 16, size: 13, bold: true, color: "#334155")

    let nBars = CGFloat(diffs.count)
    let stepW = (bR - bL) / nBars
    let barW = max(4.0, stepW - 2.2)
    let y0Bar = yVal(0.0)

    for (i, d) in diffs.enumerated() {
        let v = Double(d["diff"] as! Int)
        let bx = bL + CGFloat(i) * stepW + 1.0
        let by = yVal(v)
        let isOutlier = i < 4
        let col = isOutlier ? "#dc2626" : (v > 0 ? "#f59e0b" : "#2563eb")
        ctx.setFillColor(hexColor(col))
        if v >= 0 {
            ctx.fill(CGRect(x: bx, y: by, width: barW, height: y0Bar - by))
        } else {
            ctx.fill(CGRect(x: bx, y: y0Bar, width: barW, height: by - y0Bar))
        }
    }

    // Callout annotations for the 4 emulsion-batch outlier plates
    drawRoundRect(ctx, CGRect(x: bL + 110, y: bTop + 14, width: 470, height: 144), r: 8, fill: "#fef2f2", stroke: "#fca5a5", lw: 1.4)
    drawText(ctx, "4 Outlier Emulsion-Batch Plates = +53 of +68 (+78%):", x: bL + 126, y: bTop + 40, size: 14.5, bold: true, color: "#b91c1c")
    drawText(ctx, "• mf23075 (Apr 1937, +18): local depth +1.07 mag deeper", x: bL + 126, y: bTop + 66, size: 13.5, bold: false, color: "#334155")
    drawText(ctx, "• mf23273 (Jun 1937, +15): 16 bit-25 specks on 1 plate", x: bL + 126, y: bTop + 88, size: 13.5, bold: false, color: "#334155")
    drawText(ctx, "• ir07535 (Dec 1944, +10): 12 bit-25 specks on 1 plate", x: bL + 126, y: bTop + 110, size: 13.5, bold: false, color: "#334155")
    drawText(ctx, "• mf33844 (Apr 1945, +10): 1945 batch (see Fig. 1h)", x: bL + 126, y: bTop + 132, size: 13.5, bold: false, color: "#334155")

    // Arrow from box to first 4 red bars
    ctx.setStrokeColor(hexColor("#dc2626")); ctx.setLineWidth(2.0)
    ctx.move(to: CGPoint(x: bL + 110, y: bTop + 70)); ctx.addLine(to: CGPoint(x: bL + 24, y: yVal(18.0) + 12)); ctx.strokePath()

    // Balanced median/sign box placed cleanly in open lower-left interior space (zero overlap with bars or x-axis)
    drawRoundRect(ctx, CGRect(x: bL + 36, y: yVal(-2.2), width: 510, height: 70), r: 8, fill: "#eff6ff", stroke: "#93c5fd", lw: 1.4)
    drawText(ctx, "Pair-Level Sign & Binary Presence Are Dead Null:", x: bL + 52, y: yVal(-2.2) + 27, size: 14.5, bold: true, color: "#1d4ed8")
    drawText(ctx, "Sunlit > Shadow: 30 pairs  |  Shadow > Sunlit: 28 pairs  |  Binary: 49 vs 46", x: bL + 52, y: yVal(-2.2) + 52, size: 13.5, bold: false, color: "#1e293b")

    drawText(ctx, "86 Unique-Night Matched Pairs (ranked from most Sunlit-heavy to most Shadow-heavy)",
             x: (bL + bR)/2, y: bBot + 38, size: 14, bold: true, color: "#334155", align: "center")

    drawText(ctx, "Takeaway: On historical glass plates, emulsion-batch defects cluster heavily within specific months and plates. Naive count sums without unique-night deduplication,",
             x: 56, y: 924, size: 14, bold: false, color: "#475569")
    drawText(ctx, "tight epoch matching, and binary plate-level tests can generate convincing 3σ shadow deficits from pure photographic chemistry.",
             x: 56, y: 948, size: 14, bold: false, color: "#475569")

    savePNG(ctx, figDir + "/fig3_emulsion_trap.png")
}

// =========================================================================
// FIGURE 4: Heidelberg Simultaneous Twin-Tube Proof & 8x Tighter Bound
// =========================================================================
if let hdapPanels = root["hdap_panels"] as? [[String: Any]], !hdapPanels.isEmpty {
    let W = 1920, H = 1060
    let ctx = makeCtx(W, H)
    drawText(ctx, "Figure 4. Heidelberg Twin-Tube Glass Plates (1920–1957): Hardware Immunity to Film Flaws",
             x: 56, y: 52, size: 27, bold: true, color: "#0f172a")
    drawText(ctx, "16-inch Bruce Double Astrograph exposed two glass plates of the exact same sky simultaneously (50 Shadow/Sunlit + 7 Nuclear matched pairs = 228 clean plates, 42.8 deg²·hr).",
             x: 56, y: 82, size: 15, bold: false, color: "#475569")

    // --- LEFT PANEL: 4 Real Side-by-Side Plate A vs Plate B Twin Pairs ---
    let lx0: CGFloat = 56, ly0: CGFloat = 112, lw: CGFloat = 920, lh: CGFloat = 864
    drawRoundRect(ctx, CGRect(x: lx0, y: ly0, width: lw, height: lh), r: 10, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.4)
    drawText(ctx, "A. Simultaneous Plate A vs. Plate B Real FITS Scans", x: lx0 + 24, y: ly0 + 36, size: 19, bold: true, color: "#0f172a")
    drawText(ctx, "Plate A (Tube 1)", x: lx0 + 108, y: ly0 + 62, size: 13.5, bold: true, color: "#475569", align: "center")
    drawText(ctx, "Plate B (Tube 2)", x: lx0 + 294, y: ly0 + 62, size: 13.5, bold: true, color: "#475569", align: "center")
    drawText(ctx, "Empirical Classification", x: lx0 + 402, y: ly0 + 62, size: 13.5, bold: true, color: "#475569")

    for (i, p) in hdapPanels.enumerated() {
        let ry = ly0 + 78 + CGFloat(i) * 194
        let sz: CGFloat = 172
        let accent = p["accent"] as! String
        drawRoundRect(ctx, CGRect(x: lx0 + 16, y: ry - 4, width: lw - 32, height: 184), r: 8, fill: "#ffffff", stroke: "#e2e8f0", lw: 1.1)

        for (j, kpath) in ["png_a", "png_b"].enumerated() {
            let ix = lx0 + 24 + CGFloat(j) * 186
            let iy = ry + 2
            let cgImg = loadPNG(p[kpath] as! String)
            ctx.saveGState()
            ctx.interpolationQuality = .none
            ctx.translateBy(x: ix, y: iy + sz)
            ctx.scaleBy(x: 1, y: -1)
            ctx.draw(cgImg, in: CGRect(x: 0, y: 0, width: sz, height: sz))
            ctx.restoreGState()
            ctx.setStrokeColor(hexColor("#64748b")); ctx.setLineWidth(1.1)
            ctx.stroke(CGRect(x: ix, y: iy, width: sz, height: sz))
            if (p["reticle"] as! Bool) {
                let rcx = ix + sz / 2.0, rcy = iy + sz / 2.0
                ctx.setStrokeColor(hexColor(accent, alpha: 0.92)); ctx.setLineWidth(2.0)
                ctx.move(to: CGPoint(x: rcx - 18, y: rcy)); ctx.addLine(to: CGPoint(x: rcx - 7, y: rcy))
                ctx.move(to: CGPoint(x: rcx + 7, y: rcy)); ctx.addLine(to: CGPoint(x: rcx + 18, y: rcy))
                ctx.move(to: CGPoint(x: rcx, y: rcy - 18)); ctx.addLine(to: CGPoint(x: rcx, y: rcy - 7))
                ctx.move(to: CGPoint(x: rcx, y: rcy + 7)); ctx.addLine(to: CGPoint(x: rcx, y: rcy + 18))
                ctx.strokePath()
            }
        }
        let tx = lx0 + 402
        drawText(ctx, p["title"] as! String, x: tx, y: ry + 48, size: 17.5, bold: true, color: accent)
        drawText(ctx, p["sub1"] as! String, x: tx, y: ry + 78, size: 14.5, bold: false, color: "#334155")
        drawText(ctx, p["sub2"] as! String, x: tx, y: ry + 106, size: 14, bold: false, color: "#475569")
        if i == 2 {
            drawText(ctx, "Note: central faint spiral galaxy matches on both A & B.", x: tx, y: ry + 134, size: 13, bold: false, color: "#64748b")
        }
    }

    // --- RIGHT PANEL: Top Funnel (13,132 -> 0) + Bottom 8x Upper Bound Comparison ---
    let rx0: CGFloat = 1002, ry0: CGFloat = 112, rw: CGFloat = 862, rh: CGFloat = 864
    drawRoundRect(ctx, CGRect(x: rx0, y: ry0, width: rw, height: rh), r: 10, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.4)

    // Top half: Rejection Funnel
    drawText(ctx, "B. From 13,132 Film Flaws to Zero Unexplained Flashes", x: rx0 + 24, y: ry0 + 36, size: 19, bold: true, color: "#0f172a")
    drawText(ctx, "Exact counts across all 228 clean Heidelberg twin plates (50 Shadow + 7 Nuclear pairs)", x: rx0 + 24, y: ry0 + 60, size: 13.5, bold: false, color: "#64748b")

    let funnel: [(String, String, String, Double, String)] = [
        ("1. Single-Plate Non-Gaia Dots", "5,691 Shadow · 6,226 Sunlit · 1,215 Nuclear", "13,132", 1.00, "#94a3b8"),
        ("2. Simultaneous Twin Matches (A + B)", "99.7% killed by twin hardware! (12 Sh · 15 Su · 8 Nk; bg = 22.2)", "35", 0.36, "#f59e0b"),
        ("3. Verified Permanent Stars / Galaxies", "Confirmed in Pan-STARRS DR2 / SIMBAD (locked to 0.3\"–1.4\")", "22", 0.28, "#2563eb"),
        ("4. Genuine PSF-Matched Unexplained Flashes", "Shadow: 0   |   Sunlit: 0   |   Nuclear Windows: 0", "0", 0.00, "#0b6e4f"),
    ]
    let barMaxW: CGFloat = 780
    for (i, item) in funnel.enumerated() {
        let fy = ry0 + 96 + CGFloat(i) * 102
        drawText(ctx, item.0, x: rx0 + 28, y: fy + 16, size: 15.5, bold: true, color: "#0f172a")
        drawText(ctx, item.2, x: rx0 + rw - 28, y: fy + 16, size: 19, bold: true, color: item.4, align: "right")
        // Track + fill bar
        drawRoundRect(ctx, CGRect(x: rx0 + 28, y: fy + 26, width: barMaxW, height: 26), r: 6, fill: "#e2e8f0", stroke: nil)
        let bw = item.3 <= 0.0 ? 5.0 : max(14.0, barMaxW * CGFloat(item.3))
        drawRoundRect(ctx, CGRect(x: rx0 + 28, y: fy + 26, width: bw, height: 26), r: 6, fill: item.4, stroke: nil)
        drawText(ctx, item.1, x: rx0 + 28, y: fy + 70, size: 13.5, bold: i == 3, color: i == 3 ? "#0b6e4f" : "#475569")
    }

    // Divider
    ctx.setStrokeColor(hexColor("#cbd5e1")); ctx.setLineWidth(1.2)
    ctx.move(to: CGPoint(x: rx0 + 24, y: ry0 + 516)); ctx.addLine(to: CGPoint(x: rx0 + rw - 24, y: ry0 + 516)); ctx.strokePath()

    // Bottom half: 95% Upper Bound Comparison (Harvard vs Heidelberg)
    drawText(ctx, "C. 95% Upper Bound on Pre-Sputnik Sunlit Glint Rate", x: rx0 + 24, y: ry0 + 552, size: 19, bold: true, color: "#0f172a")
    drawText(ctx, "Twin-tube zero-background hardware tightens the limit by >8× (flashes deg⁻² hr⁻¹)", x: rx0 + 24, y: ry0 + 576, size: 13.5, bold: false, color: "#64748b")

    let ubMax = 1.40
    let ubL = rx0 + 32, ubR = rx0 + rw - 40
    func xUB(_ v: Double) -> CGFloat { return ubL + CGFloat(v / ubMax) * (ubR - ubL) }

    // Harvard bar
    let yH = ry0 + 618
    drawText(ctx, "Harvard DASCH DR7 (Single-Plate, 482 plates, m ≤ 16.5)", x: ubL, y: yH, size: 15, bold: true, color: "#1e293b")
    drawRoundRect(ctx, CGRect(x: ubL, y: yH + 10, width: xUB(1.222) - ubL, height: 34), r: 6, fill: "#3b82f6", stroke: nil)
    drawText(ctx, "≤ 1.22 deg⁻² hr⁻¹", x: xUB(1.222) - 12, y: yH + 33, size: 15, bold: true, color: "#ffffff", align: "right")

    // Heidelberg bar
    let yG = ry0 + 706
    drawText(ctx, "Heidelberg HDAP Bruce (Twin-Tube, 200 plates, m ≤ 16.0)", x: ubL, y: yG, size: 15, bold: true, color: "#0b6e4f")
    drawRoundRect(ctx, CGRect(x: ubL, y: yG + 10, width: xUB(0.148) - ubL, height: 34), r: 6, fill: "#0b6e4f", stroke: nil)
    drawText(ctx, "≤ 0.15 deg⁻² hr⁻¹  (8.2× tighter!)", x: xUB(0.148) + 14, y: yG + 33, size: 15.5, bold: true, color: "#0b6e4f")

    // X-axis for Panel C
    let yAx = ry0 + 782
    ctx.setStrokeColor(hexColor("#94a3b8")); ctx.setLineWidth(1.2)
    ctx.move(to: CGPoint(x: ubL, y: yAx)); ctx.addLine(to: CGPoint(x: ubR, y: yAx)); ctx.strokePath()
    for t in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4] {
        let tx = xUB(t)
        ctx.move(to: CGPoint(x: tx, y: yAx)); ctx.addLine(to: CGPoint(x: tx, y: yAx + 6)); ctx.strokePath()
        drawText(ctx, String(format: "%.1f", t), x: tx, y: yAx + 24, size: 13, bold: false, color: "#475569", align: "center")
    }
    drawText(ctx, "95% CL Upper Limit on Sunlit Pre-Sputnik Glint Surface Rate (glints deg⁻² hr⁻¹)",
             x: (ubL + ubR)/2, y: yAx + 48, size: 13.5, bold: true, color: "#334155", align: "center")

    // Bottom footer
    drawText(ctx, "Combined Two-Archive Verdict (1,086 clean glass plates across Harvard + Heidelberg): Zero Earth's-shadow drop and zero nuclear-test spike in bright pre-Sputnik skies (m ≤ 16–17.7).",
             x: 56, y: 1012, size: 14, bold: true, color: "#0f172a")
    drawText(ctx, "Heidelberg's simultaneous twin-tube design proves that single-plate glass flaws dominate historical transient counts—and when stripped out by hardware, zero unexplained flashes survive.",
             x: 56, y: 1036, size: 14, bold: false, color: "#475569")

    savePNG(ctx, figDir + "/fig4_heidelberg_twins.png")
}

// =========================================================================
// FIGURE 5: Direct Audit of Palomar POSS-I (Set R & STScI Plate Schedule)
// =========================================================================
if let palPanels = root["pal_panels"] as? [[String: Any]], !palPanels.isEmpty {
    let W = 1920, H = 1040
    let ctx = makeCtx(W, H)
    drawText(ctx, "Figure 5. Direct Audit of Palomar POSS-I: Schedule Artifact & Shadow Reversal on Vetted Set R",
             x: 56, y: 52, size: 26, bold: true, color: "#0f172a")
    drawText(ctx, "Independent check of VASCO's cleanest vetted Palomar catalog (Set R, N = 5,399) against STScI's official POSSI-E plate log (643 northern plates across 312 observing nights, 1949–1957).",
             x: 56, y: 82, size: 15, bold: false, color: "#475569")

    // --- TOP-LEFT PANEL A: Nuclear-Test Schedule Artifact ---
    let lx0: CGFloat = 56, ay0: CGFloat = 112, lw: CGFloat = 920, ah: CGFloat = 430
    drawRoundRect(ctx, CGRect(x: lx0, y: ay0, width: lw, height: ah), r: 10, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.4)
    drawText(ctx, "A. The Palomar Nuclear-Test Correlation Is a Telescope-Schedule Artifact", x: lx0 + 24, y: ay0 + 36, size: 18.5, bold: true, color: "#0f172a")
    drawText(ctx, "Rate Ratio within ±1 day of atmospheric nuclear tests (1949-11-19 to 1957-04-28)", x: lx0 + 24, y: ay0 + 60, size: 13.5, bold: false, color: "#64748b")

    let bL = lx0 + 360, bR = lx0 + lw - 165
    let maxRR = 1.70
    func xN(_ v: Double) -> CGFloat { return bL + CGFloat(v / maxRR) * (bR - bL) }

    // Null vertical dashed line at 1.0
    ctx.saveGState()
    ctx.setStrokeColor(hexColor("#0f172a")); ctx.setLineWidth(1.8); ctx.setLineDash(phase: 0, lengths: [6, 4])
    ctx.move(to: CGPoint(x: xN(1.0), y: ay0 + 82)); ctx.addLine(to: CGPoint(x: xN(1.0), y: ay0 + ah - 56)); ctx.strokePath()
    ctx.restoreGState()
    drawText(ctx, "1.0 (Null)", x: xN(1.0), y: ay0 + ah - 34, size: 13, bold: true, color: "#0f172a", align: "center")

    let nBars: [(String, String, Double, String, String)] = [
        ("1. Naive 2,718-Day Calendar", "Reproduces Bruehl / Doherty (Set R)", 1.492, "1.49×  (p = 0.0066)", "#dc2626"),
        ("2. Pure Dome-Open Schedule",  "ZERO transients — obs nights only!", 1.400, "1.40×  (p = 0.0198)", "#d97706"),
        ("3. Observing Days Only",      "312 nights actually observed (binary)", 1.065, "1.07×  (p = 0.128 NS)", "#2563eb"),
        ("4. Actual Rate Per Plate",    "7.52 vs. 8.55 / plate (643 plates)", 0.880, "0.88×  (p = 0.824 NS)", "#0b6e4f"),
    ]
    for (i, item) in nBars.enumerated() {
        let by = ay0 + 96 + CGFloat(i) * 72
        drawText(ctx, item.0, x: lx0 + 24, y: by + 16, size: 15, bold: true, color: "#0f172a")
        drawText(ctx, item.1, x: lx0 + 24, y: by + 36, size: 13, bold: false, color: "#475569")
        drawRoundRect(ctx, CGRect(x: bL, y: by + 4, width: xN(item.2) - bL, height: 32), r: 6, fill: item.4, stroke: nil)
        let lblX = max(xN(item.2), xN(1.0)) + 12
        drawText(ctx, item.3, x: lblX, y: by + 25, size: 14, bold: true, color: item.4)
    }

    // --- BOTTOM-LEFT PANEL B: Shadow Reversal & Overdispersion on Set R ---
    let by0: CGFloat = 562, bh: CGFloat = 400
    drawRoundRect(ctx, CGRect(x: lx0, y: by0, width: lw, height: bh), r: 10, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.4)
    drawText(ctx, "B. On Vetted Set R, the Earth's-Shadow Deficit Reverses (+79% Excess)", x: lx0 + 24, y: by0 + 36, size: 18.5, bold: true, color: "#0f172a")
    drawText(ctx, "Only 10 of 645 northern POSS-I plates intersect Earth's 3D shadow (0.662% geometric sky area)", x: lx0 + 24, y: by0 + 60, size: 13.5, bold: false, color: "#64748b")

    // Two clean count bars: Expected Uniform (35.8) vs Observed in Shadow (64)
    let sbL = lx0 + 24, sbMaxW: CGFloat = 380
    let yE = by0 + 102
    drawText(ctx, "Expected in 3D Shadow (Uniform Sky)", x: sbL, y: yE, size: 14.5, bold: true, color: "#334155")
    drawRoundRect(ctx, CGRect(x: sbL, y: yE + 10, width: sbMaxW * CGFloat(35.8 / 70.0), height: 32), r: 6, fill: "#64748b", stroke: nil)
    drawText(ctx, "35.8 objects  (0.66%)", x: sbL + sbMaxW * CGFloat(35.8 / 70.0) + 12, y: yE + 31, size: 14.5, bold: true, color: "#334155")

    let yO = by0 + 180
    drawText(ctx, "Observed Set R in 3D Shadow", x: sbL, y: yO, size: 14.5, bold: true, color: "#1d4ed8")
    drawRoundRect(ctx, CGRect(x: sbL, y: yO + 10, width: sbMaxW * CGFloat(64.0 / 70.0), height: 32), r: 6, fill: "#1d4ed8", stroke: nil)
    drawText(ctx, "64 objects  (1.19% · RR = 1.79× · p_def = 0.93)", x: sbL + sbMaxW * CGFloat(64.0 / 70.0) + 12, y: yO + 31, size: 14.5, bold: true, color: "#1d4ed8")

    // Forensic diagnostics card
    drawRoundRect(ctx, CGRect(x: lx0 + 24, y: by0 + 244, width: lw - 48, height: 134), r: 8, fill: "#eff6ff", stroke: "#93c5fd", lw: 1.3)
    drawText(ctx, "Plate-Defect Signatures Directly Measured in Vetted Set R (N = 5,398):", x: lx0 + 42, y: by0 + 272, size: 15, bold: true, color: "#1e3a8a")
    drawText(ctx, "• Jan 9–10, 1953 Batch Burst: 100%-shadowed plate 08L9 (Jan 9) has 38 dots; next night 08BW (Jan 10) has 94 dots (#1 in survey).", x: lx0 + 42, y: by0 + 300, size: 13.5, bold: false, color: "#1e293b")
    drawText(ctx, "• Extreme Overdispersion: Plate-to-plate variance / mean = 12.5× Poisson (median 5, max 94; top 10 plates hold 10.4% of Set R).", x: lx0 + 42, y: by0 + 325, size: 13.5, bold: false, color: "#1e293b")
    drawText(ctx, "• Plate-Edge Density Spike: Outer plate regions (r > 2°) carry 1.43× higher density (140.3 vs. 98.3 /deg²) than plate centers.", x: lx0 + 42, y: by0 + 350, size: 13.5, bold: false, color: "#1e293b")

    // --- RIGHT PANEL C: Real Palomar POSS-I Red (E) vs Blue (O) Scans ---
    let rx0: CGFloat = 1002, ry0: CGFloat = 112, rw: CGFloat = 862, rh: CGFloat = 850
    drawRoundRect(ctx, CGRect(x: rx0, y: ry0, width: rw, height: rh), r: 10, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.4)
    drawText(ctx, "C. Real STScI DSS Scans: POSS-I Red (E) vs. Blue (O)", x: rx0 + 24, y: ry0 + 36, size: 18.5, bold: true, color: "#0f172a")
    drawText(ctx, "POSS-I Red (E)", x: rx0 + 108, y: ry0 + 62, size: 13.5, bold: true, color: "#b91c1c", align: "center")
    drawText(ctx, "POSS-I Blue (O)", x: rx0 + 294, y: ry0 + 62, size: 13.5, bold: true, color: "#1d4ed8", align: "center")
    drawText(ctx, "Shadow vs. Sunlit Morphology", x: rx0 + 402, y: ry0 + 62, size: 13.5, bold: true, color: "#475569")

    for (i, p) in palPanels.enumerated() {
        let ry = ry0 + 78 + CGFloat(i) * 190
        let sz: CGFloat = 168
        let accent = p["accent"] as! String
        drawRoundRect(ctx, CGRect(x: rx0 + 16, y: ry - 4, width: rw - 32, height: 180), r: 8, fill: "#ffffff", stroke: "#e2e8f0", lw: 1.1)
        for (j, kpath) in ["png_r", "png_b"].enumerated() {
            let ix = rx0 + 24 + CGFloat(j) * 186
            let iy = ry + 2
            let cgImg = loadPNG(p[kpath] as! String)
            ctx.saveGState()
            ctx.interpolationQuality = .none
            ctx.translateBy(x: ix, y: iy + sz)
            ctx.scaleBy(x: 1, y: -1)
            ctx.draw(cgImg, in: CGRect(x: 0, y: 0, width: sz, height: sz))
            ctx.restoreGState()
            ctx.setStrokeColor(hexColor("#64748b")); ctx.setLineWidth(1.1)
            ctx.stroke(CGRect(x: ix, y: iy, width: sz, height: sz))
            let rcx = ix + sz / 2.0, rcy = iy + sz / 2.0
            ctx.setStrokeColor(hexColor(accent, alpha: 0.90)); ctx.setLineWidth(2.0)
            ctx.move(to: CGPoint(x: rcx - 18, y: rcy)); ctx.addLine(to: CGPoint(x: rcx - 7, y: rcy))
            ctx.move(to: CGPoint(x: rcx + 7, y: rcy)); ctx.addLine(to: CGPoint(x: rcx + 18, y: rcy))
            ctx.move(to: CGPoint(x: rcx, y: rcy - 18)); ctx.addLine(to: CGPoint(x: rcx, y: rcy - 7))
            ctx.move(to: CGPoint(x: rcx, y: rcy + 7)); ctx.addLine(to: CGPoint(x: rcx, y: rcy + 18))
            ctx.strokePath()
        }
        let tx = rx0 + 402
        drawText(ctx, p["title"] as! String, x: tx, y: ry + 48, size: 17, bold: true, color: accent)
        drawText(ctx, p["sub1"] as! String, x: tx, y: ry + 78, size: 14, bold: false, color: "#334155")
        drawText(ctx, p["sub2"] as! String, x: tx, y: ry + 106, size: 14, bold: false, color: "#475569")
    }

    drawText(ctx, "Three-Archive Synthesis (Palomar + Harvard + Heidelberg): Palomar's nuclear correlation is driven by its dome-open schedule (per-plate IRR = 0.88), vetted Set R shows a +79% shadow excess, and 1,086 independent glass plates replicate neither claim.",
             x: 56, y: 1004, size: 13.8, bold: true, color: "#0f172a")
    savePNG(ctx, figDir + "/fig5_palomar_audit.png")
}
print("ALL_FIGURES_RENDERED_OK")
'''
    swift_path = os.path.join(tempfile.gettempdir(), "render_dasch_figs.swift")
    with open(swift_path, "w") as f:
        f.write(swift_code)

    env = dict(os.environ)
    env["CLANG_MODULE_CACHE_PATH"] = "/tmp/mc"
    cmd = ["swift", "-module-cache-path", "/tmp/mc", swift_path, payload_path, FIG_DIR]
    out = subprocess.check_output(cmd, env=env, text=True)
    print(out.strip())


def main():
    fdata = build_figure_data()
    write_svgs(fdata)
    render_pngs_with_swift(fdata)
    for fn in sorted(os.listdir(FIG_DIR)):
        p = os.path.join(FIG_DIR, fn)
        print(f"  Generated {fn} ({os.path.getsize(p)//1024} KB)")


if __name__ == "__main__":
    main()
