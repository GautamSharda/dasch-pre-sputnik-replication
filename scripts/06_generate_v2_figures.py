#!/usr/bin/env python3
"""
06_generate_v2_figures.py
Generates all 4 updated v2 publication-grade 1920px PNG figures directly from the
archived v2 CSV/JSON outputs and real FITS/DSS/HDAP scans (zero third-party Python
packages; uses macOS Swift CoreGraphics/CoreText):
  1. figures/fig2_harvard_v2.png          - Harvard DASCH DR7 log-scale forest plot (as-run, J2000, sensitivities, live >10 d nuclear rematch)
  2. figures/fig4_heidelberg_v2.png       - Heidelberg simultaneous twin-tube stamps (incl. resolved B5984a/b halo shoulder + Legacy DR10),
                                            rejection/persistent-completeness funnel, & 2,400-source real FITS flash injection/recovery curves
  3. figures/fig5_palomar_v2_ratios.png   - Palomar POSS-I v2 full-catalog (107,875) nuclear & shadow log-scale forest plot + placebo CV band
  4. figures/fig6_palomar_red_cutouts_v2.png - Header-verified DSS POSS-I Red vs Blue cutouts (correcting v1 mislabeling of 08RS/XE472)
"""

import csv
import json
import math
import os
import struct
import subprocess
import tempfile
import zlib

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(REPO_DIR, "data")
FIG_DIR = os.path.join(REPO_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def write_png_gray(path, width, height, pixels_u8):
    def chunk(tag, data):
        crc = zlib.crc32(tag + data) & 0xFFFFFFFF
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", crc)
    raw = bytearray()
    for y in range(height):
        raw.append(0)
        raw.extend(pixels_u8[y * width:(y + 1) * width])
    ihdr = struct.pack(">IIBBBBB", width, height, 8, 0, 0, 0, 0)
    png = b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", ihdr) + chunk(b"IDAT", zlib.compress(bytes(raw), 6)) + chunk(b"IEND", b"")
    with open(path, "wb") as f:
        f.write(png)


def stamp_grid_to_png(grid, path, asinh_k=3.5):
    h, w = len(grid), len(grid[0])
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


def fits_crop_to_png(fits_path, out_png, half=30):
    raw = open(fits_path, "rb").read()
    hdr = {}
    pos = 0
    while pos < len(raw):
        blk = raw[pos:pos + 2880].decode("ascii", errors="ignore")
        pos += 2880
        done = False
        for i in range(0, len(blk), 80):
            c = blk[i:i + 80]
            if c.startswith("END "):
                done = True
                break
            if "=" in c[:10]:
                hdr[c[:8].strip()] = c[10:].split("/")[0].strip().strip("'").strip()
        if done:
            break
    nx, ny = int(hdr["NAXIS1"]), int(hdr["NAXIS2"])
    data = struct.unpack(f">{nx * ny}h", raw[pos:pos + nx * ny * 2])
    cx, cy = nx // 2, ny // 2
    half = min(half, cx, cy)
    w = h = 2 * half + 1
    vals = []
    for dy in range(half, -half - 1, -1):
        for dx in range(-half, half + 1):
            vals.append(data[(cy + dy) * nx + (cx + dx)])
    sv = sorted(vals)
    med = sv[len(sv) // 2]
    mad = sorted(abs(v - med) for v in vals)[len(vals) // 2]
    sig = max(1.4826 * mad, 50.0)
    lo, hi = med - 1.5 * sig, med + 9.0 * sig
    pix = bytes(max(0, min(255, int(245 - 235 * (v - lo) / max(hi - lo, 1)))) for v in vals)
    write_png_gray(out_png, w, h, pix)


def load_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def build_payload():
    tmp = tempfile.mkdtemp(prefix="v2_figs_")

    # ---- Figure 2: Harvard v2 ----
    h_rows = {(r["arm"], r["selection"]): r for r in load_csv(os.path.join(DATA_DIR, "v2", "harvard.csv"))}
    arch_sum = json.load(open(os.path.join(DATA_DIR, "v2", "archives_summary.json")))

    def h_item(label, arm, sel, color, bold=False, note=""):
        r = h_rows[(arm, sel)]
        rr, lo, hi = float(r["ratio"]), float(r["low"]), float(r["high"])
        pt = float(r["paired_tail"])
        pt_lbl = f"p = {pt:.3f}" if arm != "nuke" else f"p_exc = {pt:.3f}"
        if sel == "matched_stars":
            pt_lbl = "Control"
        return {
            "kind": "row", "label": label,
            "counts": f"{int(r['a']):,} / {int(r['b']):,} (N={int(r['pairs'])})",
            "rr": rr, "lo": lo, "hi": hi, "stat": pt_lbl + (f" · {note}" if note else ""),
            "color": color, "bold": bold,
        }

    fig2_rows = [
        {"kind": "header", "label": "PHOTOMETRIC CALIBRATION CONTROLS (Matched ATLAS Stars)"},
        h_item("Arm 1 Shadow vs. Sunlit Stars", "pre_shadow", "matched_stars", "#475569"),
        h_item("Arm 3 Nuclear vs. Quiet Stars", "nuke", "matched_stars", "#475569"),
        {"kind": "header", "label": "ARM 1: PRE-SPUTNIK 3D TOPOCENTRIC SHADOW (1935–1953, Asteroid-Subtracted Tier 2)"},
        h_item("As-Run Primary Sample (54 Patches)", "pre_shadow", "as_run", "#0f172a", bold=True),
        h_item("J2000-Precessed Strict All-5-Epoch", "pre_shadow", "j2000_strict_all5", "#1d4ed8", bold=True, note="18 boundary pairs removed"),
        h_item("Strict Airmass Gap ≤ 0.35", "pre_shadow", "airmass_gap_le_035", "#2563eb"),
        h_item("Narrow Stellar FWHM (0.55–1.85×)", "pre_shadow", "narrow_fwhm_055_185", "#2563eb"),
        h_item("Deep Subset (Shadow m_lim ≥ 16.5)", "pre_shadow", "shadow_limit_16.5", "#0d9488"),
        h_item("15° Geocentric Grid (< 8° cone)", "pre_shadow", "grid_15_geocentric", "#0d9488"),
        h_item("Non-Defect Only (bit 25 = 0)", "pre_shadow", "no_bit25", "#2563eb"),
        h_item("Forensic Faint bit-25 Sharp-Round", "pre_shadow", "faint_bit25_sharp_round", "#64748b"),
        {"kind": "header", "label": "ARM 3: 1945–1956 SUNLIT ATMOSPHERIC NUCLEAR WINDOWS (±1 day, Tier 2)"},
        h_item("As-Run (>7 d Quiet Controls)", "nuke", "as_run", "#b45309", bold=True),
        h_item("Strict >10 d (5 Pairs Dropped)", "nuke", "quiet_gt10_dropped", "#dc2626", note="drops b70929 [T2=7]"),
        h_item("Live-Rematched >10 d Controls", "nuke", "quiet_gt10_live_rematched", "#0b6e4f", bold=True, note="4/5 replaced live; rb14964 [T2=7]"),
    ]

    # ---- Figure 4: Heidelberg v2 ----
    hs = json.load(open(os.path.join(DATA_DIR, "hdap", "hdap_fig4_stamps.json")))
    hdap_panels = []
    for tag, ga, gb, ret, title, s1, s2, col in [
        ("real_1", hs["real_1"]["stamp"]["stamp_a"], hs["real_1"]["stamp"]["stamp_b"], True,
         "1. Verified Persistent Star (Pan-STARRS)", "B4475a vs. B4476b · 1921 · IN SHADOW",
         "m = 12.3 · locked to 0.27\" on both plates", "#0b6e4f"),
        ("flaw_rej", hs["flaw_rejection"]["stamp_a"], hs["flaw_rejection"]["stamp_b"], False,
         "2. Film Flaws Killed by Twin Hardware", "B5113a vs. B5114b · 1926 · 5' × 5' crop",
         "Scratch + specks on A vanish on B; stars match", "#1d4ed8"),
        ("pinhole", hs["pinhole"]["stamp"]["stamp_a"], hs["pinhole"]["stamp"]["stamp_b"], True,
         "3. Rejected Loose Pinhole Overlap", "B4447a vs. B4448b · 1921 · Orion (886 flaws)",
         "Offset 3.3\", narrow pinhole on A (0.42× PSF)", "#b45309"),
    ]:
        pa, pb = os.path.join(tmp, f"hd_{tag}_a.png"), os.path.join(tmp, f"hd_{tag}_b.png")
        stamp_grid_to_png(ga, pa)
        stamp_grid_to_png(gb, pb)
        hdap_panels.append({"png_a": pa, "png_b": pb, "reticle": ret, "title": title, "sub1": s1, "sub2": s2, "accent": col})

    # Synthetic flash injection averaged curves across B5113a/b & B7807a/b (N=160 per point)
    inj = json.load(open(os.path.join(DATA_DIR, "hdap", "hdap_flash_injection.json")))
    curves = {}
    for reg_key in ("stellar_1p0x", "moderate_0p70x", "brief_glint_0p45x"):
        pts = []
        for amp in ("1.5", "2.5", "4.0", "6.5", "10.0"):
            d1 = inj["B5113a_B5114b"]["regimes"][reg_key][amp]
            d2 = inj["B7807a_B7808b"]["regimes"][reg_key][amp]
            snrs = [x["med_meas_snr"] for x in (d1, d2) if x["med_meas_snr"] > 0]
            snr_m = sum(snrs) / len(snrs) if snrs else float(amp) * 1.4
            pts.append({
                "amp": float(amp), "snr": round(snr_m, 2),
                "tierA": round(0.5 * (d1["rec_tierA"] + d2["rec_tierA"]) * 100.0, 1),
                "strict": round(0.5 * (d1["rec_strict"] + d2["rec_strict"]) * 100.0, 1),
            })
        curves[reg_key] = pts

    # ---- Figure 5: Palomar v2 Ratios ----
    pal_sum = json.load(open(os.path.join(DATA_DIR, "palomar", "v2", "summary.json")))
    cal = {(r["sample"], r["clock"], r["window"], r["endpoint"]): r for r in load_csv(os.path.join(DATA_DIR, "palomar", "v2", "calendar.csv"))}
    rat = {r["window"]: r for r in load_csv(os.path.join(DATA_DIR, "palomar", "v2", "rates.csv"))}
    mod = {(r["window"], r["sample"], r["family"], r["specification"]): r for r in load_csv(os.path.join(DATA_DIR, "palomar", "v2", "models.csv"))}
    shd = {(r["sample"], r["contrast"]): r for r in load_csv(os.path.join(DATA_DIR, "palomar", "v2", "shadow.csv"))}

    def nrow(label, rr, lo, hi, color, bold=False, note=""):
        return {"kind": "row", "label": label, "rr": float(rr), "lo": float(lo), "hi": float(hi), "color": color, "bold": bold, "note": note}

    r_cal_pub = cal[("full_represented", "log_start", "published", "calendar")]
    r_sch_log = cal[("full_zero_filled", "log_start", "published", "schedule")]
    r_sch_cor = cal[("full_zero_filled", "corrected", "published", "schedule")]
    r_u02 = rat["US_days_0_2"]
    m_u02_nb = mod[("US_days_0_2", "all_633", "NB2", "year_factors")]
    m_u02_su = mod[("US_days_0_2", "sunlit_625", "NB2", "year_factors")]
    m_u02_sd = mod[("US_days_0_2", "all_633", "NB2", "sky_dust")]
    m_72h_nb = mod[("US_hours_0_72", "all_633", "NB2", "year_factors")]
    m_pm1_nb = mod[("US_days_pm1", "all_633", "NB2", "year_factors")]
    m_pm1_po = mod[("US_days_pm1", "all_633", "Poisson", "year_factors")]
    m_pm1_55 = mod[("US_days_pm1_exclude_195503", "no_195503", "Poisson", "year_factors")]
    m_pst_nb = mod[("US_PST_0_2", "all_633", "NB2", "year_factors")]
    m_sit_nb = mod[("US_site_0_2", "all_633", "NB2", "year_factors")]
    m_pub_nb = mod[("published_pm1", "all_633", "NB2", "year_factors")]

    fig5_nuke = [
        {"kind": "header", "label": "2,718-DAY CALENDAR SCHEDULE DECOMPOSITION"},
        nrow("Published Binary Calendar (±1 d)", r_cal_pub["ratio"], r_cal_pub["low"], r_cal_pub["high"], "#dc2626", note="STScI log"),
        nrow("Pure Dome Schedule (STScI Log)", r_sch_log["ratio"], r_sch_log["low"], r_sch_log["high"], "#d97706", note="Zero transient data"),
        nrow("Pure Dome Schedule (Calibrated)", r_sch_cor["ratio"], r_sch_cor["low"], r_sch_cor["high"], "#64748b", note="After date fixes"),
        {"kind": "header", "label": "PLATE-LEVEL COUNTS & CLUSTERED REGRESSION (633 Plates)"},
        nrow("US 0–2 d: Unadjusted Per-Plate", r_u02["per_plate"], r_u02["plate_low"], r_u02["plate_high"], "#475569"),
        nrow("US 0–2 d: Unadjusted Per-Minute", r_u02["per_minute"], r_u02["minute_low"], r_u02["minute_high"], "#475569"),
        nrow("US 0–2 d: NB2 Year-Factors", m_u02_nb["adjusted"], m_u02_nb["low"], m_u02_nb["high"], "#0f172a", bold=True, note=f"placebo p={float(m_u02_nb['placebo_p']):.2f}"),
        nrow("US 0–2 d: Sunlit-Only NB2 (625)", m_u02_su["adjusted"], m_u02_su["low"], m_u02_su["high"], "#0b6e4f", bold=True),
        nrow("US 0–2 d: NB2 Sky + Dust", m_u02_sd["adjusted"], m_u02_sd["low"], m_u02_sd["high"], "#2563eb"),
        nrow("US 0–72 h Exact: NB2 Year-Factors", m_72h_nb["adjusted"], m_72h_nb["low"], m_72h_nb["high"], "#2563eb", note=f"placebo p={float(m_72h_nb['placebo_p']):.2f}"),
        nrow("US ±1 d: NB2 Year-Factors", m_pm1_nb["adjusted"], m_pm1_nb["low"], m_pm1_nb["high"], "#1d4ed8", note=f"placebo p={float(m_pm1_nb['placebo_p']):.2f}"),
        nrow("US ±1 d: Poisson Year-Factors", m_pm1_po["adjusted"], m_pm1_po["low"], m_pm1_po["high"], "#b45309", note="Borderline (1.003)"),
        nrow("US ±1 d: Poisson (Excl. Mar 1955)", m_pm1_55["adjusted"], m_pm1_55["low"], m_pm1_55["high"], "#64748b", note="Crosses 1.0"),
        nrow("US PST 0–2 d: NB2 Year-Factors", m_pst_nb["adjusted"], m_pst_nb["low"], m_pst_nb["high"], "#2563eb"),
        nrow("US Site-Date 0–2 d: NB2", m_sit_nb["adjusted"], m_sit_nb["low"], m_sit_nb["high"], "#2563eb"),
        nrow("Worldwide ±1 d: NB2 Year-Factors", m_pub_nb["adjusted"], m_pub_nb["low"], m_pub_nb["high"], "#0d9488"),
    ]

    def srow(label, sample, contrast, color, bold=False, note=""):
        r = shd[(sample, contrast)]
        return {"kind": "row", "label": label, "rr": float(r["ratio"]), "lo": float(r["low"]), "hi": float(r["high"]), "color": color, "bold": bold, "note": note}

    fano_d9 = pal_sum["vasco"]["d9_plate_fano_factor"]
    fig5_shadow = [
        {"kind": "header", "label": "WITHDRAWN v1 LEGACY SUBSET (Spatial-Hole Artifact)"},
        srow("Set R Pooled (Legacy, 93 Empty Pl.)", "set_r_log_start", "pooled", "#94a3b8", note="Withdrawn in v2"),
        {"kind": "header", "label": "FULL 107,875 CATALOG: POOLED VS. WITHIN-PLATE"},
        srow("Full Catalog Pooled (8 Shadow Pl.)", "integrated", "pooled", "#dc2626", bold=True, note="338.6 / 583.6"),
        srow("Pooled, Omit XE472 + XE532", "minus_XE472_XE532", "pooled", "#d97706", bold=True, note="Taurus low-N pair"),
        srow("Within-Plate (7 Partial Plates)", "integrated", "within", "#2563eb"),
        srow("Within-Plate Resolved (6 Plates)", "resolved", "within", "#0f172a", bold=True, note="213.6 / 261.5"),
        srow("Within-Plate, Omit XE415 (5 Pl.)", "resolved_minus_XE415", "within", "#0b6e4f", note="Reverses > 1.0"),
        {"kind": "header", "label": "CENTRAL 6° × 6° GNOMONIC DENSITY LADDER (6 Plates)"},
        srow("Cropped Random Controls", "central_random", "within", "#475569"),
        srow("Uniform 60 × 60 Grid", "central_flat", "within", "#2563eb"),
        srow("Empirical Plate Density (σ = 2)", "central_density", "within", "#0b6e4f", bold=True, note="210.6 / 221.8"),
        srow("Empirical Density, Omit XE415", "central_density_minus_XE415", "within", "#0d9488"),
        {"kind": "header", "label": f"TOP-DECILE D9 (Hyper-Clustered, Fano = {fano_d9:.1f}×)"},
        srow("Top-Decile D9 Pooled (8 Plates)", "integrated_d9", "pooled", "#b45309", note="22.4 / 58.4"),
        srow("Top-Decile D9 Within-Plate (4 Pl.)", "integrated_d9", "within", "#64748b", note="Only 90 objects"),
    ]

    # ---- Figure 6: Corrected DSS Cutouts ----
    cuts = {r["file"]: r for r in load_csv(os.path.join(DATA_DIR, "palomar", "v2", "cutouts.csv"))}
    cut_dir = os.path.join(DATA_DIR, "palomar", "dss_cutouts")
    fig6_cards = []
    for base_tag, heading, badge, col in [
        ("SH_08L9_1", "1. Fully Shadowed Field: 08L9 / XE422", "100.0% SHADOWED (1953-01-09)", "#1d4ed8"),
        ("SU_SetR_1", "2. v1 Mislabel Corrected: 08RS / XE472", "98.5% SHADOWED (NOT SUNLIT!)", "#dc2626"),
        ("SU_SetR_2", "3. Verified Sunlit Field: 06DF / XE322", "0.0% OBSCURATION (SUNLIT)", "#0b6e4f"),
        ("SU_SetR_3", "4. Verified Sunlit Field: 06OE / XE323", "0.0% OBSCURATION (SUNLIT)", "#0b6e4f"),
    ]:
        fn = f"{base_tag}_red.fits"
        cr = cuts[fn]
        pr = os.path.join(tmp, f"{base_tag}_r.png")
        pb = os.path.join(tmp, f"{base_tag}_b.png")
        fits_crop_to_png(os.path.join(cut_dir, fn), pr)
        fits_crop_to_png(os.path.join(cut_dir, f"{base_tag}_blue.fits"), pb)
        fig6_cards.append({
            "png_r": pr, "png_b": pb, "heading": heading, "badge": badge, "accent": col,
            "meta1": f"Plate {cr['plateID']} ({cr['region']}) · File: {base_tag}",
            "meta2": f"Header DATE-OBS: {cr['date_obs_header']}",
            "meta3": f"J2000: RA {float(cr['ra_deg']):.4f}°, Dec {float(cr['dec_deg']):+.4f}° · Obsc.: {float(cr['mean_obscuration'])*100:.1f}%",
        })

    payload = {
        "fig2_rows": fig2_rows,
        "hdap_panels": hdap_panels,
        "b5984_stamp": os.path.join(DATA_DIR, "hdap", "B5984a_B5985b_survivor_stamp.png"),
        "b5984_legacy": os.path.join(DATA_DIR, "hdap", "B5984a_B5985b_legacy_dr10.jpg"),
        "hdap_curves": curves,
        "hdap_exact": arch_sum["heidelberg"].get("hdap_exact_retained_exposure", {}),
        "fig5_nuke": fig5_nuke,
        "fig5_shadow": fig5_shadow,
        "placebo_cv": pal_sum["shadow_density_placebo_cv"],
        "taurus": pal_sum["taurus_perseus_sparsity"],
        "fig6_cards": fig6_cards,
    }
    p_path = os.path.join(tmp, "v2_payload.json")
    with open(p_path, "w") as f:
        json.dump(payload, f)
    return p_path


SWIFT_CODE = r'''
import Foundation
import CoreGraphics
import CoreText
import ImageIO
import UniformTypeIdentifiers

let args = CommandLine.arguments
let payloadPath = args[1]
let figDir = args[2]

let data = try Data(contentsOf: URL(fileURLWithPath: payloadPath))
let root = try JSONSerialization.jsonObject(with: data) as! [String: Any]

func hexColor(_ hex: String, alpha: CGFloat = 1.0) -> CGColor {
    var s = hex.trimmingCharacters(in: .whitespacesAndNewlines)
    if s.hasPrefix("#") { s.removeFirst() }
    var rgb: UInt64 = 0
    Scanner(string: s).scanHexInt64(&rgb)
    let r = CGFloat((rgb >> 16) & 0xFF) / 255.0
    let g = CGFloat((rgb >> 8) & 0xFF) / 255.0
    let b = CGFloat(rgb & 0xFF) / 255.0
    return CGColor(colorSpace: CGColorSpaceCreateDeviceRGB(), components: [r, g, b, alpha])!
}

func makeCtx(_ w: Int, _ h: Int) -> CGContext {
    let cs = CGColorSpaceCreateDeviceRGB()
    let ctx = CGContext(data: nil, width: w, height: h, bitsPerComponent: 8, bytesPerRow: w * 4,
                        space: cs, bitmapInfo: CGImageAlphaInfo.premultipliedLast.rawValue)!
    ctx.setFillColor(hexColor("#ffffff"))
    ctx.fill(CGRect(x: 0, y: 0, width: w, height: h))
    ctx.translateBy(x: 0, y: CGFloat(h))
    ctx.scaleBy(x: 1, y: -1)
    ctx.setShouldAntialias(true)
    ctx.setAllowsFontSmoothing(true)
    return ctx
}

func savePNG(_ ctx: CGContext, _ path: String) {
    let img = ctx.makeImage()!
    let url = URL(fileURLWithPath: path) as CFURL
    let dst = CGImageDestinationCreateWithURL(url, UTType.png.identifier as CFString, 1, nil)!
    CGImageDestinationAddImage(dst, img, nil)
    CGImageDestinationFinalize(dst)
}

func loadImg(_ path: String) -> CGImage {
    let url = URL(fileURLWithPath: path) as CFURL
    let src = CGImageSourceCreateWithURL(url, nil)!
    return CGImageSourceCreateImageAtIndex(src, 0, nil)!
}

func drawText(_ ctx: CGContext, _ str: String, x: CGFloat, y: CGFloat, size: CGFloat,
              bold: Bool = false, color: String = "#0f172a", align: String = "left") {
    let fontName = bold ? "HelveticaNeue-Bold" : "HelveticaNeue"
    let font = CTFontCreateWithName(fontName as CFString, size, nil)
    let attrs: [NSAttributedString.Key: Any] = [
        NSAttributedString.Key(kCTFontAttributeName as String): font,
        NSAttributedString.Key(kCTForegroundColorAttributeName as String): hexColor(color),
    ]
    let line = CTLineCreateWithAttributedString(NSAttributedString(string: str, attributes: attrs))
    let bounds = CTLineGetBoundsWithOptions(line, .useOpticalBounds)
    var drawX = x
    if align == "center" { drawX = x - bounds.width / 2.0 }
    else if align == "right" { drawX = x - bounds.width }
    ctx.saveGState()
    ctx.textMatrix = CGAffineTransform(scaleX: 1.0, y: -1.0)
    ctx.textPosition = CGPoint(x: drawX, y: y)
    CTLineDraw(line, ctx)
    ctx.restoreGState()
}

func drawRoundRect(_ ctx: CGContext, _ rect: CGRect, r: CGFloat, fill: String?, stroke: String?, lw: CGFloat = 1.0) {
    let p = CGPath(roundedRect: rect, cornerWidth: r, cornerHeight: r, transform: nil)
    if let f = fill { ctx.setFillColor(hexColor(f)); ctx.addPath(p); ctx.fillPath() }
    if let s = stroke { ctx.setStrokeColor(hexColor(s)); ctx.setLineWidth(lw); ctx.addPath(p); ctx.strokePath() }
}

func drawCroppedImage(_ ctx: CGContext, _ img: CGImage, in rect: CGRect, crisp: Bool = true) {
    ctx.saveGState()
    ctx.interpolationQuality = crisp ? .none : .high
    ctx.translateBy(x: rect.minX, y: rect.maxY)
    ctx.scaleBy(x: 1, y: -1)
    ctx.draw(img, in: CGRect(x: 0, y: 0, width: rect.width, height: rect.height))
    ctx.restoreGState()
    ctx.setStrokeColor(hexColor("#64748b")); ctx.setLineWidth(1.1); ctx.stroke(rect)
}

func drawReticle(_ ctx: CGContext, _ rect: CGRect, color: String) {
    let cx = rect.midX, cy = rect.midY
    ctx.setStrokeColor(hexColor(color, alpha: 0.92)); ctx.setLineWidth(2.0)
    ctx.move(to: CGPoint(x: cx - 18, y: cy)); ctx.addLine(to: CGPoint(x: cx - 7, y: cy))
    ctx.move(to: CGPoint(x: cx + 7, y: cy)); ctx.addLine(to: CGPoint(x: cx + 18, y: cy))
    ctx.move(to: CGPoint(x: cx, y: cy - 18)); ctx.addLine(to: CGPoint(x: cx, y: cy - 7))
    ctx.move(to: CGPoint(x: cx, y: cy + 7)); ctx.addLine(to: CGPoint(x: cx, y: cy + 18))
    ctx.strokePath()
}

// =========================================================================
// FIGURE 2 (v2): Harvard DASCH DR7 Forest Plot + Sensitivity + Live Rematch
// =========================================================================
do {
    let W = 1920, H = 1020
    let ctx = makeCtx(W, H)
    drawText(ctx, "Figure 2. Harvard DASCH DR7 Independent Replication & Protocol Sensitivity (858 Clean Matched Plates)",
             x: 56, y: 50, size: 25, bold: true)
    drawText(ctx, "Log-scale Rate Ratios (95% paired bootstrap CIs, exact paired tails) across pre-registered, J2000-precessed, depth, and live-rematched >10 d nuclear controls.",
             x: 56, y: 79, size: 15, color: "#475569")

    let pL: CGFloat = 650, pR: CGFloat = 1340, pTop: CGFloat = 128, pBot: CGFloat = 842
    let minV = 0.16, maxV = 12.0
    func xLog(_ v: Double) -> CGFloat {
        let clamped = max(minV, min(maxV, v))
        return pL + CGFloat((log10(clamped) - log10(minV)) / (log10(maxV) - log10(minV))) * (pR - pL)
    }

    // Reference bands
    ctx.setFillColor(hexColor("#fee2e2", alpha: 0.65))
    ctx.fill(CGRect(x: xLog(0.32), y: pTop, width: xLog(0.35) - xLog(0.32), height: pBot - pTop))
    drawText(ctx, "PASP shadow", x: xLog(0.335), y: pTop - 10, size: 11.5, bold: true, color: "#b91c1c", align: "center")

    ctx.setFillColor(hexColor("#fef3c7", alpha: 0.65))
    ctx.fill(CGRect(x: xLog(1.45), y: pTop, width: xLog(3.98) - xLog(1.45), height: pBot - pTop))
    drawText(ctx, "Claimed POSS-I nuclear band (1.45–3.98×)", x: (xLog(1.45) + xLog(3.98))/2, y: pTop - 10, size: 11.5, bold: true, color: "#b45309", align: "center")

    for t in [0.2, 0.35, 0.5, 1.0, 2.0, 4.0, 8.0] {
        let tx = xLog(t)
        ctx.saveGState()
        if t == 1.0 {
            ctx.setStrokeColor(hexColor("#0f172a")); ctx.setLineWidth(2.0); ctx.setLineDash(phase: 0, lengths: [6, 4])
        } else {
            ctx.setStrokeColor(hexColor("#e2e8f0")); ctx.setLineWidth(1.0)
        }
        ctx.move(to: CGPoint(x: tx, y: pTop)); ctx.addLine(to: CGPoint(x: tx, y: pBot)); ctx.strokePath()
        ctx.restoreGState()
        drawText(ctx, t == 1.0 ? "1.0 (Null)" : String(format: "%g×", t), x: tx, y: pBot + 24, size: 13.5, bold: t == 1.0, color: t == 1.0 ? "#0f172a" : "#64748b", align: "center")
    }
    ctx.setStrokeColor(hexColor("#94a3b8")); ctx.setLineWidth(1.3)
    ctx.move(to: CGPoint(x: pL, y: pBot)); ctx.addLine(to: CGPoint(x: pR, y: pBot)); ctx.strokePath()
    drawText(ctx, "Rate Ratio (Condition A / Control B, log scale)", x: (pL + pR)/2, y: pBot + 50, size: 14, bold: true, color: "#334155", align: "center")

    // Column headers
    drawText(ctx, "Arm / Sensitivity Selection", x: 64, y: pTop - 10, size: 13.5, bold: true, color: "#334155")
    drawText(ctx, "Counts A / B", x: 482, y: pTop - 10, size: 13.5, bold: true, color: "#334155")
    drawText(ctx, "RR [95% CI] · Exact Paired Tail", x: 1378, y: pTop - 10, size: 13.5, bold: true, color: "#334155")

    let rows = root["fig2_rows"] as! [[String: Any]]
    var curY = pTop + 14
    for r in rows {
        let kind = r["kind"] as! String
        if kind == "header" {
            curY += 10
            drawRoundRect(ctx, CGRect(x: 56, y: curY - 14, width: 1808, height: 28), r: 4, fill: "#f1f5f9", stroke: nil)
            drawText(ctx, r["label"] as! String, x: 66, y: curY + 5, size: 12.8, bold: true, color: "#334155")
            curY += 34
        } else {
            let bold = r["bold"] as! Bool
            let col = r["color"] as! String
            let rr = r["rr"] as! Double
            let lo = r["lo"] as! Double
            let hi = r["hi"] as! Double
            if bold {
                drawRoundRect(ctx, CGRect(x: 56, y: curY - 17, width: 1808, height: 34), r: 5, fill: "#f8fafc", stroke: "#e2e8f0", lw: 1.0)
            }
            drawText(ctx, r["label"] as! String, x: 66, y: curY + 5, size: 14, bold: bold, color: bold ? "#0f172a" : "#1e293b")
            drawText(ctx, r["counts"] as! String, x: 482, y: curY + 5, size: 13.2, bold: bold, color: "#475569")

            let xlo = xLog(lo), xhi = xLog(hi), xrr = xLog(rr)
            ctx.setStrokeColor(hexColor(col)); ctx.setLineWidth(bold ? 3.2 : 2.2)
            ctx.move(to: CGPoint(x: xlo, y: curY)); ctx.addLine(to: CGPoint(x: xhi, y: curY)); ctx.strokePath()
            ctx.move(to: CGPoint(x: xlo, y: curY - 6)); ctx.addLine(to: CGPoint(x: xlo, y: curY + 6)); ctx.strokePath()
            if hi <= maxV {
                ctx.move(to: CGPoint(x: xhi, y: curY - 6)); ctx.addLine(to: CGPoint(x: xhi, y: curY + 6)); ctx.strokePath()
            } else {
                // right arrow
                ctx.move(to: CGPoint(x: xhi - 8, y: curY - 5)); ctx.addLine(to: CGPoint(x: xhi, y: curY)); ctx.addLine(to: CGPoint(x: xhi - 8, y: curY + 5)); ctx.strokePath()
            }
            ctx.setFillColor(hexColor(col))
            let rad: CGFloat = bold ? 6.5 : 5.0
            ctx.fillEllipse(in: CGRect(x: xrr - rad, y: curY - rad, width: rad*2, height: rad*2))

            let statTxt = String(format: "%.2f [%.2f, %.2f] · %@", rr, lo, hi, r["stat"] as! String)
            drawText(ctx, statTxt, x: 1378, y: curY + 5, size: 13.2, bold: bold, color: bold ? col : "#334155")
            curY += 44
        }
    }

    drawRoundRect(ctx, CGRect(x: 56, y: 916, width: 1808, height: 78), r: 8, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.2)
    drawText(ctx, "v2 Forensics Summary: (1) Raw-cache verification confirms 0 / 607 planned pairs were dropped by T2_starlike > 10 (all 27 non-WCS drops were genuine vector-shift double exposures).",
             x: 72, y: 946, size: 13.5, bold: true, color: "#0f172a")
    drawText(ctx, "(2) Precessing Meeus Sun/observer vectors to J2000 shifts 18/241 Arm 1 pairs off strict all-5-epoch umbra; strict N=223 gives 82 vs 98 (RR=0.84, p=0.246). (3) Live >10 d nuclear rematch (N=39) restores 12 vs 10 (RR=1.20, p=0.467) while illustrating extreme single-plate fragility.",
             x: 72, y: 974, size: 13.2, color: "#475569")
    savePNG(ctx, figDir + "/fig2_harvard_v2.png")
}

// =========================================================================
// FIGURE 4 (v2): Heidelberg Twin-Tube Hardware, B5984a/b Halo & Flash Injection
// =========================================================================
do {
    let W = 1920, H = 1120
    let ctx = makeCtx(W, H)
    drawText(ctx, "Figure 4. Heidelberg Simultaneous Twin-Tube Plates (1920–1957): Halo Resolution & Synthetic Flash Injection",
             x: 56, y: 50, size: 25, bold: true)
    drawText(ctx, "16-inch Bruce Double Astrograph (228 clean plates; exact overlap 19.995 shadow & 20.181 sunlit unmasked deg²·hr) + 2,400-source real FITS flash recovery.",
             x: 56, y: 79, size: 15, color: "#475569")

    // LEFT PANEL A: 3 Twin pairs + Row 4 resolved B5984a/b + Legacy DR10
    let lx0: CGFloat = 56, ly0: CGFloat = 108, lw: CGFloat = 930, lh: CGFloat = 910
    drawRoundRect(ctx, CGRect(x: lx0, y: ly0, width: lw, height: lh), r: 10, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.4)
    drawText(ctx, "A. Simultaneous Plate A vs. Plate B Real Scans & Resolved Tier B Survivor", x: lx0 + 22, y: ly0 + 34, size: 18, bold: true)
    drawText(ctx, "Plate A (Tube 1)", x: lx0 + 106, y: ly0 + 58, size: 13, bold: true, color: "#475569", align: "center")
    drawText(ctx, "Plate B (Tube 2)", x: lx0 + 286, y: ly0 + 58, size: 13, bold: true, color: "#475569", align: "center")
    drawText(ctx, "Empirical Classification", x: lx0 + 392, y: ly0 + 58, size: 13, bold: true, color: "#475569")

    let panels = root["hdap_panels"] as! [[String: Any]]
    for (i, p) in panels.enumerated() {
        let ry = ly0 + 72 + CGFloat(i) * 194
        let sz: CGFloat = 166
        let accent = p["accent"] as! String
        drawRoundRect(ctx, CGRect(x: lx0 + 16, y: ry - 4, width: lw - 32, height: 182), r: 8, fill: "#ffffff", stroke: "#e2e8f0", lw: 1.1)
        for (j, kpath) in ["png_a", "png_b"].enumerated() {
            let rect = CGRect(x: lx0 + 24 + CGFloat(j) * 180, y: ry + 4, width: sz, height: sz)
            drawCroppedImage(ctx, loadImg(p[kpath] as! String), in: rect, crisp: true)
            if p["reticle"] as! Bool { drawReticle(ctx, rect, color: accent) }
        }
        let tx = lx0 + 392
        drawText(ctx, p["title"] as! String, x: tx, y: ry + 48, size: 16.5, bold: true, color: accent)
        drawText(ctx, p["sub1"] as! String, x: tx, y: ry + 78, size: 14, color: "#334155")
        drawText(ctx, p["sub2"] as! String, x: tx, y: ry + 106, size: 13.5, color: "#475569")
        if i == 1 {
            drawText(ctx, "Central spiral galaxy matches identically on A & B.", x: tx, y: ry + 134, size: 12.8, color: "#64748b")
        }
    }

    // Row 4: Resolved Tier B Survivor B5984a_B5985b (dual stamp + Legacy Survey DR10!)
    let ry4 = ly0 + 72 + 3 * 194
    drawRoundRect(ctx, CGRect(x: lx0 + 16, y: ry4 - 4, width: lw - 32, height: 238), r: 8, fill: "#fffbeb", stroke: "#fcd34d", lw: 1.4)
    drawText(ctx, "4. RESOLVED Tier B Survivor: B5984a / B5985b (1931, IN SHADOW, 16.6379°, +6.6996°)", x: lx0 + 28, y: ry4 + 22, size: 15.6, bold: true, color: "#b45309")
    let stImg = loadImg(root["b5984_stamp"] as! String)
    let legImg = loadImg(root["b5984_legacy"] as! String)
    drawCroppedImage(ctx, stImg, in: CGRect(x: lx0 + 28, y: ry4 + 34, width: 326, height: 152), crisp: false)
    drawCroppedImage(ctx, legImg, in: CGRect(x: lx0 + 368, y: ry4 + 34, width: 152, height: 152), crisp: false)
    drawReticle(ctx, CGRect(x: lx0 + 368, y: ry4 + 34, width: 152, height: 152), color: "#facc15")
    drawText(ctx, "Raw Plate A & B stamps", x: lx0 + 191, y: ry4 + 206, size: 12.5, bold: true, color: "#475569", align: "center")
    drawText(ctx, "Legacy DR10 (1' × 1')", x: lx0 + 444, y: ry4 + 206, size: 12.5, bold: true, color: "#475569", align: "center")
    let bx4 = lx0 + 536
    drawText(ctx, "Diagnosis: Unmasked Halo", x: bx4, y: ry4 + 62, size: 15, bold: true, color: "#92400e")
    drawText(ctx, "• Center sky is empty in Legacy DR10", x: bx4, y: ry4 + 88, size: 13, color: "#334155")
    drawText(ctx, "  and unfiltered Pan-STARRS DR2.", x: bx4, y: ry4 + 108, size: 13, color: "#334155")
    drawText(ctx, "• Sits on halo shoulder of Gaia DR3", x: bx4, y: ry4 + 134, size: 13, color: "#334155")
    drawText(ctx, "  2576580327166267136 (BP=12.86,", x: bx4, y: ry4 + 154, size: 13, color: "#334155")
    drawText(ctx, "  17.6\" away; outside BP<10.5 mask).", x: bx4, y: ry4 + 174, size: 13, color: "#334155")
    drawText(ctx, "• Not an isolated pre-Sputnik flash.", x: bx4, y: ry4 + 202, size: 13, bold: true, color: "#0b6e4f")

    // RIGHT PANEL: Top Funnel (B) + Bottom Synthetic Flash Injection Curves (C)
    let rx0: CGFloat = 1008, ry0: CGFloat = 108, rw: CGFloat = 856, rh: CGFloat = 910
    drawRoundRect(ctx, CGRect(x: rx0, y: ry0, width: rw, height: rh), r: 10, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.4)

    drawText(ctx, "B. Hardware Rejection & Persistent-Star Cut Completeness", x: rx0 + 22, y: ry0 + 34, size: 18, bold: true)
    let funnel: [(String, String, String, Double, String)] = [
        ("1. Single-Plate Non-Gaia Dots", "5,691 Shadow · 6,226 Sunlit · 1,215 Nuclear (228 plates)", "13,132", 1.00, "#94a3b8"),
        ("2. Strict Tier A Twin Matches (A + B)", "99.7% rejected by twin tubes (12 Sh · 15 Su · 8 Nk; bg = 22.2)", "35", 0.34, "#f59e0b"),
        ("3. Pan-STARRS Persistent Stars", "22 verified; only 6/22 (27.3%) pass post-hoc cut (14 fail FWHM, 10 sep)", "22 (6 strict)", 0.25, "#2563eb"),
        ("4. Unexplained Strict Tier A Flashes", "Shadow: 0   |   Sunlit: 0   |   Nuclear: 0  (B5984a/b = Tier B halo)", "0", 0.00, "#0b6e4f"),
    ]
    let barW: CGFloat = 780
    for (i, it) in funnel.enumerated() {
        let fy = ry0 + 62 + CGFloat(i) * 86
        drawText(ctx, it.0, x: rx0 + 26, y: fy + 15, size: 14.8, bold: true)
        drawText(ctx, it.2, x: rx0 + rw - 26, y: fy + 15, size: 16.5, bold: true, color: it.4, align: "right")
        drawRoundRect(ctx, CGRect(x: rx0 + 26, y: fy + 24, width: barW, height: 20), r: 5, fill: "#e2e8f0", stroke: nil)
        drawRoundRect(ctx, CGRect(x: rx0 + 26, y: fy + 24, width: it.3 <= 0 ? 5.0 : max(14.0, barW * CGFloat(it.3)), height: 20), r: 5, fill: it.4, stroke: nil)
        drawText(ctx, it.1, x: rx0 + 26, y: fy + 62, size: 12.8, bold: i == 3, color: i == 3 ? "#0b6e4f" : "#475569")
    }

    ctx.setStrokeColor(hexColor("#cbd5e1")); ctx.setLineWidth(1.2)
    ctx.move(to: CGPoint(x: rx0 + 22, y: ry0 + 422)); ctx.addLine(to: CGPoint(x: rx0 + rw - 22, y: ry0 + 422)); ctx.strokePath()

    // Panel C: 2,400-Source Real FITS Flash Injection & Recovery Curves!
    drawText(ctx, "C. 2,400-Source Synthetic Flash Injection on Real Bruce FITS", x: rx0 + 22, y: ry0 + 448, size: 18, bold: true)
    drawText(ctx, "Measured recovery through extract_fits.c + Gaia WCS + exact cuts (B5113a/b & B7807a/b, N=160/pt)", x: rx0 + 22, y: ry0 + 470, size: 12.8, color: "#64748b")

    // Unobstructed 2-column legend cleanly ABOVE the chart!
    drawRoundRect(ctx, CGRect(x: rx0 + 22, y: ry0 + 482, width: rw - 44, height: 68), r: 6, fill: "#ffffff", stroke: "#cbd5e1", lw: 1.0)
    let legItems: [(String, String, Bool, Int, Int)] = [
        ("1.0× Stellar PSF — Tier A (96–98% at SNR≥10)", "#2563eb", false, 0, 0),
        ("1.0× Stellar PSF — StrictPost (89–92%)", "#1d4ed8", true, 0, 1),
        ("0.70× Moderate PSF — StrictPost (26% at SNR~9)", "#d97706", true, 0, 2),
        ("0.45× Brief Glint — Tier A (79% at SNR~10)", "#ef4444", false, 1, 0),
        ("0.45× Brief Glint — StrictPost (0.0% — 0/160!)", "#b91c1c", true, 1, 1),
    ]
    for li in legItems {
        let lx = rx0 + 34 + CGFloat(li.3) * 412
        let ly = ry0 + 501 + CGFloat(li.4) * 21
        ctx.saveGState()
        ctx.setStrokeColor(hexColor(li.1)); ctx.setLineWidth(2.8)
        if li.2 { ctx.setLineDash(phase: 0, lengths: [5, 3]) }
        ctx.move(to: CGPoint(x: lx, y: ly - 4)); ctx.addLine(to: CGPoint(x: lx + 24, y: ly - 4)); ctx.strokePath()
        ctx.restoreGState()
        drawText(ctx, li.0, x: lx + 32, y: ly, size: 11.6, bold: li.1 == "#b91c1c", color: li.1 == "#b91c1c" ? "#b91c1c" : "#1e293b")
    }

    let cL = rx0 + 72, cR = rx0 + rw - 36, cTop = ry0 + 568, cBot = ry0 + 840
    let minS = 3.5, maxS = 15.5
    func xS(_ v: Double) -> CGFloat { return cL + CGFloat((v - minS) / (maxS - minS)) * (cR - cL) }
    func yP(_ v: Double) -> CGFloat { return cBot - CGFloat(v / 100.0) * (cBot - cTop) }

    for gv in [0.0, 25.0, 50.0, 75.0, 100.0] {
        let gy = yP(gv)
        ctx.setStrokeColor(hexColor(gv == 0 ? "#64748b" : "#e2e8f0")); ctx.setLineWidth(gv == 0 ? 1.4 : 1.0)
        ctx.move(to: CGPoint(x: cL, y: gy)); ctx.addLine(to: CGPoint(x: cR, y: gy)); ctx.strokePath()
        drawText(ctx, String(format: "%.0f%%", gv), x: cL - 10, y: gy + 5, size: 12.5, color: "#475569", align: "right")
    }
    for sv in [4.0, 6.0, 8.0, 10.0, 12.0, 14.0] {
        let gx = xS(sv)
        ctx.setStrokeColor(hexColor("#e2e8f0")); ctx.setLineWidth(1.0)
        ctx.move(to: CGPoint(x: gx, y: cTop)); ctx.addLine(to: CGPoint(x: gx, y: cBot)); ctx.strokePath()
        drawText(ctx, String(format: "%.0f", sv), x: gx, y: cBot + 22, size: 12.5, color: "#475569", align: "center")
    }
    drawText(ctx, "Measured Single-Tube Peak SNR", x: (cL + cR)/2, y: cBot + 46, size: 13.5, bold: true, color: "#334155", align: "center")

    let curves = root["hdap_curves"] as! [String: [[String: Any]]]
    func plotCurve(_ key: String, field: String, color: String, dashed: Bool, lw: CGFloat = 3.0) {
        let pts = curves[key]!
        let valid = pts.filter { ($0["snr"] as! Double) >= 3.8 }
        if valid.count < 2 { return }
        ctx.saveGState()
        ctx.setStrokeColor(hexColor(color)); ctx.setLineWidth(lw)
        if dashed { ctx.setLineDash(phase: 0, lengths: [7, 5]) }
        for (i, pt) in valid.enumerated() {
            let px = xS(pt["snr"] as! Double), py = yP(pt[field] as! Double)
            if i == 0 { ctx.move(to: CGPoint(x: px, y: py)) } else { ctx.addLine(to: CGPoint(x: px, y: py)) }
        }
        ctx.strokePath()
        ctx.restoreGState()
        ctx.setFillColor(hexColor(color))
        for pt in valid {
            let px = xS(pt["snr"] as! Double), py = yP(pt[field] as! Double)
            ctx.fillEllipse(in: CGRect(x: px - 5, y: py - 5, width: 10, height: 10))
        }
    }

    plotCurve("stellar_1p0x", field: "tierA", color: "#2563eb", dashed: false, lw: 3.0)
    plotCurve("stellar_1p0x", field: "strict", color: "#1d4ed8", dashed: true, lw: 3.0)
    plotCurve("moderate_0p70x", field: "strict", color: "#d97706", dashed: true, lw: 2.8)
    plotCurve("brief_glint_0p45x", field: "tierA", color: "#ef4444", dashed: false, lw: 2.6)
    plotCurve("brief_glint_0p45x", field: "strict", color: "#b91c1c", dashed: true, lw: 3.4)

    drawRoundRect(ctx, CGRect(x: 56, y: 1034, width: 1808, height: 64), r: 8, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.2)
    drawText(ctx, "v2 Revision: The uncalibrated v1.0.2 upper bound (0.148 deg⁻² hr⁻¹, 8.2× tighter) is withdrawn. Synthetic injection proves strict post-hoc cuts recover bright full-PSF flashes (89–92% at SNR ≥ 10)",
             x: 72, y: 1061, size: 13.4, bold: true, color: "#0f172a")
    drawText(ctx, "over exact unmasked overlap (20.181 deg²·hr), yielding ≤ 0.16–0.19 deg⁻² hr⁻¹ for full-PSF SNR ≥ 10 events, while crisp sub-second 0.45× glints are rejected (0%) by the FWHM ≥ 0.60× filter.",
             x: 72, y: 1085, size: 13.1, color: "#475569")
    savePNG(ctx, figDir + "/fig4_heidelberg_v2.png")
}

// =========================================================================
// FIGURE 5 (v2): Palomar Full-Catalog 107,875 Nuclear & Shadow Forest Plot
// =========================================================================
do {
    let W = 1920, H = 1090
    let ctx = makeCtx(W, H)
    drawText(ctx, "Figure 5. Palomar POSS-I v2 Full-Catalog Reanalysis (107,875 VASCO-ML v2.0.0 Candidates & Calibrated Times)",
             x: 56, y: 48, size: 24.5, bold: true)
    drawText(ctx, "Replaces v1 Set R claims: (A) Nuclear-test schedule decomposition & month-clustered regression (633 plates); (B) Exposure-integrated J2000 Earth's-shadow contrasts.",
             x: 56, y: 77, size: 14.8, color: "#475569")

    // --- LEFT PANEL A: Nuclear ---
    let ax0: CGFloat = 56, ay0: CGFloat = 104, aw: CGFloat = 892, ah: CGFloat = 892
    drawRoundRect(ctx, CGRect(x: ax0, y: ay0, width: aw, height: ah), r: 10, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.4)
    drawText(ctx, "A. Atmospheric Nuclear-Test Windows (633 Plates)", x: ax0 + 20, y: ay0 + 32, size: 17.5, bold: true)

    let apL = ax0 + 306, apR = ax0 + 626, apTop = ay0 + 68, apBot = ay0 + ah - 74
    let aMin = 0.55, aMax = 2.40
    func xA(_ v: Double) -> CGFloat {
        let c = max(aMin, min(aMax, v))
        return apL + CGFloat((log10(c) - log10(aMin)) / (log10(aMax) - log10(aMin))) * (apR - apL)
    }
    for t in [0.6, 0.8, 1.0, 1.25, 1.5, 2.0] {
        let tx = xA(t)
        ctx.saveGState()
        if t == 1.0 { ctx.setStrokeColor(hexColor("#0f172a")); ctx.setLineWidth(1.8); ctx.setLineDash(phase: 0, lengths: [6, 4]) }
        else { ctx.setStrokeColor(hexColor("#e2e8f0")); ctx.setLineWidth(1.0) }
        ctx.move(to: CGPoint(x: tx, y: apTop)); ctx.addLine(to: CGPoint(x: tx, y: apBot)); ctx.strokePath()
        ctx.restoreGState()
        drawText(ctx, t == 1.0 ? "1.0" : String(format: "%g", t), x: tx, y: apBot + 22, size: 12.5, bold: t == 1.0, color: t == 1.0 ? "#0f172a" : "#64748b", align: "center")
    }
    ctx.setStrokeColor(hexColor("#94a3b8")); ctx.setLineWidth(1.2)
    ctx.move(to: CGPoint(x: apL, y: apBot)); ctx.addLine(to: CGPoint(x: apR, y: apBot)); ctx.strokePath()
    drawText(ctx, "In-Window / Out-of-Window Rate Ratio (log scale)", x: (apL + apR)/2, y: apBot + 48, size: 13, bold: true, color: "#334155", align: "center")

    let nukeRows = root["fig5_nuke"] as! [[String: Any]]
    var cy = apTop + 10
    for r in nukeRows {
        if (r["kind"] as! String) == "header" {
            cy += 6
            drawRoundRect(ctx, CGRect(x: ax0 + 14, y: cy - 13, width: aw - 28, height: 24), r: 4, fill: "#e2e8f0", stroke: nil)
            drawText(ctx, r["label"] as! String, x: ax0 + 22, y: cy + 4, size: 11.8, bold: true, color: "#334155")
            cy += 28
        } else {
            let bold = r["bold"] as! Bool, col = r["color"] as! String
            let rr = r["rr"] as! Double, lo = r["lo"] as! Double, hi = r["hi"] as! Double
            let note = r["note"] as! String
            if bold { drawRoundRect(ctx, CGRect(x: ax0 + 14, y: cy - 15, width: aw - 28, height: 30), r: 4, fill: "#ffffff", stroke: "#cbd5e1", lw: 0.9) }
            drawText(ctx, r["label"] as! String, x: ax0 + 22, y: cy + 4, size: 13, bold: bold, color: bold ? "#0f172a" : "#1e293b")
            ctx.setStrokeColor(hexColor(col)); ctx.setLineWidth(bold ? 3.0 : 2.1)
            ctx.move(to: CGPoint(x: xA(lo), y: cy)); ctx.addLine(to: CGPoint(x: xA(hi), y: cy)); ctx.strokePath()
            ctx.move(to: CGPoint(x: xA(lo), y: cy - 5)); ctx.addLine(to: CGPoint(x: xA(lo), y: cy + 5)); ctx.strokePath()
            ctx.move(to: CGPoint(x: xA(hi), y: cy - 5)); ctx.addLine(to: CGPoint(x: xA(hi), y: cy + 5)); ctx.strokePath()
            ctx.setFillColor(hexColor(col))
            let rad: CGFloat = bold ? 5.8 : 4.6
            ctx.fillEllipse(in: CGRect(x: xA(rr) - rad, y: cy - rad, width: rad*2, height: rad*2))
            let txt = String(format: "%.2f [%.2f, %.2f]%@", rr, lo, hi, note.isEmpty ? "" : " · " + note)
            drawText(ctx, txt, x: apR + 12, y: cy + 4, size: 11.8, bold: bold, color: bold ? col : "#334155")
            cy += 42
        }
    }

    // --- RIGHT PANEL B: Shadow ---
    let bx0: CGFloat = 972, by0: CGFloat = 104, bw: CGFloat = 892, bh: CGFloat = 892
    drawRoundRect(ctx, CGRect(x: bx0, y: by0, width: bw, height: bh), r: 10, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.4)
    drawText(ctx, "B. J2000 Exposure-Integrated Earth's Shadow (107,875)", x: bx0 + 20, y: by0 + 32, size: 17.5, bold: true)

    let bpL = bx0 + 306, bpR = bx0 + 634, bpTop = by0 + 68, bpBot = by0 + bh - 74
    let bMin = 0.08, bMax = 4.20
    func xB(_ v: Double) -> CGFloat {
        let c = max(bMin, min(bMax, v))
        return bpL + CGFloat((log10(c) - log10(bMin)) / (log10(bMax) - log10(bMin))) * (bpR - bpL)
    }

    // Placebo CV band from summary.json!
    let pcv = root["placebo_cv"] as! [String: Any]
    let p95 = pcv["p95_band"] as! [Double]
    ctx.setFillColor(hexColor("#dcfce7", alpha: 0.72))
    ctx.fill(CGRect(x: xB(p95[0]), y: bpTop, width: xB(p95[1]) - xB(p95[0]), height: bpBot - bpTop))
    drawText(ctx, String(format: "1,000-draw placebo CV 95%% (%.2f–%.2f)", p95[0], p95[1]),
             x: (xB(p95[0]) + xB(p95[1]))/2, y: bpTop - 8, size: 11.2, bold: true, color: "#15803d", align: "center")

    for t in [0.1, 0.25, 0.5, 1.0, 2.0, 4.0] {
        let tx = xB(t)
        ctx.saveGState()
        if t == 1.0 { ctx.setStrokeColor(hexColor("#0f172a")); ctx.setLineWidth(1.8); ctx.setLineDash(phase: 0, lengths: [6, 4]) }
        else { ctx.setStrokeColor(hexColor("#e2e8f0")); ctx.setLineWidth(1.0) }
        ctx.move(to: CGPoint(x: tx, y: bpTop)); ctx.addLine(to: CGPoint(x: tx, y: bpBot)); ctx.strokePath()
        ctx.restoreGState()
        drawText(ctx, t == 1.0 ? "1.0" : String(format: "%g", t), x: tx, y: bpBot + 22, size: 12.5, bold: t == 1.0, color: t == 1.0 ? "#0f172a" : "#64748b", align: "center")
    }
    ctx.setStrokeColor(hexColor("#94a3b8")); ctx.setLineWidth(1.2)
    ctx.move(to: CGPoint(x: bpL, y: bpBot)); ctx.addLine(to: CGPoint(x: bpR, y: bpBot)); ctx.strokePath()
    drawText(ctx, "Observed / Expected Obscured Ratio (log scale)", x: (bpL + bpR)/2, y: bpBot + 48, size: 13, bold: true, color: "#334155", align: "center")

    let shRows = root["fig5_shadow"] as! [[String: Any]]
    var sy = bpTop + 10
    for r in shRows {
        if (r["kind"] as! String) == "header" {
            sy += 6
            drawRoundRect(ctx, CGRect(x: bx0 + 14, y: sy - 13, width: bw - 28, height: 24), r: 4, fill: "#e2e8f0", stroke: nil)
            drawText(ctx, r["label"] as! String, x: bx0 + 22, y: sy + 4, size: 11.8, bold: true, color: "#334155")
            sy += 28
        } else {
            let bold = r["bold"] as! Bool, col = r["color"] as! String
            let rr = r["rr"] as! Double, lo = r["lo"] as! Double, hi = r["hi"] as! Double
            let note = r["note"] as! String
            if bold { drawRoundRect(ctx, CGRect(x: bx0 + 14, y: sy - 15, width: bw - 28, height: 30), r: 4, fill: "#ffffff", stroke: "#cbd5e1", lw: 0.9) }
            drawText(ctx, r["label"] as! String, x: bx0 + 22, y: sy + 4, size: 13, bold: bold, color: bold ? "#0f172a" : "#1e293b")
            let xlo = xB(lo), xhi = xB(hi)
            ctx.setStrokeColor(hexColor(col)); ctx.setLineWidth(bold ? 3.0 : 2.1)
            ctx.move(to: CGPoint(x: xlo, y: sy)); ctx.addLine(to: CGPoint(x: xhi, y: sy)); ctx.strokePath()
            if lo >= bMin { ctx.move(to: CGPoint(x: xlo, y: sy - 5)); ctx.addLine(to: CGPoint(x: xlo, y: sy + 5)); ctx.strokePath() }
            else { ctx.move(to: CGPoint(x: xlo + 7, y: sy - 4)); ctx.addLine(to: CGPoint(x: xlo, y: sy)); ctx.addLine(to: CGPoint(x: xlo + 7, y: sy + 4)); ctx.strokePath() }
            ctx.move(to: CGPoint(x: xhi, y: sy - 5)); ctx.addLine(to: CGPoint(x: xhi, y: sy + 5)); ctx.strokePath()
            ctx.setFillColor(hexColor(col))
            let rad: CGFloat = bold ? 5.8 : 4.6
            ctx.fillEllipse(in: CGRect(x: xB(rr) - rad, y: sy - rad, width: rad*2, height: rad*2))
            let txt = String(format: "%.2f [%.2f, %.2f]%@", rr, lo, hi, note.isEmpty ? "" : " · " + note)
            drawText(ctx, txt, x: bpR + 12, y: sy + 4, size: 11.8, bold: bold, color: bold ? col : "#334155")
            sy += 44
        }
    }

    // Bottom takeaway banner
    let taur = root["taurus"] as! [String: Any]
    drawRoundRect(ctx, CGRect(x: 56, y: 1008, width: 1808, height: 64), r: 8, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.2)
    let tLine = String(format: "Physical Mechanism of Pooled Shadow Deficit: XE472 (N=13) & XE532 (N=12) sit in dusty Taurus–Perseus where %d unshadowed neighbor plates (<9°) have median N = %.0f (vs. survey median %d).",
                       taur["unshadowed_neighbors_within_9deg_count"] as! Int, taur["neighbors_median_n"] as! Double, taur["survey_median_n"] as! Int)
    drawText(ctx, tLine, x: 72, y: 1034, size: 13.4, bold: true, color: "#0f172a")
    drawText(ctx, "Both Palomar signals are concentrated in sparse plate/month strata: every NB2 nuclear model crosses 1.0 (0.93–1.14), and within-plate density-matched shadow is 0.95 [0.86, 1.71] inside the placebo CV band.",
             x: 72, y: 1058, size: 13.1, color: "#475569")
    savePNG(ctx, figDir + "/fig5_palomar_v2_ratios.png")
}

// =========================================================================
// FIGURE 6 (v2): Header-Verified Archived DSS POSS-I Red vs Blue Cutouts
// =========================================================================
do {
    let W = 1920, H = 900
    let ctx = makeCtx(W, H)
    drawText(ctx, "Figure 6. Corrected Audit of Archived STScI DSS POSS-I Red (E) vs. Blue (O) Cutouts",
             x: 56, y: 50, size: 25, bold: true)
    drawText(ctx, "FITS-header-verified plate IDs, STScI decimal-hour DATE-OBS strings (e.g., 06:67 = 06:40 UT), and J2000 exposure-integrated solar-disc obscuration.",
             x: 56, y: 79, size: 15, color: "#475569")

    let cards = root["fig6_cards"] as! [[String: Any]]
    for (i, c) in cards.enumerated() {
        let colIdx = i % 2, rowIdx = i / 2
        let x0: CGFloat = 56 + CGFloat(colIdx) * 920
        let y0: CGFloat = 112 + CGFloat(rowIdx) * 356
        let cw: CGFloat = 888, ch: CGFloat = 332
        let accent = c["accent"] as! String
        drawRoundRect(ctx, CGRect(x: x0, y: y0, width: cw, height: ch), r: 10, fill: i == 1 ? "#fef2f2" : "#f8fafc", stroke: i == 1 ? "#fca5a5" : "#cbd5e1", lw: 1.5)

        drawText(ctx, c["heading"] as! String, x: x0 + 22, y: y0 + 34, size: 18, bold: true, color: "#0f172a")
        drawRoundRect(ctx, CGRect(x: x0 + cw - 332, y: y0 + 12, width: 310, height: 30), r: 6, fill: accent, stroke: nil)
        drawText(ctx, c["badge"] as! String, x: x0 + cw - 177, y: y0 + 32, size: 12.5, bold: true, color: "#ffffff", align: "center")

        let sz: CGFloat = 200
        let rRect = CGRect(x: x0 + 24, y: y0 + 58, width: sz, height: sz)
        let bRect = CGRect(x: x0 + 244, y: y0 + 58, width: sz, height: sz)
        drawCroppedImage(ctx, loadImg(c["png_r"] as! String), in: rRect, crisp: true)
        drawCroppedImage(ctx, loadImg(c["png_b"] as! String), in: bRect, crisp: true)
        drawReticle(ctx, rRect, color: accent)
        drawReticle(ctx, bRect, color: accent)

        drawText(ctx, "POSS-I Red (103a-E)", x: rRect.midX, y: y0 + 278, size: 13.5, bold: true, color: "#b91c1c", align: "center")
        drawText(ctx, "POSS-I Blue (103a-O)", x: bRect.midX, y: y0 + 278, size: 13.5, bold: true, color: "#1d4ed8", align: "center")

        let tx = x0 + 462
        drawText(ctx, "FITS Header & Geometry", x: tx, y: y0 + 82, size: 15, bold: true, color: "#0f172a")
        drawText(ctx, c["meta1"] as! String, x: tx, y: y0 + 108, size: 12.8, bold: true, color: "#1e293b")
        drawText(ctx, c["meta2"] as! String, x: tx, y: y0 + 130, size: 12.6, color: "#334155")
        drawText(ctx, c["meta3"] as! String, x: tx, y: y0 + 152, size: 12.4, color: "#334155")
        if i == 1 {
            drawText(ctx, "v1.0.2 Correction:", x: tx, y: y0 + 186, size: 13.5, bold: true, color: "#b91c1c")
            drawText(ctx, "03_fetch_palomar_cutouts.py queried near", x: tx, y: y0 + 208, size: 12.6, color: "#7f1d1d")
            drawText(ctx, "(49.95°, +12.44°), the center of shadowed", x: tx, y: y0 + 228, size: 12.6, color: "#7f1d1d")
            drawText(ctx, "plate 08RS/XE472 (98.5% obscured),", x: tx, y: y0 + 248, size: 12.6, color: "#7f1d1d")
            drawText(ctx, "not a sunlit control plate.", x: tx, y: y0 + 268, size: 12.6, bold: true, color: "#7f1d1d")
        } else {
            drawText(ctx, "Red-only point-like source absent from", x: tx, y: y0 + 190, size: 12.8, color: "#475569")
            drawText(ctx, "near-simultaneous POSS-I Blue (O) scan.", x: tx, y: y0 + 212, size: 12.8, color: "#475569")
            drawText(ctx, "2.5' × 2.5' DSS cutout (center 61×61 px).", x: tx, y: y0 + 242, size: 12.4, color: "#64748b")
        }
    }

    drawText(ctx, "All 6 archived DSS red cutouts (SH_08L9_1..3 & SU_SetR_1..3) are verified in data/palomar/v2/cutouts.csv; v1 Figure 5 is preserved in figures/legacy-v1/.",
             x: 56, y: 862, size: 13.8, bold: true, color: "#334155")
    savePNG(ctx, figDir + "/fig6_palomar_red_cutouts_v2.png")
}

print("V2_FIGURES_RENDERED_OK")
'''


def main():
    p_path = build_payload()
    swift_path = os.path.join(tempfile.gettempdir(), "render_v2_figs.swift")
    with open(swift_path, "w") as f:
        f.write(SWIFT_CODE)
    env = dict(os.environ)
    env["CLANG_MODULE_CACHE_PATH"] = "/tmp/mc"
    out = subprocess.check_output(["swift", "-module-cache-path", "/tmp/mc", swift_path, p_path, FIG_DIR], env=env, text=True)
    print(out.strip())
    for fn in ("fig2_harvard_v2.png", "fig4_heidelberg_v2.png", "fig5_palomar_v2_ratios.png", "fig6_palomar_red_cutouts_v2.png"):
        fp = os.path.join(FIG_DIR, fn)
        print(f"  Generated {fn} ({os.path.getsize(fp) // 1024} KB)")


if __name__ == "__main__":
    main()
