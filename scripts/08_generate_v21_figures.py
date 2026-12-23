#!/usr/bin/env python3
"""
08_generate_v21_figures.py
Generates two zero-dependency 1920px publication PNG figures (macOS Swift CoreGraphics/CoreText)
directly from archived v2.1 JSON/CSV outputs:
  1. figures/fig7_v21_beatriz_diagnostics.png  - 4-panel v2.1 diagnostic synthesis:
       (A) Palomar shadow tests with zero plates removed (NB2 covariates, unattenuated MLE, RA 100-250)
       (B) Palomar full ML score decile profile (D0 -> D9) & plate_quality decomposition
       (C) Relative-FWHM-stratified shadow ratios across Palomar, Harvard & Heidelberg
       (D) Star-free Monte Carlo random-point baselines & Heidelberg FWHM sensitivity ladder
  2. figures/fig8_hdap_all24_stamps.png        - Complete visual contact sheet of raw Tube A & Tube B
       61x61 px FITS cutouts for ALL 24 unexplained Heidelberg twin matches (original FWHM >= 0.38x).
"""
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


def stamp_grid_to_png(grid, path, asinh_k=3.2):
    h, w = len(grid), len(grid[0])
    flat = [v for row in grid for v in row]
    sv = sorted(flat)
    med = sv[len(sv) // 2]
    mad = sorted(abs(v - med) for v in flat)[len(flat) // 2]
    sig = max(1.4826 * mad, 1.0)
    lo = med - 1.5 * sig
    scale = asinh_k * sig
    hi_a = math.asinh((11.0 * sig) / scale)
    pix = bytearray(w * h)
    idx = 0
    for row in reversed(grid):
        for v in row:
            t = (v - lo) / scale
            norm = 0.0 if t <= 0 else min(1.0, math.asinh(t) / hi_a)
            pix[idx] = int(round(246.0 - 236.0 * norm))
            idx += 1
    write_png_gray(path, w, h, bytes(pix))


def build_payload():
    tmp = tempfile.mkdtemp(prefix="v21_figs_")
    pal = json.load(open(os.path.join(DATA_DIR, "palomar", "v2", "v21_beatriz_tests.json")))
    arc = json.load(open(os.path.join(DATA_DIR, "v2", "v21_archives_beatriz_audit.json")))
    stamps = json.load(open(os.path.join(DATA_DIR, "hdap", "hdap_all24_stamps.json")))

    stamp_cards = []
    for s in stamps:
        pa = os.path.join(tmp, f"s{s['id']}_a.png")
        pb = os.path.join(tmp, f"s{s['id']}_b.png")
        stamp_grid_to_png(s["stamp_a"], pa)
        stamp_grid_to_png(s["stamp_b"], pb)
        stamp_cards.append({
            "id": s["id"],
            "side": s["side"],
            "tier": s["tier"],
            "key": s["key"],
            "min_rel_fwhm": s["min_rel_fwhm"],
            "sep_ab": s["sep_ab"],
            "snr_a": s["snr_a"],
            "snr_b": s["snr_b"],
            "r_ab": s["stamp_corr_ab"],
            "flags": s["forensic_flags"],
            "png_a": pa,
            "png_b": pb,
        })

    # Panel A: Palomar no-removal tests
    p1 = pal["point1_all635_nb2_no_removal"]
    p2 = pal["point2_unattenuated_within_mle"]
    p3 = pal["point3_v25_footprint_RA100_250_Decgt3"]
    panel_a = [
        {"label": "All 635 Pooled (0 plates dropped)", "rr": p3["all_sky_635"]["pooled"]["ratio"],
         "lo": p3["all_sky_635"]["pooled"]["ci95_night_boot"][0], "hi": p3["all_sky_635"]["pooled"]["ci95_night_boot"][1],
         "color": "#64748b", "note": "8 shadow plates"},
        {"label": "All 635 NB2 + Dust, Depth, FWHM, Sky", "rr": p1["all_plates_dust_comp_sky"]["irr_full_shadow"],
         "lo": p1["all_plates_dust_comp_sky"]["ci95"][0], "hi": p1["all_plates_dust_comp_sky"]["ci95"][1],
         "color": "#0b6e4f", "bold": True, "note": "p = 0.97 (0 dropped)"},
        {"label": "6 Partial Plates: Unattenuated MLE (Raw)", "rr": p2["resolved_6_raw_controls"]["rho_mle_unattenuated"],
         "lo": p2["resolved_6_raw_controls"]["ci95_profile_likelihood"][0], "hi": p2["resolved_6_raw_controls"]["ci95_profile_likelihood"][1],
         "color": "#2563eb", "note": "Profile CI (raw ctrl)"},
        {"label": "6 Partial Plates: Unattenuated MLE (Emp.)", "rr": p2["resolved_6_central_empirical_density"]["rho_mle_unattenuated"],
         "lo": p2["resolved_6_central_empirical_density"]["ci95_profile_likelihood"][0], "hi": p2["resolved_6_central_empirical_density"]["ci95_profile_likelihood"][1],
         "color": "#0f172a", "bold": True, "note": "Boot [0.70, 2.06]"},
        {"label": "5 Partial (No XE415): Unattenuated MLE", "rr": p2["resolved_5_no_XE415_empirical_density"]["rho_mle_unattenuated"],
         "lo": p2["resolved_5_no_XE415_empirical_density"]["ci95_profile_likelihood"][0], "hi": p2["resolved_5_no_XE415_empirical_density"]["ci95_profile_likelihood"][1],
         "color": "#0d9488", "note": "Centered on 1.0"},
        {"label": "RA 100-250, Dec > 3 Pooled (2 sh. pl.)", "rr": p3["v25_plate_center_level"]["pooled"]["ratio"],
         "lo": p3["v25_plate_center_level"]["pooled"]["ci95_night_boot"][0], "hi": p3["v25_plate_center_level"]["pooled"]["ci95_night_boot"][1],
         "color": "#d97706", "note": "2-pl perm p = 0.071"},
        {"label": "RA 100-250: XE369 Within-Plate MLE", "rr": p3["v25_plate_center_level"]["within_unattenuated_mle"]["rho_mle_unattenuated"],
         "lo": p3["v25_plate_center_level"]["within_unattenuated_mle"]["ci95_profile_likelihood"][0],
         "hi": p3["v25_plate_center_level"]["within_unattenuated_mle"]["ci95_profile_likelihood"][1],
         "color": "#1d4ed8", "note": "Emp. density: 0.85"},
        {"label": "D9 on plate_quality == GOOD Only (595)", "rr": p3["d9_good_quality_plates_only"]["pooled"]["ratio"],
         "lo": p3["d9_good_quality_plates_only"]["pooled"]["ci95_night_boot"][0], "hi": p3["d9_good_quality_plates_only"]["pooled"]["ci95_night_boot"][1],
         "color": "#7c3aed", "note": "Emp. MLE: 0.74"},
    ]

    # Panel B: Full ML decile curve D0 -> D9
    dec_all = [
        {"d": r["decile"], "rr": r["ratio"], "lo": r["ci95_night_boot"][0], "hi": r["ci95_night_boot"][1], "fano": r["plate_fano"]}
        for r in pal["point7_ml_decile_audit"]["deciles_all_sky"]
    ]

    # Panel C: Relative-FWHM stratification across all 3 archives
    pal_fw = [
        {"bin": b, "rr": r["all_sky"]["ratio"], "lo": r["all_sky"]["ci95_night_boot"][0], "hi": r["all_sky"]["ci95_night_boot"][1]}
        for b, r in zip(["<1.0x", "1.0-1.35", "1.35-1.75", "1.75-2.25", ">=2.25x"], pal["point6_palomar_rel_fwhm_strata"]["relative_to_hill_gaia_stellar_fwhm"])
    ]
    pal_fw_mle = [
        {"bin": b, "rr": pal["point6_palomar_rel_fwhm_strata"]["empirical_density_within_mle_by_rel_star"][k]["rho_mle_unattenuated"],
         "lo": pal["point6_palomar_rel_fwhm_strata"]["empirical_density_within_mle_by_rel_star"][k]["ci95_profile_likelihood"][0],
         "hi": pal["point6_palomar_rel_fwhm_strata"]["empirical_density_within_mle_by_rel_star"][k]["ci95_profile_likelihood"][1]}
        for b, k in zip(["<1.0x", "1.0-1.35", "1.35-1.75", "1.75-2.25", ">=2.25x"],
                        ["sub_stellar_lt_1p00", "narrow_1p00_1p35", "typical_1p35_1p75", "broad_1p75_2p25", "very_broad_ge_2p25"])
    ]
    harv_fw = [
        {"bin": b, "rr": r["ratio"], "lo": r["ci95"][0], "hi": r["ci95"][1], "n": r["shadow"] + r["sunlit"]}
        for b, r in zip(["<0.50x", "0.50-0.70", "0.70-0.90", "0.90-1.15", "1.15-1.50"], arc["harvard_dasch_dr7"]["point6_fwhm_strata_raw_all_unmatched"][:5])
    ]
    hdap_fw = [
        {"bin": b, "rr": r["ratio"], "lo": r["ci95"][0], "hi": r["ci95"][1]}
        for b, r in zip(["<0.38x", "0.38-0.60", "0.60-0.85", "0.85-1.15", "1.15-2.30"], arc["heidelberg_hdap"]["point6_single_plate_fwhm_strata"])
    ]

    # Panel D: Star-free MC baselines & Heidelberg original 0.38x + leave-out B4447a/b
    hm = arc["harvard_dasch_dr7"]["point5_starfree_mc_baseline"]
    dm = arc["heidelberg_hdap"]["point5_starfree_mc_baseline"]
    lb = arc["heidelberg_hdap"]["point4_leave_out_B4447a_B4448b"]
    lad = arc["heidelberg_hdap"]["point4_fwhm_sensitivity_ladder"]
    panel_d = [
        {"label": "Harvard DASCH: Star-Free MC (0 ATLAS)", "rr": hm["exposure_weighted_mc"]["ratio"],
         "lo": hm["exposure_weighted_mc"]["ci95_pair_boot"][0], "hi": hm["exposure_weighted_mc"]["ci95_pair_boot"][1],
         "color": "#0b6e4f", "bold": True, "note": "482 plates x 500 pts"},
        {"label": "Heidelberg Single-Plate: Star-Free MC", "rr": dm["single_plate_snr45"]["ratio_obs_over_exp_mc"],
         "lo": dm["single_plate_snr45"]["ci95_pair_boot"][0], "hi": dm["single_plate_snr45"]["ci95_pair_boot"][1],
         "color": "#0d9488", "bold": True, "note": "200 plates, 0 Gaia"},
        {"label": "Heidelberg Tier A All (0.38x): Star-Free MC", "rr": dm["tierA_all"]["ratio_obs_over_exp_mc"],
         "lo": dm["tierA_all"]["ci95_pair_boot"][0], "hi": dm["tierA_all"]["ci95_pair_boot"][1],
         "color": "#1d4ed8", "note": "12 vs 15 (bg 8.3/12.3)"},
        {"label": "Heidelberg Tier B Unex (0.38x): Star-Free MC", "rr": dm["tierB_unexplained"]["ratio_obs_over_exp_mc"],
         "lo": dm["tierB_unexplained"]["ci95_pair_boot"][0], "hi": dm["tierB_unexplained"]["ci95_pair_boot"][1],
         "color": "#2563eb", "note": "10 vs 13 (orig cut)"},
        {"label": "HDAP Ladder >=0.30x Tier A (All Twins)", "rr": lad[0]["tierA_all"]["ratio"],
         "lo": lad[0]["tierA_all"]["ci95"][0], "hi": lad[0]["tierA_all"]["ci95"][1],
         "color": "#64748b", "note": "23 vs 28 (bg 22/27)"},
        {"label": "HDAP Primary >=0.38x Tier A (Unexplained)", "rr": lad[1]["tierA_unexplained"]["ratio"],
         "lo": lad[1]["tierA_unexplained"]["ci95"][0], "hi": lad[1]["tierA_unexplained"]["ci95"][1],
         "color": "#b45309", "bold": True, "note": "4 vs 8 (p = 0.33)"},
        {"label": "HDAP >=0.38x Tier A Unex (No B4447a/b)", "rr": lb["tierA_unexplained_49pairs"]["ratio"],
         "lo": lb["tierA_unexplained_49pairs"]["ci95"][0], "hi": lb["tierA_unexplained_49pairs"]["ci95"][1],
         "color": "#0f172a", "bold": True, "note": "4 vs 4 (p = 0.66)"},
        {"label": "HDAP >=0.38x Tier B Unex (No B4447a/b)", "rr": lb["tierB_unexplained_49pairs"]["ratio"],
         "lo": lb["tierB_unexplained_49pairs"]["ci95"][0], "hi": lb["tierB_unexplained_49pairs"]["ci95"][1],
         "color": "#475569", "note": "10 vs 5 (p = 0.94)"},
    ]

    payload = {
        "panel_a": panel_a,
        "dec_all": dec_all,
        "pal_fw": pal_fw,
        "pal_fw_mle": pal_fw_mle,
        "harv_fw": harv_fw,
        "hdap_fw": hdap_fw,
        "panel_d": panel_d,
        "stamp_cards": stamp_cards,
    }
    p_path = os.path.join(tmp, "v21_payload.json")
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
    return CGColor(colorSpace: CGColorSpaceCreateDeviceRGB(), components: [
        CGFloat((rgb >> 16) & 0xFF) / 255.0,
        CGFloat((rgb >> 8) & 0xFF) / 255.0,
        CGFloat(rgb & 0xFF) / 255.0,
        alpha,
    ])!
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
    let font = CTFontCreateWithName((bold ? "HelveticaNeue-Bold" : "HelveticaNeue") as CFString, size, nil)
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

func drawCroppedImage(_ ctx: CGContext, _ img: CGImage, in rect: CGRect, border: String = "#64748b", lw: CGFloat = 1.4) {
    ctx.saveGState()
    ctx.interpolationQuality = .none
    ctx.translateBy(x: rect.minX, y: rect.maxY)
    ctx.scaleBy(x: 1, y: -1)
    ctx.draw(img, in: CGRect(x: 0, y: 0, width: rect.width, height: rect.height))
    ctx.restoreGState()
    ctx.setStrokeColor(hexColor(border)); ctx.setLineWidth(lw); ctx.stroke(rect)
}

func drawReticle(_ ctx: CGContext, _ rect: CGRect, color: String = "#ef4444") {
    let cx = rect.midX, cy = rect.midY
    ctx.setStrokeColor(hexColor(color, alpha: 0.78)); ctx.setLineWidth(1.4)
    ctx.move(to: CGPoint(x: cx - 14, y: cy)); ctx.addLine(to: CGPoint(x: cx - 5, y: cy))
    ctx.move(to: CGPoint(x: cx + 5, y: cy)); ctx.addLine(to: CGPoint(x: cx + 14, y: cy))
    ctx.move(to: CGPoint(x: cx, y: cy - 14)); ctx.addLine(to: CGPoint(x: cx, y: cy - 5))
    ctx.move(to: CGPoint(x: cx, y: cy + 5)); ctx.addLine(to: CGPoint(x: cx, y: cy + 14))
    ctx.strokePath()
}

// =========================================================================
// FIGURE 7 (v2.1): 4-Panel Diagnostic Synthesis Addressing Peer Review
// =========================================================================
do {
    let W = 1920, H = 1220
    let ctx = makeCtx(W, H)
    drawText(ctx, "Figure 7. v2.1 Follow-Up Diagnostics Across All Three Archives (Zero Plate Removals, Unattenuated MLE, ML Deciles, FWHM & Star-Free MC)",
             x: 48, y: 42, size: 21.5, bold: true)
    drawText(ctx, "Direct empirical tests of covariate adjustment, unattenuated conditional-Poisson within-plate MLE, RA 100-250 deg footprint, D0-D9 ML deciles, relative PSF width, and random-point Monte Carlo baselines.",
             x: 48, y: 69, size: 13.8, color: "#475569")

    // Helper for horizontal forest panels (Panel A & Panel D)
    func drawForestPanel(box: CGRect, title: String, subtitle: String, rows: [[String: Any]], minV: Double, maxV: Double, ticks: [Double]) {
        drawRoundRect(ctx, box, r: 10, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.2)
        drawText(ctx, title, x: box.minX + 18, y: box.minY + 28, size: 16, bold: true, color: "#0f172a")
        drawText(ctx, subtitle, x: box.minX + 18, y: box.minY + 48, size: 12, color: "#475569")

        let pL = box.minX + 340, pR = box.maxX - 185, pT = box.minY + 72, pB = box.maxY - 56
        func xLog(_ v: Double) -> CGFloat {
            let c = max(minV, min(maxV, v))
            return pL + CGFloat((log10(c) - log10(minV)) / (log10(maxV) - log10(minV))) * (pR - pL)
        }
        // PASP 0.32-0.35 reference band
        ctx.setFillColor(hexColor("#fee2e2", alpha: 0.7))
        ctx.fill(CGRect(x: xLog(0.32), y: pT, width: xLog(0.35) - xLog(0.32), height: pB - pT))
        drawText(ctx, "0.35x", x: xLog(0.335), y: pT - 5, size: 10, bold: true, color: "#b91c1c", align: "center")

        for t in ticks {
            let tx = xLog(t)
            ctx.saveGState()
            if t == 1.0 {
                ctx.setStrokeColor(hexColor("#0f172a")); ctx.setLineWidth(1.8); ctx.setLineDash(phase: 0, lengths: [5, 3])
            } else {
                ctx.setStrokeColor(hexColor("#e2e8f0")); ctx.setLineWidth(1.0)
            }
            ctx.move(to: CGPoint(x: tx, y: pT)); ctx.addLine(to: CGPoint(x: tx, y: pB)); ctx.strokePath()
            ctx.restoreGState()
            drawText(ctx, t == 1.0 ? "1.0" : String(format: "%g", t), x: tx, y: pB + 18, size: 11.5, bold: t == 1.0, color: t == 1.0 ? "#0f172a" : "#64748b", align: "center")
        }
        ctx.setStrokeColor(hexColor("#94a3b8")); ctx.setLineWidth(1.1)
        ctx.move(to: CGPoint(x: pL, y: pB)); ctx.addLine(to: CGPoint(x: pR, y: pB)); ctx.strokePath()
        drawText(ctx, "Shadow / Sunlit Rate Ratio (log scale)", x: (pL + pR)/2, y: pB + 38, size: 12, bold: true, color: "#334155", align: "center")

        let step = (pB - pT) / CGFloat(rows.count)
        for (i, r) in rows.enumerated() {
            let y = pT + (CGFloat(i) + 0.5) * step
            if i % 2 == 0 {
                ctx.setFillColor(hexColor("#ffffff", alpha: 0.7))
                ctx.fill(CGRect(x: box.minX + 8, y: y - step/2 + 1, width: box.width - 16, height: step - 2))
            }
            let lbl = r["label"] as! String
            let rr = r["rr"] as! Double
            let lo = r["lo"] as! Double
            let hi = r["hi"] as! Double
            let col = r["color"] as! String
            let isBold = (r["bold"] as? Bool) ?? false
            let note = (r["note"] as? String) ?? ""

            drawText(ctx, lbl, x: pL - 10, y: y + 4, size: 11.8, bold: isBold, color: "#0f172a", align: "right")
            let xlo = xLog(max(minV, lo)), xhi = xLog(min(maxV, hi)), xr = xLog(rr)
            ctx.setStrokeColor(hexColor(col)); ctx.setLineWidth(isBold ? 2.8 : 2.0)
            ctx.move(to: CGPoint(x: xlo, y: y)); ctx.addLine(to: CGPoint(x: xhi, y: y)); ctx.strokePath()
            // end caps
            ctx.move(to: CGPoint(x: xlo, y: y - 4)); ctx.addLine(to: CGPoint(x: xlo, y: y + 4))
            ctx.move(to: CGPoint(x: xhi, y: y - 4)); ctx.addLine(to: CGPoint(x: xhi, y: y + 4)); ctx.strokePath()
            // point
            let rad: CGFloat = isBold ? 5.5 : 4.5
            ctx.setFillColor(hexColor(col))
            ctx.fillEllipse(in: CGRect(x: xr - rad, y: y - rad, width: rad*2, height: rad*2))
            drawText(ctx, String(format: "%.2f", rr), x: pR + 10, y: y + 4, size: 12, bold: true, color: col)
            drawText(ctx, note, x: pR + 50, y: y + 4, size: 10.8, color: "#475569")
        }
    }

    // Panel A (Top-Left)
    drawForestPanel(
        box: CGRect(x: 44, y: 92, width: 904, height: 530),
        title: "A. Palomar Shadow Tests Without Dropping Any Plates (Points 1-3)",
        subtitle: "All-635 NB2 dust/depth adjustment = 1.03 (p = 0.97); unattenuated partial-plate MLE = 0.97; RA 100-250 has only 2 shadowed plates.",
        rows: root["panel_a"] as! [[String: Any]],
        minV: 0.12, maxV: 4.0, ticks: [0.2, 0.35, 0.5, 1.0, 2.0, 3.5]
    )

    // Panel B (Top-Right): ML Score Decile Profile D0 -> D9
    do {
        let box = CGRect(x: 972, y: 92, width: 904, height: 530)
        drawRoundRect(ctx, box, r: 10, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.2)
        drawText(ctx, "B. Palomar Shadow Ratio Across All 10 ML Score Deciles D0-D9 (Point 7)",
                 x: box.minX + 18, y: box.minY + 28, size: 16, bold: true)
        drawText(ctx, "Non-monotonic across deciles (D6 = 0.26, D7 = 0.65, D8 = 0.73, D9 = 0.38); D9 driven by 40 MODERATE-quality plates (103/pl vs 11/pl).",
                 x: box.minX + 18, y: box.minY + 48, size: 11.8, color: "#475569")

        let pL = box.minX + 68, pR = box.maxX - 30, pT = box.minY + 86, pB = box.maxY - 118
        let yMax: Double = 2.0
        func yPos(_ v: Double) -> CGFloat { return pB - CGFloat(max(0.0, min(yMax, v)) / yMax) * (pB - pT) }

        // Null line 1.0 & grid
        for g in [0.0, 0.35, 0.5, 1.0, 1.5, 2.0] {
            let gy = yPos(g)
            ctx.saveGState()
            if g == 1.0 { ctx.setStrokeColor(hexColor("#0f172a")); ctx.setLineWidth(1.8); ctx.setLineDash(phase: 0, lengths: [6, 4]) }
            else if g == 0.35 { ctx.setStrokeColor(hexColor("#dc2626", alpha: 0.6)); ctx.setLineWidth(1.3); ctx.setLineDash(phase: 0, lengths: [3, 3]) }
            else { ctx.setStrokeColor(hexColor("#e2e8f0")); ctx.setLineWidth(1.0) }
            ctx.move(to: CGPoint(x: pL, y: gy)); ctx.addLine(to: CGPoint(x: pR, y: gy)); ctx.strokePath()
            ctx.restoreGState()
            drawText(ctx, String(format: "%.2f", g), x: pL - 8, y: gy + 4, size: 11.5, bold: g == 1.0, color: g == 0.35 ? "#b91c1c" : "#475569", align: "right")
        }
        ctx.setStrokeColor(hexColor("#94a3b8")); ctx.setLineWidth(1.1)
        ctx.move(to: CGPoint(x: pL, y: pT)); ctx.addLine(to: CGPoint(x: pL, y: pB)); ctx.addLine(to: CGPoint(x: pR, y: pB)); ctx.strokePath()

        let decs = root["dec_all"] as! [[String: Any]]
        let dx = (pR - pL) / CGFloat(decs.count)
        // Connecting line
        ctx.setStrokeColor(hexColor("#94a3b8")); ctx.setLineWidth(1.6)
        for (i, d) in decs.enumerated() {
            let x = pL + (CGFloat(i) + 0.5) * dx
            let y = yPos(d["rr"] as! Double)
            if i == 0 { ctx.move(to: CGPoint(x: x, y: y)) } else { ctx.addLine(to: CGPoint(x: x, y: y)) }
        }
        ctx.strokePath()

        for (i, d) in decs.enumerated() {
            let x = pL + (CGFloat(i) + 0.5) * dx
            let rr = d["rr"] as! Double, lo = d["lo"] as! Double, hi = d["hi"] as! Double
            let fano = d["fano"] as! Double
            let isD9 = (i == 9)
            let col = isD9 ? "#b45309" : (i == 6 ? "#dc2626" : "#2563eb")
            ctx.setStrokeColor(hexColor(col)); ctx.setLineWidth(isD9 ? 2.8 : 2.0)
            ctx.move(to: CGPoint(x: x, y: yPos(lo))); ctx.addLine(to: CGPoint(x: x, y: yPos(hi))); ctx.strokePath()
            ctx.setFillColor(hexColor(col))
            let rad: CGFloat = isD9 ? 6.5 : 5.0
            ctx.fillEllipse(in: CGRect(x: x - rad, y: yPos(rr) - rad, width: rad*2, height: rad*2))
            drawText(ctx, String(format: "%.2f", rr), x: x + 7, y: yPos(rr) + 4, size: 10.5, bold: isD9, color: col, align: "left")
            drawText(ctx, d["d"] as! String, x: x, y: pB + 18, size: 12, bold: isD9, color: isD9 ? "#b45309" : "#0f172a", align: "center")
            drawText(ctx, String(format: "F=%.0f", fano), x: x, y: pB + 34, size: 10, color: fano > 100 ? "#b91c1c" : "#64748b", align: "center")
        }
        // Callout box explaining D9 mechanism
        let cbox = CGRect(x: box.minX + 22, y: box.maxY - 68, width: box.width - 44, height: 54)
        drawRoundRect(ctx, cbox, r: 6, fill: "#fffbeb", stroke: "#f59e0b", lw: 1.1)
        drawText(ctx, "D9 Audit (0.38 [0.003, 0.97], Fano = 172x): 40 MODERATE-quality plates hold 38.2% of D9 (103.1/pl vs 11.2/pl on GOOD plates).",
                 x: cbox.minX + 12, y: cbox.minY + 21, size: 11.8, bold: true, color: "#92400e")
        drawText(ctx, "All 8 shadowed plates are GOOD -> within GOOD plates D9 = 0.58 [0.005, 1.36]; empirical within-plate MLE = 0.74 [0.36, 1.46]; 20k plate-perm p = 0.291.",
                 x: cbox.minX + 12, y: cbox.minY + 40, size: 11.5, color: "#78350f")
    }

    // Panel C (Bottom-Left): Relative-FWHM Stratification Across All 3 Archives
    do {
        let box = CGRect(x: 44, y: 644, width: 904, height: 536)
        drawRoundRect(ctx, box, r: 10, fill: "#f8fafc", stroke: "#cbd5e1", lw: 1.2)
        drawText(ctx, "C. Shadow Ratio vs. Relative PSF Width Across All Three Archives (Point 6)",
                 x: box.minX + 18, y: box.minY + 28, size: 16, bold: true)
        drawText(ctx, "Testing whether narrower (sub-stellar) PSFs show a stronger shadow deficit in Palomar, Harvard DASCH, and Heidelberg HDAP.",
                 x: box.minX + 18, y: box.minY + 48, size: 11.8, color: "#475569")

        // 3 sub-strips inside Panel C (Palomar | Harvard | Heidelberg)
        let subW = (box.width - 56) / 3.0
        let subDefs: [(String, String, [[String: Any]], String, String)] = [
            ("Palomar (All-Sky Pooled)", "vs Hill stellar FWHM (N=107,669)", root["pal_fw"] as! [[String: Any]], "#7c3aed", "Flat 0.64 -> 0.55"),
            ("Harvard DASCH (Raw Unm.)", "Down to <0.50x (N=241 pairs)", root["harv_fw"] as! [[String: Any]], "#0b6e4f", "<0.50x = 0.98 (39/40)"),
            ("Heidelberg HDAP (Single)", "Down to <0.38x (N=50 pairs)", root["hdap_fw"] as! [[String: Any]], "#1d4ed8", "<0.38x = 1.11 (p=0.68)"),
        ]
        for (si, (stitle, ssub, arr, col, footer)) in subDefs.enumerated() {
            let sx = box.minX + 18 + CGFloat(si) * (subW + 10)
            let sb = CGRect(x: sx, y: box.minY + 66, width: subW, height: 390)
            drawRoundRect(ctx, sb, r: 6, fill: "#ffffff", stroke: "#e2e8f0", lw: 1.0)
            drawText(ctx, stitle, x: sb.midX, y: sb.minY + 22, size: 12.8, bold: true, color: col, align: "center")
            drawText(ctx, ssub, x: sb.midX, y: sb.minY + 38, size: 10.5, color: "#64748b", align: "center")

            let pL = sb.minX + 38, pR = sb.maxX - 12, pT = sb.minY + 56, pB = sb.maxY - 62
            let yMax = 2.2
            func yP(_ v: Double) -> CGFloat { return pB - CGFloat(max(0.0, min(yMax, v)) / yMax) * (pB - pT) }
            for g in [0.0, 0.5, 1.0, 1.5, 2.0] {
                let gy = yP(g)
                ctx.saveGState()
                if g == 1.0 { ctx.setStrokeColor(hexColor("#0f172a")); ctx.setLineWidth(1.5); ctx.setLineDash(phase: 0, lengths: [4, 3]) }
                else { ctx.setStrokeColor(hexColor("#f1f5f9")); ctx.setLineWidth(1.0) }
                ctx.move(to: CGPoint(x: pL, y: gy)); ctx.addLine(to: CGPoint(x: pR, y: gy)); ctx.strokePath()
                ctx.restoreGState()
                drawText(ctx, String(format: "%.1f", g), x: pL - 5, y: gy + 3.5, size: 10, color: "#64748b", align: "right")
            }
            let step = (pR - pL) / CGFloat(arr.count)
            // Connect line
            ctx.setStrokeColor(hexColor(col, alpha: 0.45)); ctx.setLineWidth(1.5)
            for (i, it) in arr.enumerated() {
                let x = pL + (CGFloat(i) + 0.5) * step
                let y = yP(it["rr"] as! Double)
                if i == 0 { ctx.move(to: CGPoint(x: x, y: y)) } else { ctx.addLine(to: CGPoint(x: x, y: y)) }
            }
            ctx.strokePath()
            for (i, it) in arr.enumerated() {
                let x = pL + (CGFloat(i) + 0.5) * step
                let rr = it["rr"] as! Double, lo = it["lo"] as! Double, hi = it["hi"] as! Double
                ctx.setStrokeColor(hexColor(col)); ctx.setLineWidth(1.8)
                ctx.move(to: CGPoint(x: x, y: yP(lo))); ctx.addLine(to: CGPoint(x: x, y: yP(hi))); ctx.strokePath()
                ctx.setFillColor(hexColor(col))
                ctx.fillEllipse(in: CGRect(x: x - 4.5, y: yP(rr) - 4.5, width: 9, height: 9))
                drawText(ctx, String(format: "%.2f", rr), x: x + 6, y: yP(min(2.05, rr)) + 3.5, size: 9.5, bold: true, color: col, align: "left")
                drawText(ctx, it["bin"] as! String, x: x, y: pB + 15 + CGFloat((i % 2) * 13), size: 9.5, color: "#334155", align: "center")
            }
            drawText(ctx, footer, x: sb.midX, y: sb.maxY - 12, size: 11, bold: true, color: col, align: "center")
        }
        let nbox = CGRect(x: box.minX + 18, y: box.maxY - 66, width: box.width - 36, height: 52)
        drawRoundRect(ctx, nbox, r: 6, fill: "#eff6ff", stroke: "#93c5fd", lw: 1.0)
        drawText(ctx, "Note on Palomar Partial Plates: Within-plate empirical MLE climbs 0.59 (<1.0x) -> 1.84 (>=2.25x), driven by XE415's east-west PSF width gradient",
                 x: nbox.minX + 12, y: nbox.minY + 20, size: 11.4, bold: true, color: "#1e3a8a")
        drawText(ctx, "(narrow deficit 0.59 offset by broad excess 3.48 on the shadowed east half, conserving total density at 0.93). Harvard & Heidelberg show no narrow-PSF deficit.",
                 x: nbox.minX + 12, y: nbox.minY + 38, size: 11.2, color: "#1e40af")
    }

    // Panel D (Bottom-Right): Star-Free MC & Heidelberg Original 0.38x + Leave-out B4447a/b
    drawForestPanel(
        box: CGRect(x: 972, y: 644, width: 904, height: 536),
        title: "D. Star-Free Random-Point MC Baselines & Heidelberg 0.38x Ladder (Points 4-5)",
        subtitle: "Zero ATLAS/Gaia stars used for MC exposure. Retaining original 0.38x cut gives 12 vs 15 Tier A (4 vs 8 unex; 4 vs 4 excl. B4447a/b).",
        rows: root["panel_d"] as! [[String: Any]],
        minV: 0.10, maxV: 8.5, ticks: [0.15, 0.35, 0.5, 1.0, 2.0, 4.0, 8.0]
    )

    savePNG(ctx, "\(figDir)/fig7_v21_beatriz_diagnostics.png")
}

// =========================================================================
// FIGURE 8 (v2.1): Complete Visual Contact Sheet of ALL 24 Unexplained HDAP Twins
// =========================================================================
do {
    let W = 1920, H = 1660
    let ctx = makeCtx(W, H)
    drawText(ctx, "Figure 8. Heidelberg Bruce Double Astrograph: Raw Tube A & Tube B Cutouts of ALL 24 Unexplained Twin Matches (Original FWHM >= 0.38x)",
             x: 42, y: 40, size: 21, bold: true)
    drawText(ctx, "61 x 61 px (~62\" x 62\", asinh inverted stretch). Blue = Shadow arm (4 Tier A, 6 Tier B) | Amber = Sunlit arm (8 Tier A, 5 Tier B; 8/13 on B4447a/B4448b) | Gray = Nuclear control (1 Tier A).",
             x: 42, y: 67, size: 13.5, color: "#475569")

    let cards = root["stamp_cards"] as! [[String: Any]]
    let cols = 4, rows = 6
    let marginX: CGFloat = 34, topY: CGFloat = 92, gapX: CGFloat = 18, gapY: CGFloat = 16
    let cardW = (CGFloat(W) - 2 * marginX - CGFloat(cols - 1) * gapX) / CGFloat(cols)
    let cardH = (CGFloat(H) - topY - 40 - CGFloat(rows - 1) * gapY) / CGFloat(rows)

    for (idx, c) in cards.prefix(24).enumerated() {
        let r = idx / cols
        let col = idx % cols
        let x0 = marginX + CGFloat(col) * (cardW + gapX)
        let y0 = topY + CGFloat(r) * (cardH + gapY)
        let side = c["side"] as! String
        let accent = side == "SHADOW" ? "#1d4ed8" : (side == "SUNLIT" ? "#d97706" : "#475569")
        let bg = side == "SHADOW" ? "#eff6ff" : (side == "SUNLIT" ? "#fffbeb" : "#f8fafc")

        let box = CGRect(x: x0, y: y0, width: cardW, height: cardH)
        drawRoundRect(ctx, box, r: 8, fill: bg, stroke: accent, lw: 1.6)

        let id = c["id"] as! Int
        let tier = c["tier"] as! String
        let key = c["key"] as! String
        let shortKey = key.components(separatedBy: "_")[0]
        let fw = c["min_rel_fwhm"] as! Double
        let sep = c["sep_ab"] as! Double
        let snra = c["snr_a"] as! Double, snrb = c["snr_b"] as! Double

        drawText(ctx, "#\(id) \(side) T\(tier) · \(shortKey)", x: x0 + 10, y: y0 + 20, size: 12.2, bold: true, color: accent)
        drawText(ctx, String(format: "sep=%.1f\" fw=%.2fx", sep, fw), x: x0 + cardW - 10, y: y0 + 20, size: 11, color: "#334155", align: "right")

        // Two side-by-side square stamps (Tube A and Tube B)
        let stSize: CGFloat = min(cardH - 64, (cardW - 30) / 2.0)
        let sy = y0 + 30
        let ax = x0 + (cardW - 2 * stSize - 10) / 2.0
        let bx = ax + stSize + 10

        let rA = CGRect(x: ax, y: sy, width: stSize, height: stSize)
        let rB = CGRect(x: bx, y: sy, width: stSize, height: stSize)
        drawCroppedImage(ctx, loadImg(c["png_a"] as! String), in: rA, border: accent, lw: 1.3)
        drawCroppedImage(ctx, loadImg(c["png_b"] as! String), in: rB, border: accent, lw: 1.3)
        drawReticle(ctx, rA); drawReticle(ctx, rB)

        // Tube badges
        drawRoundRect(ctx, CGRect(x: ax + 4, y: sy + 4, width: 22, height: 17), r: 3, fill: accent, stroke: nil)
        drawText(ctx, "A", x: ax + 15, y: sy + 16, size: 11, bold: true, color: "#ffffff", align: "center")
        drawRoundRect(ctx, CGRect(x: bx + 4, y: sy + 4, width: 22, height: 17), r: 3, fill: accent, stroke: nil)
        drawText(ctx, "B", x: bx + 15, y: sy + 16, size: 11, bold: true, color: "#ffffff", align: "center")

        // Bottom metrics line (each stamp centered on its own tube centroid; sep_ab measures true sky offset)
        drawText(ctx, String(format: "SNR=(%.1f, %.1f) · sky sep=%.2f\"", snra, snrb, sep),
                 x: x0 + cardW / 2.0, y: y0 + cardH - 11, size: 11.0, bold: sep < 2.3, color: "#0f172a", align: "center")
    }
    drawText(ctx, "Each 61x61 cutout is centered on its own tube's centroid. 22/24 have sky sep >= 2.38\" (median 3.50\" vs 2.39\" for persistent stars; 20/42 vs 2/24 < 2.3\"). Only #1 (halo) and #24 (bad Tube B scan) have sep < 2.3\".",
             x: 42, y: CGFloat(H) - 14, size: 11.8, color: "#475569")

    savePNG(ctx, "\(figDir)/fig8_hdap_all24_stamps.png")
}
print("Generated v2.1 figures successfully.")
'''


def main():
    p_path = build_payload()
    with tempfile.NamedTemporaryFile("w", suffix=".swift", delete=False) as tf:
        tf.write(SWIFT_CODE)
        sw_path = tf.name
    try:
        subprocess.run(["swift", sw_path, p_path, FIG_DIR], check=True)
    finally:
        os.unlink(sw_path)


if __name__ == "__main__":
    main()
