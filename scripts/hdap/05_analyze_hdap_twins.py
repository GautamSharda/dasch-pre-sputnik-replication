#!/usr/bin/env python3
"""
05_analyze_hdap_twins.py
Runs complete paired statistical analysis on all streamed Heidelberg Bruce Double Astrograph
simultaneous twin-tube (a + b) pairs:
  - Enforces strict WCS & photometric balance QC on both Shadow/Sunlit and Nuclear arms.
  - Computes real Gaia DR3 twin-star calibration controls & measured BP limiting magnitudes.
  - Measures single-plate emulsion-flaw counts vs simultaneous twin-coincident (a AND b) hits
    across Tier A (strict, SNR>=4.2, SNR_joint>=6.5) and Tier B (deep, SNR>=3.6, SNR_joint>=5.6).
  - Computes exact 4-direction (+/-30") shifted-plate empirical random coincidence background.
  - Runs 20,000 exact paired sign-flip permutations & 5,000 paired bootstraps.
  - Exports all twin-coincident non-Gaia detections for IMCCE SkyBoT + Pan-STARRS/SIMBAD check.
"""

import json
import math
import os
import random
import statistics

REPO_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BASE = os.path.join(REPO_DIR, "data", "hdap")
CACHE_DIR = os.path.join(REPO_DIR, "cache", "hdap", "extracted")


def ang_d(ra1, dec1, ra2, dec2, cosd):
    dra = (ra2 - ra1) * cosd * 3600.0
    if dra > 648000:
        dra -= 1296000
    elif dra < -648000:
        dra += 1296000
    return dra, (dec2 - dec1) * 3600.0


def eval_twin_bundle(bundle):
    mra, mdec = bundle["mid_ra"], bundle["mid_dec"]
    cosd = max(0.05, math.cos(math.radians(mdec)))
    gaia = bundle["gaia"]  # [id, ra, dec, ra_ep, dec_ep, bp]
    srcs_a = bundle["srcs_a"]  # [ra, dec, snr, fwhm, ell, npix, x, y]
    srcs_b = bundle["srcs_b"]

    bright = [g for g in gaia if g[5] < 10.5]

    def classify_plate(srcs):
        matched_ids = set()
        fwhms = []
        unm = []
        for s in srcs:
            ra, dec, snr, fwhm, ell, npix, x, y = s
            # Check bright star halo
            in_halo = False
            for g in bright:
                rad = 95.0 if g[5] < 8.0 else 48.0
                dx, dy = ang_d(ra, dec, g[3], g[4], cosd)
                if math.hypot(dx, dy) < rad:
                    in_halo = True
                    break
            # Check Gaia DR3 (both epoch-propagated AND 2016 position within 7.5")
            best_d, best_g = 7.5, None
            for g in gaia:
                for gra, gdec in ((g[3], g[4]), (g[1], g[2])):
                    dx, dy = ang_d(ra, dec, gra, gdec, cosd)
                    d = math.hypot(dx, dy)
                    if d < best_d:
                        best_d, best_g = d, g
            if best_g is not None:
                matched_ids.add(best_g[0])
                if snr >= 7.0 and ell <= 0.38:
                    fwhms.append(fwhm)
            else:
                if (not in_halo) and ell <= 0.42:
                    unm.append({
                        "ra": ra, "dec": dec, "snr": snr, "fwhm": fwhm,
                        "ell": ell, "npix": npix, "x": x, "y": y,
                    })
        med_fwhm = statistics.median(fwhms) if len(fwhms) >= 5 else 8.0
        # Keep star-like PSF width (0.40x .. 2.3x stellar FWHM)
        unm_psf = [u for u in unm if (0.38 * med_fwhm <= u["fwhm"] <= 2.3 * med_fwhm and u["fwhm"] >= 2.8)]
        return matched_ids, med_fwhm, unm_psf

    ids_a, fwhm_a, unm_a = classify_plate(srcs_a)
    ids_b, fwhm_b, unm_b = classify_plate(srcs_b)
    ids_both = ids_a & ids_b

    # Measure Gaia BP 50% completeness limit on twin (a AND b)
    m50 = 13.5
    faint_both = 0
    for g in gaia:
        if g[0] in ids_both and g[5] >= 15.0:
            faint_both += 1
    for m_lo in [13.5, 14.0, 14.5, 15.0, 15.5, 16.0, 16.5, 17.0, 17.5, 18.0]:
        sub = [g for g in gaia if m_lo <= g[5] < m_lo + 0.5]
        if len(sub) >= 3:
            frac = sum(1 for g in sub if g[0] in ids_both) / len(sub)
            if frac >= 0.45:
                m50 = m_lo + 0.25

    def find_coinc(ua, ub, snr_min, snr_joint_min, tol=4.2, sx=0.0, sy=0.0):
        hits = []
        used_b = set()
        for a in ua:
            if a["snr"] < snr_min:
                continue
            best_d, best_j = tol, None
            for j, b in enumerate(ub):
                if j in used_b or b["snr"] < snr_min:
                    continue
                dx, dy = ang_d(a["ra"], a["dec"], b["ra"], b["dec"], cosd)
                d = math.hypot(dx - sx, dy - sy)
                if d < best_d and math.hypot(a["snr"], b["snr"]) >= snr_joint_min:
                    best_d, best_j = d, j
            if best_j is not None:
                used_b.add(best_j)
                b = ub[best_j]
                hits.append({
                    "ra": round(0.5 * (a["ra"] + b["ra"]), 6),
                    "dec": round(0.5 * (a["dec"] + b["dec"]), 6),
                    "sep_ab": round(best_d, 2),
                    "snr_a": a["snr"], "snr_b": b["snr"],
                    "snr_j": round(math.hypot(a["snr"], b["snr"]), 2),
                    "fwhm_a": a["fwhm"], "fwhm_b": b["fwhm"],
                    "med_fwhm_a": round(fwhm_a, 2), "med_fwhm_b": round(fwhm_b, 2),
                    "ell_a": a["ell"], "ell_b": b["ell"],
                    "xa": a["x"], "ya": a["y"], "xb": b["x"], "yb": b["y"],
                })
        return hits

    hits_A = find_coinc(unm_a, unm_b, snr_min=4.2, snr_joint_min=6.5, tol=4.2)
    hits_B = find_coinc(unm_a, unm_b, snr_min=3.6, snr_joint_min=5.6, tol=4.2)

    shifts = [(30, 30), (-30, 30), (30, -30), (-30, -30)]
    bg_A = sum(len(find_coinc(unm_a, unm_b, 4.2, 6.5, 4.2, sx, sy)) for sx, sy in shifts) / 4.0
    bg_B = sum(len(find_coinc(unm_a, unm_b, 3.6, 5.6, 4.2, sx, sy)) for sx, sy in shifts) / 4.0

    # Single-plate-only flaws at SNR >= 4.5
    s_a45 = sum(1 for u in unm_a if u["snr"] >= 4.5)
    s_b45 = sum(1 for u in unm_b if u["snr"] >= 4.5)
    single_45 = max(0, (s_a45 + s_b45) - 2 * len(hits_A))

    # Automated multi-exposure vector-shift QC (catches Max Wolf's 1931-1933 double/triple-exposure
    # asteroid-hunting plates where every bright star repeats at a constant (dRA, dDec) offset!)
    is_multi_exp = False
    if len(hits_B) >= 5:
        vecs = []
        for h in hits_B:
            bd, bv = 35.0, None
            for g in gaia:
                if g[5] > 16.5:
                    continue
                dx, dy = ang_d(g[3], g[4], h["ra"], h["dec"], cosd)
                d = math.hypot(dx, dy)
                if 7.0 <= d < bd:
                    bd, bv = d, (dx, dy)
            if bv is not None:
                vecs.append(bv)
        for v1 in vecs:
            n_cl = sum(1 for v2 in vecs if math.hypot(v1[0] - v2[0], v1[1] - v2[1]) <= 3.5)
            if n_cl >= 4 and n_cl / len(hits_B) >= 0.30:
                is_multi_exp = True
                break

    return {
        "key": bundle["key"],
        "plate_a": bundle["plate_a"]["plateid"],
        "plate_b": bundle["plate_b"]["plateid"],
        "year": bundle["plate_a"]["year"],
        "mjd": bundle["plate_a"]["mjd"],
        "exp_min": bundle["plate_a"]["exp_min"],
        "mid_ra": mra, "mid_dec": mdec,
        "na_wcs": bundle["na_wcs"], "rms_a": bundle["rms_a"],
        "nb_wcs": bundle["nb_wcs"], "rms_b": bundle["rms_b"],
        "fwhm_a": round(fwhm_a, 2), "fwhm_b": round(fwhm_b, 2),
        "gaia_a": len(ids_a), "gaia_b": len(ids_b), "gaia_both": len(ids_both),
        "gaia_faint_both": faint_both,
        "m50": m50,
        "is_multi_exp": is_multi_exp,
        "single_only_45": single_45,
        "tierA_n": len(hits_A), "tierA_bg": bg_A, "tierA_hits": hits_A,
        "tierB_n": len(hits_B), "tierB_bg": bg_B, "tierB_hits": hits_B,
    }


def perm_test(pairs, fn, n_perm=20000, n_boot=5000):
    rng = random.Random(42)
    av = [fn(a) for a, b in pairs]
    bv = [fn(b) for a, b in pairs]
    m = len(av)
    sa, sb = sum(av), sum(bv)
    rr = sa / sb if sb > 0 else float("inf")
    diffs = [x - y for x, y in zip(av, bv)]
    obs = sum(diffs)
    le = ge = ge_abs = 0
    ps = []
    for _ in range(n_perm):
        s = sum(d if rng.getrandbits(1) else -d for d in diffs)
        ps.append(s)
        if s <= obs + 1e-12: le += 1
        if s >= obs - 1e-12: ge += 1
        if abs(s) >= abs(obs) - 1e-12: ge_abs += 1
    sd = statistics.stdev(ps) if len(ps) > 1 else 1.0
    z = obs / sd if sd > 0 else 0.0
    brr = []
    for _ in range(n_boot):
        ba = bb = 0.0
        for _j in range(m):
            i = rng.randrange(m)
            ba += av[i]; bb += bv[i]
        if bb > 0:
            brr.append(ba / bb)
    brr.sort()
    ci = [round(brr[int(0.025*len(brr))], 3), round(brr[int(0.975*len(brr))], 3)] if brr else None
    return {
        "n_pairs": m, "sum_A": round(sa, 2), "sum_B": round(sb, 2),
        "rr": round(rr, 3) if math.isfinite(rr) else None, "ci95": ci,
        "a_lt_b": sum(1 for d in diffs if d < 0),
        "a_gt_b": sum(1 for d in diffs if d > 0),
        "z": round(z, 2),
        "p_def": round((le + 1) / (n_perm + 1), 4),
        "p_exc": round((ge + 1) / (n_perm + 1), 4),
        "p_2s": round((ge_abs + 1) / (n_perm + 1), 4),
    }


def main():
    plan = json.load(open(os.path.join(BASE, "hdap_twin_plan.json")))
    evals = {}
    for fn in os.listdir(CACHE_DIR):
        if fn.endswith(".json"):
            b = json.load(open(os.path.join(CACHE_DIR, fn)))
            evals[b["key"]] = eval_twin_bundle(b)

    print(f"Evaluated {len(evals)} simultaneous Bruce twin pairs from cache.")

    def filter_pairs(plist, keyA, keyB):
        clean = []
        dropped = 0
        for p in plist:
            ka = f"{p[keyA]['a']['plateid']}_{p[keyA]['b']['plateid']}"
            kb = f"{p[keyB]['a']['plateid']}_{p[keyB]['b']['plateid']}"
            ea, eb = evals.get(ka), evals.get(kb)
            if not ea or not eb:
                dropped += 1; continue
            # Strict WCS, valid twin-star lock, and automated multi-exposure QC
            ok_a = (ea["na_wcs"] >= 10 and ea["nb_wcs"] >= 10 and ea["rms_a"] <= 3.0 and ea["rms_b"] <= 3.0 and ea["gaia_both"] >= 10 and not ea["is_multi_exp"])
            ok_b = (eb["na_wcs"] >= 10 and eb["nb_wcs"] >= 10 and eb["rms_a"] <= 3.0 and eb["rms_b"] <= 3.0 and eb["gaia_both"] >= 10 and not eb["is_multi_exp"])
            if ea["is_multi_exp"] or eb["is_multi_exp"]:
                print(f"  [QC REJECT MULTI-EXP] {ka} (multi={ea['is_multi_exp']}) vs {kb} (multi={eb['is_multi_exp']})")
            if not (ok_a and ok_b):
                dropped += 1; continue
            clean.append((ea, eb))
        return clean, dropped

    sh_clean, sh_drop = filter_pairs(plan["shadow_pairs"], "shadow", "sunlit")
    nk_clean, nk_drop = filter_pairs(plan["nuke_pairs"], "in_nuke", "out_nuke")

    results = {}
    all_cands = []

    for arm_name, pairs, p_lbl in [
        ("hdap_shadow", sh_clean, "p_def"),
        ("hdap_nuke", nk_clean, "p_exc"),
    ]:
        print(f"\n================ {arm_name.upper()} (Clean N={len(pairs)} matched twin pairs = {4*len(pairs)} glass plates!) ================")
        if not pairs:
            continue
        m50_a = statistics.median(a["m50"] for a, b in pairs)
        m50_b = statistics.median(b["m50"] for a, b in pairs)
        exp_hr = sum((a["exp_min"] + b["exp_min"]) / 60.0 for a, b in pairs)
        area_pair = math.pi * (13.5 / 60.0) ** 2
        print(f"  Median Gaia BP m50: A={m50_a:.2f}, B={m50_b:.2f} | Twin area={2*len(pairs)*area_pair:.2f} deg^2 | Area*hr={exp_hr*area_pair:.2f} deg^2*hr")

        arm_res = {}
        metrics = [
            ("Control: Twin Gaia DR3 Stars",       lambda e: e["gaia_both"]),
            ("Control: Faint Twin Gaia (BP>=15)",  lambda e: e["gaia_faint_both"]),
            ("Single-Plate Flaws Only (SNR>=4.5)", lambda e: e["single_only_45"]),
            ("Tier A [STRICT] Twin Coincidences",  lambda e: e["tierA_n"]),
            ("Tier A: Shifted Random Background",  lambda e: e["tierA_bg"]),
            ("Tier A: Binary Presence (>=1)",      lambda e: 1 if e["tierA_n"] >= 1 else 0),
            ("Tier B [DEEP] Twin Coincidences",    lambda e: e["tierB_n"]),
            ("Tier B: Shifted Random Background",  lambda e: e["tierB_bg"]),
            ("Tier B: Binary Presence (>=1)",      lambda e: 1 if e["tierB_n"] >= 1 else 0),
        ]
        for mname, fn in metrics:
            r = perm_test(pairs, fn)
            arm_res[mname] = r
            pv = r[p_lbl] if "Control" not in mname else r["p_2s"]
            print(f"  {mname:36s} | A={r['sum_A']:7.1f} B={r['sum_B']:7.1f} RR={str(r['rr']):6s} CI={str(r['ci95']):16s} | A<B/A>B={r['a_lt_b']:2d}/{r['a_gt_b']:2d} z={r['z']:+5.2f} p={pv:.4f}")
        results[arm_name] = arm_res

        # Collect all Tier B (includes all Tier A) twin-coincident candidates for SkyBoT + Pan-STARRS/SIMBAD check!
        for a, b in pairs:
            for side, e in (("A", a), ("B", b)):
                a_set = {(h["ra"], h["dec"]) for h in e["tierA_hits"]}
                for h in e["tierB_hits"]:
                    all_cands.append({
                        "arm": arm_name, "side": side,
                        "is_tierA": (h["ra"], h["dec"]) in a_set,
                        "key": e["key"], "plate_a": e["plate_a"], "plate_b": e["plate_b"],
                        "year": e["year"], "mjd": e["mjd"], "exp_min": e["exp_min"],
                        **h,
                    })

    with open(os.path.join(BASE, "hdap_results_raw.json"), "w") as f:
        json.dump(results, f, indent=2)
    with open(os.path.join(BASE, "hdap_twin_candidates.json"), "w") as f:
        json.dump(all_cands, f, indent=2)
    with open(os.path.join(BASE, "hdap_clean_pairs.json"), "w") as f:
        json.dump({"shadow": sh_clean, "nuke": nk_clean}, f, indent=2)
    print(f"\nExported {len(all_cands)} twin-coincident non-Gaia candidates to hdap_twin_candidates.json!")


if __name__ == "__main__":
    main()
