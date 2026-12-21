# Testing the "Pre-Sputnik UFOs" Claim Across Three Archives (Palomar + Harvard + Heidelberg)

> **Draft v2 Proposal:** Independent methodological revision prepared for author review, updating `v1.0.2` (`7d8fc03`) with audited timestamp handling, an exploratory full-catalog (`N = 107,875`) Palomar reanalysis from public `VASCO-ML v2.0.0` + `donalhill/poss-transients`, proxy-adjusted HDAP bound caveats, and harmonized DASCH parameter descriptions.

**Authors:** Gautam Sharda ([`@GautamSharda`](https://github.com/GautamSharda)) & Neon (Antigravity)  
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25451744.svg)](https://doi.org/10.5281/zenodo.25451744)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.9+](https://img.shields.io/badge/Python-3.9%2B-green.svg)](scripts/)

An independent, three-archive investigation of the 2025 papers claiming that mysterious star-like flashes in 1950s telescope photos vanished inside Earth's shadow (Villarroel et al., 2025) and spiked around atmospheric nuclear bomb tests (Bruehl & Villarroel, 2025).

📄 **Full Technical Paper:** [`paper/manuscript.md`](paper/manuscript.md)  
📋 **Pre-Registered Protocol:** [`docs/PROTOCOL.md`](docs/PROTOCOL.md)

---

## Summary

**The claim:** In 2025, researchers studying 1950s Palomar Observatory sky photos (taken before Sputnik, when nothing man-made was in orbit) reported thousands of one-off star-like flashes. They pointed to two patterns as evidence for reflective objects orbiting Earth: fewer flashes inside **Earth's shadow** (~65% drop), and more flashes within **±1 day of atmospheric nuclear tests** (~1.45×–3.98× spike).

**The debate:** In 2026, critics (Watters et al., `arXiv:2601.21946`) blamed clustered film defects and Palomar's observing schedule, while another replicator (Doherty, `arXiv:2604.00056`) re-ran stats on the *same* Palomar spreadsheet and reproduced the numbers.

**What we did:** We audited **all three archives from public data**:
1. **Palomar POSS-I (exploratory full-catalog v2 reanalysis + `Set R` side audit):** Reanalyzed the publicly released `VASCO-ML v2.0.0` catalog (`N = 107,875`, 635 plates, `114,300` plate-aware controls) with asteroid-calibrated plate midpoints/durations (`donalhill/poss-transients`), separating pooled vs. within-plate shadow estimands and surveyed-plate negative-binomial nuclear models, alongside an audited `Set R` (`N = 5,399`) side audit with corrected decimal-hour STScI `UTobservation` parsing.
2. **Harvard Observatory (DASCH DR7 — 858 independent glass plates across 14 telescopes in the US & South Africa, 1935–1989):** Strict 1-to-1 comparisons of the exact same sky patch, telescope, and years—shadow vs. sunlight (241 shadowed nights) plus a 1945–1956 nuclear-window arm (40 pairs).
3. **Heidelberg Observatory, Germany (HDAP — 228 clean simultaneous twin-tube plates from the 16-inch Bruce *Double* Astrograph, 1920–1957):** A **twin-tube telescope** that exposed *two separate glass plates of the same sky simultaneously* (audited median shutter overlap `99.9%`, `0` zero-overlap pairs after midnight-rollover correction). Real flashes in space must appear on **both** plates; single-plate film flaws appear on only **one**.

---

## Headline Results Across All Three Archives (v2 Corrected & `v1.0.2` Baseline)

| Archive & Test | Support / Denominator | Condition A / Obs. | Control B / Exp. | Ratio / Adj. IRR | 95% CI / $p$-value | Verdict |
|---|---|---:|---:|---:|---:|---|
| **Palomar (107k v2) — Nuclear U.S. Post-Test `[0,+1,+2]` UTC** | **633 surveyed plates (29 n.)** | Raw `1.18×` | Adjusted NB | **`1.01×`** | `[0.75, 1.36]`, `p=0.947` | **No clear excess** (sunlit `1.01×`, no-year `1.09×`) |
| **Palomar (107k v2) — Nuclear U.S. Symm. / Local / Worldwide** | 633 surveyed plates | — | Adjusted NB | `1.10× / 1.03× / 0.89×` | all CIs include `1.0` | **No clear excess** (disfavors `3.5–4.0×` spike) |
| **Palomar (107k v2) — Shadow Pooled (Topocentric Integrated)** | 635 plates (**7 nights**) | `407.9` | `652.9` | **`0.625×`** | `[0.18, 1.36]` (night boot) | **Inconclusive** under cluster uncertainty (top-decile ML `0.444×` `[0.035, 1.12]`) |
| **Palomar (107k v2) — Shadow Within-Plate / Density-Matched** | 5 partly sh. plates (5 n.) | `264.8` | `301.5 / 296.0` | **`0.878× / 0.895×`** | `[0.73, 10.6] / [0.75, 11.1]` | **No clear within-plate deficit** (omit `XE415`: `1.47–1.52×`; placebo CV `0.897×`) |
| **Palomar (`Set R` side audit) — Schedule (`STScI -> Hill`)** | 2,718 cal. days | `50/326 -> 43/326` | `262/2392 -> 265/2392` | `1.40× -> 1.19×` | `p=0.020 -> 0.259` | Naive calendar coding invalid; date calibration weakens pure schedule RR |
| **Palomar (`Set R` side audit) — Shadow (clock fixed, omit `08L9`)** | 645 (552 pop.) pl., 9 sh. | `63` (`25` no `08L9`) | `37.4` pop. (`23.5`) | `1.68×` (**`1.06×`**) | `p_def = 0.951` | **`+79%` headline withdrawn** (`Set R` ≠ 107k catalog; `08L9` burst) |
| **Harvard — Earth's Shadow (Bright Blue Star-like Flashes)** | **482 plates (241 pairs)** | **93** | **100** | **`0.93×`** | `[0.59, 1.46]`, `p=0.395` | **No bright blue deficit** (`|Δairmass|<=0.35`: `89 vs 99`, `p=0.340`) |
| **Harvard — 1945–1956 Nuclear Windows (`±1 day`)** | **80 plates (40 pairs)** | **12** | **10** | **`1.20×`** | `[0.50, 8.00]`, `p=0.441` | **No spike (low power** to exclude `1.5–4×` alone) |
| **Heidelberg Twin-Tube — Single-Plate Flaws & Proxy Rate Bound** | **228 plates** (50 sh. + 7 nuke) | **0** post-hoc (`6/22` stars) | `20.29 deg²·hr` | — | **`≤ 0.54 /deg²/hr`** (raw `0.15`) | **99.7% flaws cut**; persistent-star proxy (`27.3%`), **not** brief-glint completeness |

### Conclusions
1. **No clear Palomar nuclear-window excess once restricted to surveyed plates.** Naive 2,718-day coding treats ~2,400 unobserved nights as zero, though asteroid-calibrated dates weaken the standalone pure-schedule RR from `1.40× (p = 0.020)` to `1.19× (p = 0.259)`. On the full 107,875-object catalog restricted strictly to the **633 surveyed plates** with exposure offsets and observing covariates, adjusted negative-binomial IRRs are **`0.89–1.10×`** across all date/window conventions (including without year dummies and on sunlit-only plates), strongly disfavoring a `3.5–4.0×` excess while not proving exact zero.
2. **Full-catalog Palomar shadow evidence is inconclusive under cluster-aware uncertainty; `Set R`'s `+79%` headline is withdrawn.** Across 635 plates (`107,875` candidates), only **7 nights** carry topocentric exposure-integrated shadow support: the **pooled** ratio is `0.625×` (night-bootstrap 95% CI `[0.18, 1.36]`, top-decile ML `0.444×` `[0.035, 1.12]`), while the **within-plate** ratio across 5 partly shadowed plates is `0.878×` (`0.895×` density-matched, `1.47–1.52×` omitting `XE415`, matching placebo-shadow CV `0.897×`). Within-plate tests cannot detect a uniform whole-plate deficit, and `Set R` (`N = 5,399`, 93 empty plates, fixed decimal-hour timestamps) is retained only as a sample-specific overdispersion/edge-gradient audit (`12.5×` Poisson, `1.43×` edge gradient).
3. **Independent original glass negatives (Harvard + Heidelberg) show no bright blue-band shadow deficit.** Harvard recovers 1936–1949 asteroids within arcseconds—including `(11732) 1998 KX48` **62 years before discovery**—and shows `93 vs 100` (`RR = 0.93`, CI `[0.59, 1.46]`) in shadow; Harvard Arm 3 (`CI [0.50, 8.00]`) and HDAP Nuclear (`N = 7`) are underpowered to exclude `1.5–4×` nuclear spikes on their own.
4. **We reproduced the emulsion-batch false-positive trap.** Before enforcing unique nights and `|Δyr| ≤ 3 yr` on Harvard DASCH, near-limit `bit25` defects fabricated a **−41% shadow drop (`p = 0.0045`)**, which collapsed immediately under epoch/night matching (`70/70` pair wins).
5. **Simultaneous twin tubes eliminate 99.7% of single-plate defects.** Across 228 clean Bruce Double Astrograph plates (audited median shutter overlap `99.9%`), coincidence cuts `13,132` single-plate flaws to `35` strict matches (`22` persistent Pan-STARRS stars/galaxies). Because the post-hoc filter retains only `6/22` (`27.3%`) of verified persistent Pan-STARRS stars, dividing the raw `v1.0.2` rate (`0.15`) by this **persistent-source proxy** yields an **illustrative proxy-adjusted rate estimate of `≤ 0.54` glints deg⁻² hr⁻¹**—showing the raw bound was overstated by $\ge 3.7\times$, **not** a measured brief-glint completeness bound (which requires unarchived raw extractions, brief-glint recovery injection, and common unmasked area).

### Limitations & Unverified Scope
- **Depth & Bandpass:** Harvard (`mag 15–18.2`) and Heidelberg (`mag 15.8–17.5`) are predominantly blue-sensitive and `2–4 mag` shallower than POSS-I red plates (`R ≈ 20`), leaving strictly faint (`R = 18–20`) or red-only populations open.
- **No clear evidence ≠ evidence of no effect:** Wide cluster CIs on Palomar shadow (`7` nights) and adjusted nuclear CIs (`0.75–1.37×`) do not prove exact zero effects.
- **HDAP caveats:** 1920–1933 shadow-arm epoch, 2.6-hr exposure dilution, `11.6%` Gaia twin-star imbalance (`p = 0.062`), and `N = 7` nuclear pairs.
- **Archived data limits:** Raw `cache/platephot` (DASCH) and `cache/hdap/extracted` (HDAP) are not archived in this repo, so DASCH/HDAP v2 audits verify archived tables rather than re-extracting pixels.

---

## Figures

### Figure 1 — Real Harvard Glass-Plate Scans (Recovered 1936–1949 Asteroids & Caught Artifacts)
![Figure 1](figures/fig1_fits_cutouts.png)

### Figure 2 — Harvard Replication Results vs. Palomar's Claimed Bands
![Figure 2](figures/fig2_forest_plot.png)

### Figure 3 — How Flawed Glass Batches Fake an Earth's-Shadow Drop
![Figure 3](figures/fig3_emulsion_trap.png)

### Figure 4 — Heidelberg Simultaneous Twin-Tube Plates (`v1.0.2` Baseline Figure; see v2 Proxy-Adjusted Bound Caveats)
![Figure 4](figures/fig4_heidelberg_twins.png)

### Figure 5 — Direct Palomar POSS-I `Set R` Audit (`v1.0.2` Baseline Figure; `+79%` Headline Withdrawn in v2)
![Figure 5](figures/fig5_palomar_audit.png)

---

## Reproducing Everything

Zero third-party Python packages needed (Python 3.9+ standard library only; `clang`/`gcc` compiles Heidelberg's single-file C extractor).

**Re-generate all 5 publication figures immediately from archived data & scans (no internet required):**
```bash
python3 scripts/05_generate_figures.py
```

**Re-run each archive end-to-end:**
```bash
# Archive 1: Palomar POSS-I Set R audit (corrected decimal-hour clock; add --legacy-v1-clock for v1.0.2 baseline)
python3 scripts/palomar/02_audit_palomar_setR.py --write-json data/palomar/palomar_setR_audit_v2.json

# Archive 1 (v2): Full-catalog exploratory reanalysis (requires numpy, pandas, scipy, statsmodels + public checkouts)
python3 scripts/palomar/04_reanalyze_vasco_full_catalog.py --vasco-dir /path/to/VASCO-ML --hill-dir /path/to/poss-transients

# Audited v2 HDAP & DASCH verification checks + regression tests
python3 scripts/hdap/07_audit_hdap_v2.py
python3 scripts/audit_dasch_v2.py
pytest -v tests/test_v2_audit.py

# Archive 2: Harvard DASCH DR7 (858 matched exposures across 54 Ecliptic patches)
python3 scripts/01_survey_54_patches.py
python3 scripts/02_fetch_photometry.py
python3 scripts/03_hardened_analysis.py
python3 scripts/04_skybot_and_cutouts.py

# Archive 3: Heidelberg HDAP Simultaneous Twin-Tube Bruce Double Astrograph (228 clean plates)
clang -O3 -lm scripts/hdap/extract_fits.c -o scripts/hdap/extract_fits
python3 scripts/hdap/01_survey_hdap.py
python3 scripts/hdap/03_build_hdap_plan.py
python3 scripts/hdap/04_fetch_and_extract_hdap.py
python3 scripts/hdap/05_analyze_hdap_twins.py
python3 scripts/hdap/06_verify_hdap_candidates.py
```

---

## Citation & Acknowledgments

See [`CITATION.cff`](CITATION.cff). Uses public data from **STScI POSS-I / DSS**, **SVO CAB VASCO Archive (`vanish-possi`)**, **Harvard DASCH DR7**, **Landessternwarte Heidelberg-Königstuhl HDAP** (Klaus-Tschira-Foundation grant No. 00.071.2005, CC0 1.0, via GAVO DC, calibrated with Astrometry.net), **IMCCE SkyBoT**, **ESA Gaia DR3**, **SIMBAD**, and **Pan-STARRS DR2**.
