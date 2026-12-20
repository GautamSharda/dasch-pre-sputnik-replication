# Testing the "Pre-Sputnik UFOs" Claim Across Three Archives (Palomar + Harvard + Heidelberg)

**Author:** Gautam Sharda ([`@GautamSharda`](https://github.com/GautamSharda))  
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.9+ Stdlib Only](https://img.shields.io/badge/Python-3.9%2B%20stdlib%20only-green.svg)](scripts/)
<!-- After connecting this repo to Zenodo and publishing Release v1.0.0, uncomment and insert your minted DOI: -->
<!-- [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX) -->

An independent, three-archive investigation of the 2025 papers claiming that mysterious star-like flashes in 1950s telescope photos vanished inside Earth's shadow (Villarroel et al., 2025) and spiked around atmospheric nuclear bomb tests (Bruehl & Villarroel, 2025).

📄 **Full Technical Paper:** [`paper/manuscript.md`](paper/manuscript.md)  
📋 **Pre-Registered Protocol:** [`docs/PROTOCOL.md`](docs/PROTOCOL.md)

---

## Plain-English Summary

**The claim:** In 2025, researchers studying 1950s Palomar Observatory sky photos (taken before Sputnik, when nothing man-made was in orbit) reported thousands of one-off star-like flashes. They pointed to two patterns as evidence for reflective objects orbiting Earth: fewer flashes inside **Earth's shadow** (~65% drop), and more flashes within **±1 day of atmospheric nuclear tests** (~1.45×–3.98× spike).

**The debate:** In 2026, critics (Watters et al., `arXiv:2601.21946`) blamed clustered film defects and Palomar's observing schedule, while another replicator (Doherty, `arXiv:2604.00056`) re-ran stats on the *same* Palomar spreadsheet and reproduced the numbers.

**What we did:** We audited **all three pieces of the puzzle from raw data**:
1. **Palomar POSS-I (direct audit):** Checked VASCO's own cleanest vetted Palomar catalog (`Set R`, 5,399 objects) against STScI's official Palomar plate log (643 northern plates across 312 observing nights, 1949–1957).
2. **Harvard Observatory (DASCH DR7 — 858 independent glass plates across 14 telescopes in the US & South Africa, 1935–1989):** Strict 1-to-1 comparisons of the exact same sky patch, telescope, and years—shadow vs. sunlight (241 shadowed nights, ~24× more than Palomar) plus a 1945–1956 nuclear-window arm.
3. **Heidelberg Observatory, Germany (HDAP — 228 clean simultaneous twin-tube plates from the 16-inch Bruce *Double* Astrograph, 1920–1957):** A **twin-tube telescope** that took *two separate glass plates of the exact same sky at the exact same second*. Real flashes in space must appear on **both** plates; film flaws only appear on **one**.

---

## Headline Results Across All Three Archives

| Archive & Test | Clean Data | Condition A | Control B | Rate Ratio | $p$-value | Verdict |
|---|---:|---:|---:|---:|---:|---|
| **Palomar — Naive 2,718-Day Nuclear Test (`Set R`)** | 2,718 cal. days | 49 / 326 | 241 / 2,392 | `1.49×` | `0.0066` | Reproduces Bruehl / Doherty |
| **Palomar — Pure Dome-Open Schedule (ZERO transients!)** | 2,718 cal. days | 50 / 326 | 262 / 2,392 | `1.40×` | `0.0198` | **Schedule creates the signal** |
| **Palomar — Actual Rate Per Plate Taken (`Set R`)** | **643 plates** | **7.52 / plate** | **8.55 / plate** | **`0.88×`** | **`0.824`** | **12% fewer per plate (Null)** |
| **Palomar — 3D Earth's Shadow on Vetted `Set R`** | **645 plates (10 sh.)** | **64 obs.** | **35.8 exp.** | **`1.79×`** | **`0.931`** | **+79% excess — no deficit** |
| **Harvard — Earth's Shadow (Bright Star-like Flashes)** | **482 plates** | **93** | **100** | **`0.93×`** | **`0.395`** | **No drop** (deep `16.5–18.2`: `37 vs 39`) |
| **Harvard — 1945–1956 Nuclear Windows (`±1 day`)** | **80 plates** | **12** | **10** | **`1.20×`** | **`0.441`** | **No spike** |
| **Heidelberg Twin-Tube — Single-Plate Film Flaws** | 228 plates | — | — | — | — | **13,132 flaws → 99.7% killed by twin tubes** |
| **Heidelberg Twin-Tube — Verified Unexplained Flashes** | **228 plates** | **0 (Shadow)** | **0 (Sunlit / Nuke)** | — | — | **Zero flashes (`≤ 0.15 /deg²/hr`, 8× tighter)** |

### Five Key Takeaways
1. **Palomar's nuclear-test spike is a telescope-schedule artifact.** Palomar only photographed the northern sky on **312 of 2,718 days** (and `93%–99.4%` of observing nights have detections). Coding ~2,406 closed-dome days as `"0 transients"` turns the test into measuring when Palomar opened its dome (`RR = 1.40, p = 0.0198` with zero transient data!). Per plate actually taken, `Set R` has **12% fewer** dots during nuclear windows (`7.52` vs. `8.55 / plate`).
2. **On VASCO's own cleanest vetted Palomar set (`Set R`), the shadow drop reverses sign.** Only 10 northern Palomar plates even intersect Earth's 3D shadow—and `Set R` shows **64 dots vs. 35.8 expected (+79% excess)**, with **12.5× Poisson** batch clustering, a **1.43×** higher density near plate corners/edges, and a Jan 9–10, 1953 burst pair (`08L9` fully shadowed = 38 dots; next night `08BW` = 94 dots, #1 in the entire survey).
3. **Neither pattern replicates on 1,086 independent original glass negatives (Harvard + Heidelberg).** Both pipelines proved real sensitivity: Harvard automatically recovered 1936–1949 asteroids within arcseconds—including `(11732) 1998 KX48` photographed **62 years before its discovery**—and Heidelberg recovered real Pan-STARRS stars/galaxies locked to `0.27"–0.96"` while catching 5 historic Max Wolf double/triple-exposure plates.
4. **We reproduced the emulsion-batch false-positive trap.** On our first Harvard pass—before matching plates from the same years—tiny film defects produced a fake **−41% shadow drop (`p = 0.0045`)**, driven by flawed 1937/1945 glass batches compared against cleaner 1952 plates. Matching within ±3 years killed the mirage immediately (`70` vs. `70` pairs).
5. **Twin telescopes wipe out film flaws completely.** Requiring a dot to appear on *both* simultaneous Heidelberg plates eliminated **13,132 single-plate flaws** down to **0 genuine unexplained star-like flashes**, tightening our 95% upper bound on bright pre-Sputnik sunlit flashes by **8×** (`≤ 0.15` flashes deg⁻² hr⁻¹).

### One Honest Caveat
Palomar's 48-inch red plates saw fainter dots (`mag ~20`) than Harvard's (`mag 15–18.2`) and Heidelberg's (`mag 15.8–17.5`) blue plates. Our independent archives decisively rule out bright (`mag ≤ 16–17.7`) pre-Sputnik glints and nuclear spikes; testing strictly faint (`mag 18–20`) red-only candidates requires microscopic inspection of Caltech's **original** Palomar negatives (not 2nd/3rd-generation glass copies) or deeper pre-1957 archives once digitized.

---

## Figures

### Figure 1 — Real Harvard Glass-Plate Scans (Recovered 1936–1949 Asteroids & Caught Artifacts)
![Figure 1](figures/fig1_fits_cutouts.png)

### Figure 2 — Harvard Replication Results vs. Palomar's Claimed Bands
![Figure 2](figures/fig2_forest_plot.png)

### Figure 3 — How Flawed Glass Batches Fake an Earth's-Shadow Drop
![Figure 3](figures/fig3_emulsion_trap.png)

### Figure 4 — Heidelberg Simultaneous Twin-Tube Plates (`13,132` Flaws → `0` Unexplained Flashes)
![Figure 4](figures/fig4_heidelberg_twins.png)

### Figure 5 — Direct Palomar POSS-I Audit (Schedule Artifact & Shadow Reversal on Vetted `Set R`)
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
# Archive 1: Direct Palomar POSS-I Set R & STScI schedule audit (runs locally right now!)
python3 scripts/palomar/02_audit_palomar_setR.py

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
