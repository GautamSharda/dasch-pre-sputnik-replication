# Testing the "Pre-Sputnik UFOs" Claim Across Three Archives (Palomar + Harvard + Heidelberg)

**Authors:** Gautam Sharda ([`@GautamSharda`](https://github.com/GautamSharda), `me@gautamsharda.com`) & Neon (Antigravity, Google DeepMind)  
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25451744.svg)](https://doi.org/10.5281/zenodo.25451744)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.9+ Stdlib Only](https://img.shields.io/badge/Python-3.9%2B%20stdlib%20only-green.svg)](scripts/)

An independent, three-archive investigation of the 2025 papers claiming that mysterious star-like flashes in 1950s telescope photos vanished inside **Earth's shadow** (Villarroel et al., 2025) and spiked around **atmospheric nuclear bomb tests** (Bruehl & Villarroel, 2025).

- **Full Technical Paper (`v2.1.0`):** [`paper/manuscript.md`](paper/manuscript.md)
- **Original Pre-Registered Protocol:** [`docs/PROTOCOL.md`](docs/PROTOCOL.md)
- **`v1 → v2 → v2.1` Changelog & Audit Notes:** [`docs/V2.md`](docs/V2.md)

---

## Summary

**The claim:** In 2025, researchers studying 1950s Palomar Observatory sky photos (taken before Sputnik, when nothing man-made was in orbit) cataloged ~107,875 one-off star-like flashes. They pointed to two patterns as possible evidence for reflective objects orbiting Earth: fewer flashes inside **Earth's shadow** (~65% drop), and more flashes near **atmospheric nuclear tests** (~1.45×–3.98× spike).

**The debate:** In 2026, independent teams looking at the same Palomar catalog split sharply—critics (Watters et al., `arXiv:2601.21946`; Hill, 2026) blamed uneven sky coverage, plate-edge defects, and Palomar's observing schedule, while another replicator (Doherty, `arXiv:2604.00056`) reproduced the raw statistical correlations on the processed Palomar catalog.

**What we did:** We tested **all three pieces of the puzzle from raw data**:
1. **Palomar POSS-I (full 107,875-flash reanalysis):** Re-ran the exact `107,875`-object Palomar catalog (`63,500` official controls, `635` northern plates) with calibrated plate times, J2000 3D solar-disc shadow geometry, dust/depth NB2 modeling (with zero plates removed), unattenuated within-plate MLE, `RA 100–250°` footprint checks, full `D0–D9` ML decile and relative-FWHM audits, and plate-level nuclear regressions.
2. **Harvard Observatory (DASCH DR7 — 858 independent glass plates across 14 telescopes in the US & South Africa, 1935–1989):** Strict 1-to-1 comparisons of the exact same sky patch, telescope, and years—shadow vs. sunlight (`241` shadowed nights, ~30× more than Palomar), plus a star-free Monte Carlo random-point baseline, relative-FWHM breakdown down to `<0.50×`, and a 1945–1956 nuclear-window test.
3. **Heidelberg Observatory, Germany (HDAP — 228 clean simultaneous twin-tube plates from the 16-inch Bruce *Double* Astrograph, 1920–1957):** A **twin-tube telescope** that took *two separate glass plates of the exact same sky at the exact same second*. Real flashes in space must appear on **both** plates; film flaws only appear on **one**. We keep our pre-specified `FWHM >= 0.38×` cut as primary (preserving sensitivity to brief glints), report a star-free Monte Carlo baseline, and visually inspect all `24` unexplained twin matches (**Figure 8**).

---

## Headline Results Across All Three Archives

| Archive & Test | Clean Data | Condition A | Control B | Rate Ratio | 95% CI | Plain-English Verdict |
|---|---:|---:|---:|---:|---:|---|
| **Palomar — Earth's Shadow (All 635 Plates Pooled)** | 635 pl (8 sh.) | 338.6 | 583.6 | `0.58×` | `[0.13, 1.16]` | Only 8 shadowed plates; 2 sit in dusty Taurus |
| **Palomar — All 635 Plates NB2 + Dust, Depth & Sky** | 632 pl (8 sh.) | — | — | **`1.03×`** | **`[0.30, 3.53]`** | **Consistent with `1.0` (`p = 0.97`, 0 dropped; wide CI on 8 sh. plates)** |
| **Palomar — Partial Plates Unattenuated MLE (Density-Matched)** | 6 partial pl | 210.9 | — | **`0.97×`** | **`[0.81, 1.16]`** | **No attenuation; boot `[0.70, 2.06]`; placebo `0.99×`** |
| **Palomar — `RA 100–250°, Dec > 3°` Box / `D9` Audit** | 239 pl (2 sh.) | 166.8 | 339.5 | `0.49×` | perm `p = 0.071` | Only 2 shadowed plates (`XE369` MLE `1.12×`); `D9` within `GOOD` = `0.58×` |
| **Palomar — Nuclear Windows (`US 0–2 d`, Plate-Level NB2)** | 633 plates | 60 plates | 573 plates | **`1.01×`** | **`[0.75, 1.36]`** | **Consistent with `1.0` (`sunlit-only: 1.03×`, placebo `p = 0.81`)** |
| **Harvard — Earth's Shadow (Tier 2 & Star-Free MC)** | 482 pl (241 pr) | 93 | 100 | **`0.93×`** | **`[0.59, 1.47]`** | **No significant drop** (Star-Free MC `0.96×`; `<0.50×` FWHM `0.98×`) |
| **Harvard — 1945–1956 Nuclear Windows (`±1 day`, `>10 d` ctrl)** | 78 pl (39 pr) | 12 | 10 | **`1.20×`** | `[0.22, 10.0]` | **Inconclusive / consistent with `1.0`** (`p = 0.47`; small-sample & noisy) |
| **Heidelberg Twin-Tube — Original `>=0.38×` Tier A Twins** | 200 pl (50 pr) | 12 (`4` unex) | 15 (`8` unex) | **`0.80×`** | `[0.27, 2.60]` | **Below random bg (`8.3/12.3`)**; Star-Free MC `0.88×`; `4 vs 4` excl. `B4447a/b` |

---

## Key Conclusions

1. **Adjusting Palomar for dust and depth—without dropping any plates—shifts the shadow ratio to `1.03×` (wide CI on 8 plates).** Keeping all 635 plates and controlling *a priori* for Hill's independent dust $E(B-V)$, depth completeness, seeing, and sky coordinates moves the shadow ratio from `0.58×` to **`1.03×` (`[0.30, 3.53]`, `p = 0.965`)**—consistent with `1.0`, though `8` shadowed plates leave a wide interval. The two plates driving the raw drop (`XE472` with 13 dots, `XE532` with 12) sit in dusty Taurus–Perseus where `9` unshadowed neighbors (`<9°`) average a median of just `18` dots (vs. `131` survey-wide). Inside the `6` partially shadowed plates, an **unattenuated Conditional-Poisson MLE** matched to the empirical unshadowed plate-density map gives **`0.97×` (`[0.81, 1.16]`, boot `[0.70, 2.06]`)**. Restricting to `RA ∈ [100°, 250°], Dec > 3°` leaves only `2` shadowed plates (`0.49×`, 2-plate permutation `p = 0.071`; `XE369` within-plate MLE `1.12×`).
2. **Palomar's `D9` ML drop (`0.38×`) is driven by plate-quality grouping.** `40` `MODERATE`-quality plates carry `38.2%` of all `D9` rows (`103.1/plate` vs. `11.2/plate` on `595` `GOOD` plates, `Fano = 171.6×`), while all `8` shadowed plates are rated `GOOD`. Comparing `D9` strictly within `GOOD` plates shifts the ratio right back to **`0.58×` (`[0.005, 1.36]`)**, with empirical within-plate MLE **`0.74×` (`[0.35, 1.46]`)** and plate-permutation `p = 0.291`.
3. **Palomar's nuclear-test timing is consistent with `1.0×` at the plate level (wide CIs).** On the 2,718-day calendar, every represented observing night had detections, so coding ~2,400 closed-dome days as `"0"` tracks when Palomar observed. Plate-level Negative Binomial models across all 6 windows span `1.0×` (`US 0–2 d = 1.01× [0.75, 1.36]`, `0–72 h = 0.96×`, `US ±1 d = 1.14× [0.92, 1.41]`, `worldwide ±1 d = 0.93×`), including strictly on the `625` sunlit-only plates (`1.03×`) and with ML probability-weighted (`score_sum`) counts (`0.96–1.06×`). Single-covariate ablation shows exposure time (`1.26× → 1.18×`) plus any one of depth completeness (`1.01×`), Galactic latitude (`1.03×`), or dust (`1.02×`) accounts for the raw excess—window plates are deeper (`0.75` vs. `0.66`) due to spring Galactic-pole timing plus two shared months (`1951-11` Galactic-plane pointing and `1955-03` clear Mojave/Southern California weather plus `XE601`).
4. **Neither effect replicates on 1,086 original glass negatives (Harvard + Heidelberg)—even using star-free random-point Monte Carlo baselines and narrow sub-stellar PSFs.** Pure random-point Monte Carlo baselines (zero ATLAS or Gaia stars) give **`0.96×`** on Harvard and **`0.88–0.96×`** on Heidelberg. Narrow sub-stellar detections show no shadow drop (`<0.50×` Harvard: `39 vs 40 = 0.98×`; `<0.38×` Heidelberg: `4,619 vs 4,159 = 1.11×`).
5. **Heidelberg's twin tubes keep sensitivity to crisp `0.45×` glints under the original `>=0.38×` cut, and all 24 unexplained matches resolve individually.** Keeping our original `FWHM >= 0.38×` cut preserves `64–95%` recovery for brief `0.45×` glints at `SNR ~ 10` (whereas a post-hoc `0.60×` cut killed them). Under `>= 0.38×`, unexplained counts (`4 vs 8` Tier A, `10 vs 13` Tier B) sit *below* the empirical $\pm 30''$ random-overlap background (`8.25 vs 12.25` Tier A, `14.75 vs 19.75` Tier B). One flaw-dense sunlit pair (`B4447a/B4448b`, `886` flaws, random `bg_B = 7.75`) accounts for `8/13` sunlit matches (leaving `4 vs 4` Tier A across the other 49 pairs), and visual inspection of all `24` raw Tube A & B cutouts (**Figure 8**) shows `22/24` lie at wide random-overlap separations (`2.38"–4.03"`), while the only two below `2.3"` are a bright-star halo shoulder (`#1 B5984a/b`) and a corrupted Tube B scan block (`#24 B7636a/b`).

### Limitations
Palomar's 48-inch red plates saw fainter dots (`R ~ 20`) than Harvard's (`B ~ 15–18.2`) and Heidelberg's (`B ~ 15.8–17.5`) blue plates. Our independent archives rule out bright blue pre-Sputnik shadow deficits and nuclear spikes, while leaving strictly faint (`R = 18–20`) or red-only transients on **Caltech's original Palomar negatives** open to microscopic and deeper multi-plate follow-up.

---

## Figures

### Figure 1 — Real Harvard Glass-Plate Scans (Recovered 1936–1949 Asteroids & Caught Artifacts)
![Figure 1](figures/fig1_fits_cutouts.png)

### Figure 2 — Harvard Replication Results, J2000 Check & Rematched `>10 d` Nuclear Controls
![Figure 2](figures/fig2_harvard_v2.png)

### Figure 3 — How Flawed Glass Batches Fake an Earth's-Shadow Drop
![Figure 3](figures/fig3_emulsion_trap.png)

### Figure 4 — Heidelberg Twin-Tube Plates (`13,132` Flaws Eliminated, `B5984a/b` Halo & 2,400-Source Flash Injection)
![Figure 4](figures/fig4_heidelberg_v2.png)

### Figure 5 — Full 107,875-Object Palomar Reanalysis (Nuclear Regressions & Earth's-Shadow Contrasts)
![Figure 5](figures/fig5_palomar_v2_ratios.png)

### Figure 6 — Header-Verified Palomar POSS-I Red vs. Blue DSS Cutouts
![Figure 6](figures/fig6_palomar_red_cutouts_v2.png)

### Figure 7 — Diagnostic Checks Across All Three Archives (All-Plate NB2, Unattenuated MLE, `D0–D9` Deciles, Relative FWHM & Star-Free MC)
![Figure 7](figures/fig7_v21_beatriz_diagnostics.png)

### Figure 8 — Heidelberg Bruce Double Astrograph: Raw Tube A & Tube B Cutouts of ALL 24 Unexplained Twin Matches (Pre-Specified `FWHM >= 0.38×`)
![Figure 8](figures/fig8_hdap_all24_stamps.png)

---

## Reproducing Everything

Zero third-party Python packages needed (`Python 3.9+` standard library + `clang`/`gcc`):

```bash
# 1. Run the offline unit & data-invariant test suite
python3 -m unittest discover -s tests -v

# 2. Re-run the full Palomar analyses (downloads & SHA-256-verifies inputs)
python3 scripts/palomar/04_palomar_v2_full_audit.py --fetch
python3 scripts/palomar/05_palomar_v21_beatriz_tests.py --fetch
python3 scripts/palomar/06_palomar_nuclear_ablation_weather.py --fetch

# 3. Re-run the Harvard + Heidelberg archive analyses
python3 scripts/audit_archives_v2.py
python3 scripts/07_v21_fwhm_mc_and_hdap_audit.py

# 4. Re-generate publication figures (macOS Swift CoreGraphics, offline)
python3 scripts/06_generate_v2_figures.py
python3 scripts/08_generate_v21_figures.py
```

---

## Version History (`v1 → v2 → v2.1`)

- **`v2.0.0 / v2.0.1`:** Replaced `v1`'s Palomar `Set R` subset with the full `107,875`-source `VASCO-ML v2.0.0` + Hill (`v1.4`) reanalysis, fixed STScI decimal-hour clocks and J2000 precession, rematched Harvard `>10 d` nuclear controls live, and added 2,400-source real-FITS flash injection on Heidelberg.
- **`v2.1.0`:** Addressed Beatriz Villarroel's 8-point peer review of `v2.0.1`—keeping all 635 Palomar plates in primary analyses (`NB2 = 1.03×` with dust/depth/sky), adding unattenuated Conditional-Poisson within-plate MLE (`0.97×`), testing the `RA 100–250°, Dec > 3°` footprint (`0.49×`, 2 shadowed plates, permutation `p = 0.071`), reverting Heidelberg primary selection to the original `FWHM >= 0.38×` cut + visual audit of all `24` unexplained matches (**Figure 8**), adding star-free Monte Carlo baselines on Harvard and Heidelberg, stratifying shadow ratios by relative FWHM across all three archives (**Figure 7**), auditing the full `D0–D9` ML decile curve, and rewriting the manuscript in clear, plain prose.

---

## Citation & Acknowledgments

See [`CITATION.cff`](CITATION.cff). Uses public data from **STScI POSS-I / DSS**, **VASCO-ML (`v2.0.0`)**, **Hill (`poss-transients v1.4`)**, **SVO CAB (`vanish-possi`)**, **Harvard DASCH DR7**, **Landessternwarte Heidelberg-Königstuhl HDAP** (Klaus-Tschira-Foundation grant No. 00.071.2005, CC0 1.0, via GAVO DC, calibrated with Astrometry.net), **IMCCE SkyBoT**, **ESA Gaia DR3**, **SIMBAD**, **Pan-STARRS DR2**, and **DESI Legacy Imaging Surveys DR10**.
