# Testing the "Pre-Sputnik UFOs" Claim Across Three Archives (Palomar + Harvard + Heidelberg)

**Authors:** Gautam Sharda ([`@GautamSharda`](https://github.com/GautamSharda), `me@gautamsharda.com`) & Neon (Antigravity, Google DeepMind)  
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25451744.svg)](https://doi.org/10.5281/zenodo.25451744)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.9+ Stdlib Only](https://img.shields.io/badge/Python-3.9%2B%20stdlib%20only-green.svg)](scripts/)

An independent, three-archive investigation of the 2025 papers claiming that mysterious star-like flashes in 1950s telescope photos vanished inside **Earth's shadow** (Villarroel et al., 2025) and spiked around **atmospheric nuclear bomb tests** (Bruehl & Villarroel, 2025).

- **Full Technical Paper (`v2.0.0`):** [`paper/manuscript.md`](paper/manuscript.md)
- **Original Pre-Registered Protocol:** [`docs/PROTOCOL.md`](docs/PROTOCOL.md)
- **`v1 -> v2` Changelog & Technical Audit Notes:** [`docs/V2.md`](docs/V2.md)

---

## Summary

**The claim:** In 2025, researchers studying 1950s Palomar Observatory sky photos (taken before Sputnik, when nothing man-made was in orbit) cataloged ~107,875 one-off star-like flashes. They pointed to two patterns as possible evidence for reflective objects orbiting Earth: fewer flashes inside **Earth's shadow** (~65% drop), and more flashes near **atmospheric nuclear tests** (~1.45×–3.98× spike).

**The debate:** In 2026, independent teams looking at the same Palomar catalog split sharply—critics (Watters et al., `arXiv:2601.21946`; Hill, 2026) blamed uneven sky coverage, plate-edge defects, and Palomar's observing schedule, while another replicator (Doherty, `arXiv:2604.00056`) reproduced the raw statistical correlations on the processed Palomar catalog.

**What we did:** We tested **all three pieces of the puzzle from raw data**:
1. **Palomar POSS-I (full 107,875-flash reanalysis):** Re-ran the exact `107,875`-object Palomar catalog (`63,500` official controls, `635` northern plates) with calibrated plate exposure times, J2000 3D solar-disc shadow geometry, local sky/dust checks, and plate-level nuclear regressions.
2. **Harvard Observatory (DASCH DR7 — 858 independent glass plates across 14 telescopes in the US & South Africa, 1935–1989):** Strict 1-to-1 comparisons of the exact same sky patch, telescope, and years—shadow vs. sunlight (`241` shadowed nights, ~30× more than Palomar) plus a 1945–1956 nuclear-window test.
3. **Heidelberg Observatory, Germany (HDAP — 228 clean simultaneous twin-tube plates from the 16-inch Bruce *Double* Astrograph, 1920–1957):** A **twin-tube telescope** that took *two separate glass plates of the exact same sky at the exact same second*. Real flashes in space must appear on **both** plates; film flaws only appear on **one**.

---

## Headline Results Across All Three Archives

| Archive & Test | Clean Data | Condition A | Control B | Rate Ratio | 95% CI | Plain-English Verdict |
|---|---:|---:|---:|---:|---:|---|
| **Palomar — Earth's Shadow (Raw Pooled)** | 635 plates (8 sh.) | 338.6 | 583.6 | `0.58×` | `[0.12, 1.22]` | Raw drop driven by 2 sparse Taurus plates |
| **Palomar — Shadow Without 2 Sparse Taurus Plates** | 633 plates (6 sh.) | 328.9 | 354.6 | **`0.93×`** | `[0.64, 2.72]` | **Drop disappears** (nearby unshadowed median `N=18`) |
| **Palomar — Shadow Inside the Same Plates (Density-Matched)** | 6 partial plates | 210.6 | 221.8 | **`0.95×`** | **`[0.86, 1.71]`** | **Matches random unshadowed plates** (`0.99×` placebo) |
| **Palomar — Nuclear Windows (`US 0–2 d`, Plate-Level NB2)** | 633 plates | 60 plates | 573 plates | **`1.01×`** | **`[0.75, 1.36]`** | **No spike** (`sunlit-only: 1.03×`, placebo `p = 0.81`) |
| **Harvard — Earth's Shadow (Bright Star-Like Flashes)** | 482 plates (241 pr) | 93 | 100 | **`0.93×`** | `[0.59, 1.47]` | **No drop** (strict J2000 `N=223`: `0.84×`, `p = 0.25`) |
| **Harvard — 1945–1956 Nuclear Windows (`±1 day`, `>10 d` ctrl)** | 78 plates (39 pr) | 12 | 10 | **`1.20×`** | `[0.22, 10.0]` | **No spike** (`p = 0.47`; small-sample & noisy) |
| **Heidelberg Twin-Tube — Single-Plate Film Flaws** | 228 plates | — | — | — | — | **`13,132` flaws → `99.7%` killed by twin tubes** |
| **Heidelberg Twin-Tube — Verified Strict Flashes** | 228 plates | 0 (Shadow) | 0 (Sunlit / Nuke) | — | — | **Zero unexplained strict flashes** (see injection caveat) |

---

## Key Conclusions

1. **Palomar's pooled shadow drop comes from two dusty Taurus–Perseus plates, not Earth's shadow.** On the full `107,875`-object catalog, only **8** plates intersect Earth's shadow, giving a raw pooled ratio of `0.58×`. Removing just two low-count shadowed plates—`XE472` (`13` dots) and `XE532` (`12` dots)—shifts the ratio straight to **`0.93×`**. Checking the **9 unshadowed neighbor plates right next to them (`< 9°`)** shows a **median of just `18` dots per plate** (vs. `131` across the rest of the sky). Those two plates are sparse because they sit in dusty Taurus–Perseus, not because of Earth's shadow. Comparing shadowed vs. sunlit areas *inside* the 6 partially shadowed plates (accounting for normal plate-edge density) gives **`0.95×`**, right in the middle of 1,000 random placebo-shadow draws (`0.99×`).
2. **Palomar's nuclear-test spike vanishes when modeled at the plate level.** On the naive 2,718-day calendar, almost every night Palomar opened its dome had detections (`100%` of represented nights), so coding ~2,400 closed-dome days as `"0"` mostly tracks when Palomar observed. Modeling actual flash counts per plate across `633` pre-Sputnik plates (with exposure time, pointing, season, depth, and year controls) puts every Negative Binomial window right around `1.0×` (`US 0–2 d = 1.01×`, exact `0–72 h = 0.96×`, `US ±1 d = 1.14×`, `worldwide ±1 d = 0.93×`), including when restricted strictly to the **`625` sunlit-only plates (`1.03×`)**.
3. **Neither pattern replicates on 1,086 independent original glass negatives (Harvard + Heidelberg).** Both pipelines proved real sky sensitivity: Harvard recovered 1936–1949 asteroids within arcseconds—including `(11732) 1998 KX48` photographed **62 years before its discovery**—and Heidelberg recovered real Pan-STARRS stars/galaxies locked to `0.27"–0.96"` while automatically catching 5 historic Max Wolf multi-exposure asteroid-hunting plates.
4. **Flawed glass batches can easily fake a 3σ shadow drop.** On our first Harvard pass—before matching plates from the same years—tiny film defects produced a convincing fake **−41% shadow drop (`p = 0.0045`)**, driven by flawed 1937/1945 emulsion batches paired against cleaner 1952 plates. Matching within ±3 years killed the mirage immediately (`70` vs. `70` pairs).
5. **Twin telescopes wipe out single-plate film flaws—and synthetic flash injection clarifies what they can and cannot rule out.** Requiring a dot to appear on *both* simultaneous Heidelberg plates eliminated **`13,132` single-plate flaws** down to **`0` strict unexplained flashes** (and a deep Tier B candidate, `B5984a/b`, turned out in Legacy Survey DR10 to be the photographic halo shoulder of a `mag 12.9` star `17.6"` away). Injecting **2,400 synthetic flashes** directly onto real Bruce FITS scans shows our strict cuts recover **`89–92%`** of bright full-PSF flashes (`<= 0.16–0.19` flashes deg⁻² hr⁻¹), while rejecting **`100%`** of ultra-sharp sub-second glints (`0.45×` width) that don't share 2.6 hours of telescope guiding blur.

### Limitations
Palomar's 48-inch red plates saw fainter dots (`R ~ 20`) than Harvard's (`B ~ 15–18.2`) and Heidelberg's (`B ~ 15.8–17.5`) blue plates. Our independent archives rule out bright blue pre-Sputnik shadow deficits and nuclear spikes (and full-PSF twin-plate flashes at `SNR >= 10`), while leaving strictly faint (`R = 18–20`), red-only, or ultra-sharp sub-second glints on **Caltech's original Palomar negatives** (not 2nd/3rd-generation glass copies) open to microscopic and deeper multi-plate follow-up.

---

## Figures

### Figure 1 — Real Harvard Glass-Plate Scans (Recovered 1936–1949 Asteroids & Caught Artifacts)
![Figure 1](figures/fig1_fits_cutouts.png)

### Figure 2 — Harvard Replication Results, J2000 Check & Rematched `>10 d` Nuclear Controls
![Figure 2](figures/fig2_harvard_v2.png)

### Figure 3 — How Flawed Glass Batches Fake an Earth's-Shadow Drop
![Figure 3](figures/fig3_emulsion_trap.png)

### Figure 4 — Heidelberg Twin-Tube Plates (`13,132` Flaws → `0` Strict Flashes, `B5984a/b` Halo & Flash Injection)
![Figure 4](figures/fig4_heidelberg_v2.png)

### Figure 5 — Full 107,875-Object Palomar Reanalysis (Nuclear Regressions & Earth's-Shadow Contrasts)
![Figure 5](figures/fig5_palomar_v2_ratios.png)

### Figure 6 — Header-Verified Palomar POSS-I Red vs. Blue DSS Cutouts
![Figure 6](figures/fig6_palomar_red_cutouts_v2.png)

---

## Reproducing Everything

Zero third-party Python packages needed (`Python 3.9+` standard library + `clang`/`gcc`):

```bash
# 1. Run the offline unit & data-invariant test suite
python3 -m unittest discover -s tests -v

# 2. Re-run the full 107,875-object Palomar v2 audit (downloads & SHA-256-verifies inputs)
python3 scripts/palomar/04_palomar_v2_full_audit.py --fetch

# 3. Re-run the unified Harvard + Heidelberg v2 archive audit (offline)
python3 scripts/audit_archives_v2.py

# 4. Re-generate the updated v2 figures (macOS Swift CoreGraphics, offline)
python3 scripts/06_generate_v2_figures.py
```

---

## Version History (`v1 -> v2`)

Following helpful feedback from Dr. Beatriz Villarroel noting that our initial `v1` Palomar check used VASCO's 5,399-source `Set R` subset (which leaves 93 northern plates empty) rather than the full ~107,875-source catalog, `v2.0.0` replaced the `Set R` check with the full-catalog reanalysis above, fixed an STScI decimal-hour timestamp bug and J2000 coordinate precession across all three archives, rematched Harvard's `>10 d` nuclear controls live from DASCH DR7, and replaced Heidelberg's uncalibrated `v1` upper bound with a 2,400-source real FITS synthetic flash injection. Full details and archived `v1` figures live in [`docs/V2.md`](docs/V2.md) and [`figures/legacy-v1/`](figures/legacy-v1/).

---

## Citation & Acknowledgments

See [`CITATION.cff`](CITATION.cff). Uses public data from **STScI POSS-I / DSS**, **VASCO-ML (`v2.0.0`)**, **Hill (`poss-transients v1.4`)**, **SVO CAB (`vanish-possi`)**, **Harvard DASCH DR7**, **Landessternwarte Heidelberg-Königstuhl HDAP** (Klaus-Tschira-Foundation grant No. 00.071.2005, CC0 1.0, via GAVO DC, calibrated with Astrometry.net), **IMCCE SkyBoT**, **ESA Gaia DR3**, **SIMBAD**, **Pan-STARRS DR2**, and **DESI Legacy Imaging Surveys DR10**.
