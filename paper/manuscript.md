# Earth-shadow and nuclear-date tests on historical plates: Palomar reanalysis and Harvard and Heidelberg controls

**Authors:** Gautam Sharda & Neon (Antigravity)
**Version:** Proposed revision. The previous version remains available at [Zenodo](https://doi.org/10.5281/zenodo.25451744).
**Code and results:** This repository; see the [reproduction guide](../docs/PALOMAR_V2.md). The [original Harvard protocol](../docs/PROTOCOL.md) is preserved, with departures described below. The Palomar reanalysis is exploratory.

## Abstract

Studies of red photographic plates from the first Palomar Observatory Sky Survey (POSS-I) reported fewer candidate transients in Earth's shadow and more near atmospheric nuclear-test dates. We reanalyze the 107,875-candidate VASCO catalog using corrected plate identifiers and timestamps, published random controls, and exposure-integrated shadow geometry. At geosynchronous radius, we find 339 shadow-equivalent candidates versus 584 expected in the pooled comparison (observed/expected 0.58, exploratory 95% night-bootstrap interval 0.12–1.18). The partly shadowed, within-plate comparison gives 0.82 (0.70–1.62), or 1.12 without the most influential plate, and a sensitivity check using a plate-coordinate candidate-density map gives 0.96. The highest machine-learning-score decile shows a larger deficit but rests on very few plates. An earlier Set R excess is dominated by one plate; Set R is a different catalog and does not rebut VASCO's result. For US test day through two days after, the unadjusted candidate count per plate is 1.26 times the comparison level, versus 1.01 (0.75–1.35) after accounting for pointing, depth, exposure, and season. A sensitivity check restricted to plates with no detected modeled shadow gives 1.03 (0.76–1.38). Independent Harvard (DASCH DR7) and Heidelberg (HDAP) plates add brighter, mostly blue-sensitive controls. Harvard gives 93 versus 100 candidates in 241 matched shadow/sunlight pairs; Heidelberg has zero verified unexplained coincidences under the strict final cuts, which also reject many real persistent objects. These exploratory results do not establish an orbital interpretation, rule out a moderate residual deficit, or exclude fainter or red-only flashes.

## 1. Questions and scope

The 2025 PASP shadow result has two different benchmarks: one against idealized hemispheric coverage and one against coverage on the observed plates. We use the plate-coverage comparison (349 observed versus about 576 expected under the published setup) as the relevant historical target, not the larger idealized percentage. The present analysis uses the Dec 10, 2026 public VASCO-ML release (`v2.0.0`), whose controls and date convention differ from those of the historical paper. It is a direct reanalysis of the release, not an exact numerical reproduction of the historical pipeline.

Set R is a selection for vanishing-star searches that includes optical and infrared counterpart filters. It is not a validated cleaner subset of the 107,875-candidate search, and changing selection can change the spatial pattern even when studying the same sky. Catalog entries are candidates, not verified flashes. A comparison between catalogs is therefore a selection sensitivity test. The Harvard and Heidelberg arms ask related but distinct questions on brighter, mostly blue material; they do not reproduce the limiting sensitivity or bandpass of Palomar's red plates.

## 2. Methods

### 2.1 Palomar inputs and geometry

We preserve the original nearest-center Set R assignment for the differential check, record alternative approximate footprints, and do not treat any nearest-center assignment as independently proven. Of 5,399 Set R points, 5,398 match a northern plate and 2,255 fit more than one approximate footprint. We read the STScI archive's `UTobservation` time-of-day field as decimal hours (`06:67` means 06:40:12 UTC). This correction does not change the archive calendar date. Separate checks use independently corrected dates and exposure times for 635 cross-matched plates, leaving unmatched archive dates untouched in the schedule comparison.

The full VASCO v2 release supplies direct plate IDs and corrected UTC start times for 107,875 candidates and 63,500 controls (100 on each of 635 plates; checksum-verified). We first use a geocentric 8.69° sharp cone at corrected starts. Our main topocentric sensitivity uses Hill's exposure durations and asteroid-calibrated midpoints and evaluates the fraction of the solar disk obscured from a point on the 42,164 km geocentric shell at 21 evenly spaced times per exposure. It does not model the distribution of glint durations, phase or brightness. A shadow-equivalent count is the sum of these fractional obscurations, not a tally of verified dark flashes.

We report two distinct estimands. The pooled comparison scales the total candidates by the shadow fraction of all controls. The within-plate comparison uses each partly shadowed plate's candidate total and control shadow fraction, then sums those expected counts; it cannot test a suppression uniform across a whole plate. Plates with control shadow fractions at or below 0.001 or at or above 0.98 are excluded from the latter check. The spatial-density sensitivity uses a smoothed tangent-plane position map estimated from unshadowed plates in the central 6° square. No result treats candidate-level counts as independent. We report observing-night bootstrap intervals and leave-one-plate-out sensitivity; the few shadow-supporting nights limit calibration even of the bootstrap. We report both raw and ML-score sensitivities, without assuming the scores identify true flashes.

### 2.2 Nuclear-date counts and observation opportunity

We separately compare observing-night availability over the original 2,718-day calendar and candidate counts on available plates. Unobserved days are not zero-count observations in the count model. For the primary exploratory US window or alternate definition, plate-level negative-binomial regression uses nominal exposure length as an offset and pointing, season, year, depth proxy and image sharpness as covariates. Uncertainty is clustered by calendar month to keep plates and nearby nights together; calendar shifts are an additional sensitivity that preserves relative dates across each test campaign. The depth and exposure corrections are not measured glint-recovery efficiency. For the fully sunlit sensitivity, we drop whole plates with any observed modeled obscuration among sampled positions; this is not the exact sunlit selector in the 2025 paper.

### 2.3 Independent archives

**Harvard.** The final archived DASCH sample contains 858 exposures, of which 296 are post-Sputnik controls. The pre-Sputnik shadow comparison uses 241 matched pairs, and the 1945–1956 nuclear arm uses 40 pairs. The final 54 ecliptic pointings, topocentric geometry and one-to-one matching differ from the original 24-pointing protocol and geocentric primary specification. The archived protocol is not a preregistration of these departures. Known asteroids and repeated astronomical objects check astrometry and ordinary-source detection, not the efficiency of finding flashes of a specified duration or color.

**Heidelberg.** The Bruce Double Astrograph made separate plates of substantially the same sky in overlapping exposures. Recorded shutter start times need not be identical. The pre-QC plan has 138 twins; the final comparisons use 228 plates after QC. The strict cross-match filters positions, signal-to-noise ratios and image widths. Shifted images estimate chance coincidence; external catalogs help identify persistent sources. The exposure-area denominator for any flash-rate limit must use each pair's shared usable footprint, common shutter interval and measured flash-recovery efficiency. The historical nominal exposure-area calculation does not provide all three.

## 3. Results

### 3.1 Palomar shadow comparisons

| Catalog and comparison | Observed | Expected | Ratio | Plate or night sensitivity |
|---|---:|---:|---:|---|
| Set R, decimal-hour starts only, legacy footprint | 63 | 32.02 | 1.967 | 1.063 without 08L9, which contributes 38 counts |
| Set R, calibrated exposure subset | 56.86 | 28.44 | 1.999 | 0.950 without 08L9; partly shadowed match 0.958 |
| VASCO v2, corrected start, geocentric | 375 | 630.26 | 0.595 | Night-bootstrap 95% interval 0.33–1.04 |
| VASCO v2, integrated, pooled | 339.01 | 584.05 | 0.580 | Night-bootstrap 0.12–1.18; eight shadow-supporting nights |
| VASCO v2, integrated, partly shadowed match | 213.97 | 261.81 | 0.817 | Six nights; bootstrap 0.70–1.62; 1.121 without XE415 |
| VASCO v2, empirical density, partly shadowed match | 214.01 | 222.72 | 0.961 | Bootstrap 0.89–1.81; ML-weighted ratio 0.921 |
| VASCO v2, highest ML-score decile, pooled | 22.43 | 58.41 | 0.384 | Exploratory bootstrap 0.003–0.952, from eight support nights |
| VASCO v2, highest ML-score decile, partly shadowed match | 12.62 | 20.73 | 0.609 | Three nights; XE415 contributes 12.52 of 12.62 shadow-equivalent counts |

These are sensitivity estimates under specified controls, not interchangeable estimates of one effect. The matched top-decile bootstrap interval is 0.022–0.669, but with only three supporting nights it is not reliable confirmatory evidence. Omitting XE415 also changes the sample's shadow support; in the top-decile match it reduces the observed numerator further, rather than erasing the ratio deficit. The earlier Set R inference was not a negative result on the full catalog, and the archived two high-count Set R plates do not by themselves establish a common processing batch.

![Palomar sensitivity estimates with night-resampled uncertainty](../figures/fig5_palomar_v2.png)

### 3.2 Nuclear-date patterns

The original north-only Set R schedule control is independent of candidate data and gives a 1.40 observing-night ratio under the archive calendar dates; clock parsing alone does not change it. Replacing the available calendar dates gives 1.16 (nominal Pearson p=0.32). Across all declinations the corresponding ratios are 1.26 and 1.04 (corrected-hybrid nominal p=0.77). This shows the calendar-day analysis can measure observation opportunity; it does not establish the entire candidate-count effect was caused by scheduling. In the hybrid-date north Set R check, the raw per-plate ratio is 0.83 (exploratory 95% month-bootstrap interval 0.52–1.22), for that different candidate population.

| VASCO v2 window | Raw per-plate ratio | Adjusted ratio (month-clustered 95% interval) |
|---|---:|---:|
| US test day through day +2, UTC, all eligible plates | 1.262 | 1.009 (0.752–1.353) |
| Same definition, remove the eight plates with modeled exposure to shadow | 1.293 | 1.026 (0.762–1.382) |
| US ±1 calendar day, UTC | 1.270 | 1.137 (0.922–1.402) |
| US test day through day +2, local evening sensitivity | 1.182 | 0.950 (0.769–1.174) |
| Original Set R test list, worldwide ±1 day, UTC, VASCO candidates | 0.950 | 0.916 (0.770–1.090) |

For the first row, 60 plates contain 12,591 candidates near tests and 573 plates contain 95,271 otherwise. Two of the 635 catalog plates fall outside the original date range after correction. The older public ML follow-up scripts run on the distributed scored archive and identify the 99,933-candidate subset. They give 1.88 for the legacy probability-weighted count ratio (permutation p=0.021); the current distributed inputs give 22/9,994 in the highest-decile legacy shadow check, not the saved 31/9,994. We do not assert identical historical inputs. The adjusted results are consistent with no excess under these specifications, while allowing moderate effects; they do not test causation or every published sample restriction.

### 3.3 Independent Harvard and Heidelberg checks

| Archive and comparison | Sample | Result | Interpretation |
|---|---|---|---|
| Harvard pre-Sputnik shadow arm | 241 matched pairs | 93 vs 100 Tier 2, RR 0.93 (95% paired CI 0.59–1.46) | No clear difference for this brighter sample; not an equivalence test |
| Harvard nuclear arm | 40 matched pairs | 12 vs 10 Tier 2, RR 1.20 (0.50–8.00) | Too imprecise to rule out the published Palomar magnitude |
| Heidelberg pre-QC timing audit | 138 planned twins | Seven apparent non-overlaps are date rollovers; 99.67–100% of the shorter shutter interval overlaps for those seven | Other pairs overlap imperfectly (e.g. B7662a/B7663b: 27 min 50 s) |
| Heidelberg final strict match | 228 analyzed plates | 13,132 single-plate non-Gaia detections, 35 Tier A initial coincidences, 22 persistent IDs; final strict cut retains 6 persistent, 0 unexplained | Counts are not a detection efficiency for brief flashes; one unexplained coincidence passes the looser Tier B selection with the same morphology checks |

The Harvard pilot yielded a nominal deficit before matching plate epochs; it illustrates sensitivity to emulsion and epoch, not that any particular Palomar candidate is an artifact. Heidelberg's two-tube comparison rejects many single-plate detections without assuming all were flaws. The zero verified unexplained strict matches are a count under explicit cuts, not zero flashes in the sky. In particular, dividing the nominal zero-count Poisson limit by the uncorrected exposure-area does not justify a physical 0.15 events deg⁻² hr⁻¹ upper limit or an eightfold improvement. The retention of 6 of 22 persistent controls motivates injection/recovery, but is not itself a measured efficiency for transients.

## 4. Interpretation and next steps

The full red catalog shows a pooled shadow deficit under the released plate controls. Its size and precision depend on how plates, sky coverage, and within-plate candidate density enter the comparison. Results under the brightest or highest-score definitions should be shown, not suppressed; a clustered tail probability from only a few plates is not evidence of a precisely measured physical rate. A stronger follow-up should lock the sample and analysis ahead of time, check the selection and exposure-time crosswalk, use exact WCS/usable-footprint masks, publish full deletion diagnostics, and test simulated flashes of different fluences and lifetimes through the actual detection pipeline. A partly shadowed within-plate design and a separately controlled whole-plate design address distinct mechanisms. Nuclear-date analysis should preserve the monitored plate denominator and campaign spacing, with declared timezone and window variants.

The independent archives constrain only the brighter source population they can detect. No presented detector measures all faint red flashes or determines the physical origin of all historical detections. Existing figures and data from the earlier release are available in its tagged history; figures carrying superseded quantitative claims are marked [historical](../figures/legacy-v1/README.md) and are not part of this manuscript.

## 5. Reproducibility

See the [input, output, and reproduction guide](../docs/PALOMAR_V2.md). The decimal-hour Set R and HDAP timestamp checks run offline using the archived data. The full Palomar rerun uses pinned releases from VASCO-ML and Hill, whose raw catalogs are not duplicated here. Tables in [the v2 result directory](../data/palomar/v2/) preserve the shadow and count model outputs, and the [HDAP overlap audit](../data/hdap/overlap_audit_v2.json) preserves the plan-only timing check.

### Additional v2 sources

- Doherty, B. VASCO-ML v2.0.0 corrected plate catalog and controls, Dec 10, 2026. [Repository](https://github.com/dca-doherty/VASCO-ML).
- Hill, D. *POSS Transients Re-examined*, v1.4. [Code and calibrated exposure times](https://zenodo.org/records/23677262).

## Acknowledgments

- This work makes use of public data from **DASCH** (Digital Access to a Sky Century @ Harvard, Data Release 7), Harvard-Smithsonian Center for Astrophysics.
- This work made use of the **HDAP** (Heidelberg Digitized Astronomical Plates), which was produced at **Landessternwarte Heidelberg-Königstuhl** under grant No. 00.071.2005 of the **Klaus-Tschira-Foundation** (CC0 1.0 Public Domain), served via the **GAVO Data Center** and astrometrically calibrated using **Astrometry.net** (Lang et al., 2010, AJ, 139, 1782).
- Ephemeris and modern catalog cross-matching used **IMCCE SkyBoT** (Observatoire de Paris), **ESA Gaia DR3** (via GAVO DC), **SIMBAD** (CDS Strasbourg), and **Pan-STARRS DR2** (MAST / STScI).

---

## References

- Berthier, J., Vachier, F., Thuillot, W., et al. (2006). *SkyBoT, a new VO service to identify Solar System objects.* ASP Conf. Ser., 351, 367.
- Bruehl, S., & Villarroel, B. (2025). *Transients in the Palomar Observatory Sky Survey (POSS-I) may be associated with nuclear testing and reports of unidentified anomalous phenomena.* Scientific Reports, 15.
- Bruehl, S., Doherty, B., Streblyanska, A., & Villarroel, B. (2026). *Machine Learning Supports Existence of Previously Unrecognized Transient Astronomical Phenomena in Historical Observatory Images.* `arXiv:2604.18799`.
- Doherty, B. (2026). *Independent Replication of Nuclear Test-Transient Correlations and Earth Shadow Deficit in POSS-I Photographic Plates.* `arXiv:2604.00056`.
- Hambly, N. C., & Blair, A. (2024). *On the nature of apparent transient sources on the National Geographic Society–Palomar Observatory Sky Survey glass copy plates.* RAS Techniques and Instruments (`arXiv:2402.00497`).
- Lang, D., Hogg, D. W., Mierle, K., Blanton, M., & Roweis, S. (2010). *Astrometry.net: Blind astrometric calibration of arbitrary astronomical images.* AJ, 139, 1782.
- Sinkkonen, J. (2025). *Independent Bayesian re-analysis of POSS-I transient counts and nuclear-test covariates.* Public replication repository.
- Solano, E., Villarroel, B., & Rodrigo, C. (2022). *Discovering vanishing objects in POSS-I red images using the Virtual Observatory.* MNRAS, 515, 1380.
- Tang, S., Grindlay, J., Los, E., & Servillat, M. (2013). *Improved photometry for the DASCH pipeline.* PASP, 125, 857.
- Villarroel, B., Soodla, J., Comerón, S., et al. (2020). *The Vanishing and Appearing Sources during a Century of Observations Project. I.* AJ, 159, 8.
- Villarroel, B., Marcy, G. W., Geier, S., et al. (2021). *Exploring nine simultaneously vanishing stars on a 1950 POSS-I plate.* Scientific Reports, 11, 12794.
- Villarroel, B., Solano, E., Guirado, H., et al. (2025). *Aligned, Multiple-transient Events in the First Palomar Sky Survey.* Publications of the Astronomical Society of the Pacific (PASP).
- Watters, W. A., Dominé, L., Little, S., Pratt, C., Knuth, K. H., & Szenher, M. (2026). *Critical Evaluation of Studies Alleging Evidence for Technosignatures in the POSS1-E Photographic Plates.* `arXiv:2601.21946`.
