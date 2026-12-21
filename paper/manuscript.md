# A Three-Archive Pre-Sputnik Audit of the Earth's-Shadow Transient Deficit and Nuclear-Test Correlation Across Palomar (POSS-I), Harvard (DASCH DR7), and Heidelberg Simultaneous Twin-Tube (HDAP) Glass Plates (Version 2)

**Authors:** Gautam Sharda (`me@gautamsharda.com`) & Neon (Antigravity, Google DeepMind)  
**Zenodo Preprint Concept DOI:** `10.5281/zenodo.25451744` (`https://doi.org/10.5281/zenodo.25451744`)  
**Short Title:** Three-Archive Pre-Sputnik Shadow & Nuclear Audit — v2 Full-Catalog Reanalysis & Forensics  
**Repository & Data:** `https://github.com/GautamSharda/dasch-pre-sputnik-replication` — Complete zero-dependency reproduction pipeline (`Python 3.9+` standard library + two single-file C99 utilities), SHA-256-pinned input manifests, verified CSV/JSON tables, FITS scan cutouts, DSS scans, and simultaneous twin-plate pixel stamps.  
**Protocol & Revision Provenance:** Original Harvard pre-registration preserved unmodified in [`docs/PROTOCOL.md`](../docs/PROTOCOL.md); complete `v1.0.2 -> v2` errata, withdrawals, and exploratory Palomar full-catalog methodology documented in [`docs/V2.md`](../docs/V2.md).

---

## Abstract

Studies of digitized Palomar Observatory Sky Survey I (POSS-I, 1949–1957) red (`103a-E`) glass-plate copies have reported two pre-Sputnik optical-transient anomalies: (i) a $\sim 65\text{–}68\%$ deficit of star-like single-epoch detections inside Earth's geometric shadow at geosynchronous altitude (Villarroel et al., 2025), and (ii) a $1.45\text{–}3.98\times$ excess of detections near atmospheric nuclear-weapons tests (Bruehl & Villarroel, 2025; Doherty, 2026; Bruehl et al., 2026). Subsequent re-analyses of the POSS-I catalog have sharply diverged (Watters et al., 2026; Doherty, 2026; Hill, 2026; Busko, 2026a, 2026b).

In `v1.0.2` of this work, we paired two independent original-negative surveys—Harvard DASCH DR7 (858 matched exposures) and Heidelberg HDAP simultaneous twin-tube plates (228 clean plates)—with a preliminary Palomar audit based on VASCO's publicly downloadable `Set R` subset ($N = 5{,}399$). Following constructive feedback from Dr. Beatriz Villarroel noting that `Set R` is a multi-wavelength subset rather than the full $\sim 107{,}875$-source POSS-I transient catalog, together with an internal audit of our own code and figures, **this `v2` revision formally withdraws our `v1.0.2` Palomar `Set R` headline claims (`+79%` shadow excess, un-area-normalized radial gradient, and a mislabeled `08RS/XE472` cutout) and our uncalibrated Heidelberg upper bound (`0.148 deg⁻² hr⁻¹`, `8.2×` tighter)**, replacing them with an exhaustive, SHA-256-pinned full-catalog Palomar reanalysis and deeper forensic audits of both independent archives:

1. **Archive 1 — Full-Catalog Palomar POSS-I Exploratory Reanalysis (`VASCO-ML v2.0.0`, $N = 107{,}875$ candidates, $63{,}500$ controls across 635 northern plates; Hill 2026 `v1.4` asteroid-calibrated midpoints, durations, depth, FWHM, dust, and US shot times):**
   - **Why `Set R` Reversed Sign:** Only `1,874 / 5,399` (`34.7%`) of `Set R` rows lie within $1''$ of `VASCO-ML v2.0.0`, `93/645` northern plates are empty in `Set R` (creating a large multi-wavelength sky hole), `2,255` fall inside overlapping plate boxes, and `38.5%` lie at $|b| < 18^\circ$ vs. `14.8%` in `v2.0.0`.
   - **Earth's-Shadow Contrasts (J2000 21-bin Exposure-Integrated Solar-Disc Geometry):** Across all 635 plates, the pooled ratio is **`0.580`** (`338.61 / 583.61`, night-bootstrap 95% CI `[0.120, 1.217]`, supported by just 8 plates on 8 nights). Omitting two sparsely populated Taurus–Perseus plates—`XE472` ($N=13$, $E(B-V)=0.395$) and `XE532` ($N=12$, $E(B-V)=0.258$)—moves the pooled ratio to **`0.928` (`[0.636, 2.721]`)**. Checking **9 unshadowed neighbor plates within $9^\circ$** of `XE472`/`XE532` yields a **median $N = 18$** (`7/9` have $N \le 35$, vs. survey median `131` and mean `169.9`), confirming that low counts in `XE472`/`XE532` reflect regional Taurus–Perseus sparsity rather than Earth's shadow. Within-plate comparison on the 6 resolved partial-shadow plates gives **`0.817` (`[0.704, 1.633]`)** (reversing to **`1.122`** without `XE415`), and a frozen-support central $6^\circ \times 6^\circ$ gnomonic density ladder progresses monotonically from **`0.842`** (cropped controls) to **`0.913`** (uniform grid) to **`0.949` (`[0.859, 1.710]`)** under an empirical plate-density surface ($\sigma=2$; $\sigma=1\text{–}3$ gives `0.948–0.951`), squarely inside the interquartile range of a **1,000-draw J2000 placebo-shadow cross-validation** (`median = 0.994`, IQR `[0.923, 1.062]`, 95% band `[0.733, 1.211]`). Top-decile ML candidates (`D9`, `prob >= 0.7804`, $N = 10{,}788$) show lower raw pooled ratios (`0.383 [0.003, 0.982]`, within-plate `0.645 [0.049, 2.931]` across only 4 plates / 90 objects), but exhibit **extreme plate-level hyper-clustering (`Fano factor = 171.6×`, `175/635` plates have zero `D9` rows, top 5 plates carry `25.2%` of `D9`)**, reflecting plate-level aggregate classifier features.
   - **Atmospheric Nuclear-Test Timing (633 Pre-Sputnik Plates, 1949–1957):** Reconstructing all `2,718` published daily totals exactly (`107,862` rows), the binary calendar ratio (`1.447 [0.912, 2.030]`) is largely mirrored by Palomar's STScI dome-open schedule (`1.430 [0.900, 2.009]`, dropping to `1.173 [0.707, 1.692]` after date calibration; `1.042` across all 937 log plates), while the conditional observing-day binary ratio is identically `1.000`. Across all 6 US/worldwide nuclear windows (`0–2 d`, exact `0–72 h`, `±1 d`, `PST 0–2 d`, `site-date 0–2 d`, `published ±1 d`), **every month-clustered Negative Binomial (NB2) specification spans unity**: e.g., `US 0–2 d` adjusted IRR **`1.009` (`[0.748, 1.360]`, shifted-calendar placebo $p = 0.81$)**, direct **sunlit-only (625 plates) NB2 `1.026` (`[0.757, 1.389]`)**, `US 0–72 h` **`0.957` (`[0.780, 1.173]`, $p = 0.91$)**, `US ±1 d` **`1.137` (`[0.918, 1.407]`, $p = 0.31$)**, and `worldwide ±1 d` **`0.931` (`[0.784, 1.105]`)**. The lone borderline regression cell (`US ±1 d` Poisson `year_factors` = `1.247 [1.003, 1.551]`) crosses `1.0` when omitting March 1955 (`1.328 [0.976, 1.809]`) or 5 of 8 individual US test campaigns. All 5 multi-day date corrections are audited (`3` doubly confirmed; flipping the `2` label-vs-log disputed plates `XE098`/`XE128` shifts NB2 by $\le 0.003$).

2. **Archive 2 — Harvard College Observatory DASCH DR7 (858 Clean Matched Exposures, 14 Telescopes, 1935–1989; Pre-Sputnik Bright Blue Validation + `v2` Forensics & Live `>10 d` Nuclear Rematch):**
   - Pre-Sputnik 3D topocentric shadow (Arm 1, $N = 241$ unique-night matched pairs, $m_{\lim} = 15.0\text{–}18.2$, ATLAS stars balanced at `8,725 vs 8,901`, `RR = 0.980`) yields **no bright blue Earth's-shadow deficit**: asteroid-subtracted Tier 2 **`93 vs 100` (`RR = 0.930 [0.588, 1.470]`, exact paired $p_{\mathrm{def}} = 0.395$)**, holding across deep subsets ($m_{\lim} \ge 16.5$, $N = 56$: `37 vs 39`, `RR = 0.949`), strict protocol airmass gap $\le 0.35$ (`88 vs 99`, `0.889`), narrow FWHM `0.55–1.85×` (`84 vs 81`, `1.037`), and **J2000-precessed strict all-5-epoch umbra** (`18/241` boundary pairs removed; $N = 223$: **`82 vs 98`, `RR = 0.837 [0.516, 1.340]`, $p_{\mathrm{def}} = 0.245$**).
   - Raw-cache forensics across all `607` planned pairs prove **`0` pairs** were dropped by `T2_starlike > 10` (all 27 non-WCS drops were genuine vector-shift double exposures).
   - Auditing Arm 3 (1945–1956 nuclear windows, $N = 40$) revealed that `5` quiet controls sat `8–10 d` from a detonation (`>7 d` coded vs. `>10 d` described); dropping them yields `8 vs 2` (`RR = 4.00 [0.67, 11.0]`, $p_{\mathrm{exc}} = 0.125$) because control `b70929` (`T2 = 7`) is lost. Fetching **12 fresh `platephot` JSONs live from DASCH DR7** cleanly replaced 4 of 5 controls with strict `>10 d` plates (`45–250 d` gaps), yielding **$N = 39$ rematched pairs (`935 vs 918` stars, `RR = 1.019`): Tier 2 `12 vs 10` (`RR = 1.200 [0.222, 10.000]`, exact $p_{\mathrm{exc}} = 0.467$)**—confirming no statistically significant nuclear excess while illustrating extreme single-plate fragility (`rb14964` carries `T2 = 7`).

3. **Archive 3 — Heidelberg Observatory HDAP Simultaneous Twin-Tube Survey (228 Clean Bruce Double Astrograph Plates, 1920–1957; Exact Exposure Audit, `B5984a/b` Resolution & 2,400-Source Real FITS Flash Injection):**
   - Auditing shutter rollovers (`7/138` planned twins, `0` zero-overlap, `0` nuclear window changes), J2000 precession (`7/50` shadow twins shift at start epoch only; all `50/50` remain in umbra at mid and end), and exact circular bright-star-halo masking yields exact simultaneous unmasked exposures of **`19.995 deg²·hr` (shadow)** and **`20.181 deg²·hr` (sunlit)** (and `1.084` vs. `0.968 deg²·hr` in the nuclear arm).
   - Twin-tube coincidence eliminates `99.7%` of `13,132` single-plate non-Gaia dots down to `35` strict Tier A matches (`12` shadow vs. `15` sunlit, `RR = 0.800 [0.273, 2.600]`, $p_{\mathrm{def}} = 0.428$; nuclear `2 vs 6`, $p_{\mathrm{exc}} = 1.000$; empirical shifted random background `22.2`). Of `22` verified Pan-STARRS persistent stars, only `6/22` (`27.3%`) survive our post-hoc strict cut (`14` fail `FWHM >= 0.60×`, `10` fail `sep <= 2.5"`, `1` fails `SNR ratio`).
   - Direct visual inspection of raw Plate A/B stamps alongside **Legacy Survey DR10** and unfiltered Pan-STARRS DR2 resolves the sole deep Tier B survivor (**`B5984a_B5985b`**, `16.637906°, +6.699596°`, in-shadow): center sky is empty, and the detection sits on the **unmasked photographic halo shoulder of `Gaia DR3 2576580327166267136` ($B_P = 12.86$, $17.6''$ away, outside our $B_P < 10.5$ mask)**.
   - **2,400-Source Real FITS Synthetic Flash Injection & Recovery** onto archived Bruce twin FITS cutouts (`B5113a/B5114b` & `B7807a/B7808b`, run end-to-end through `extract_fits.c` + Gaia WCS + exact cuts) proves that our strict post-hoc cuts achieve **`89–92%` recovery for bright full-PSF (`1.0×`) tracked flashes at `SNR >= 10`** (yielding a calibrated 95% upper bound of **`<= 0.16–0.19 deg⁻² hr⁻¹`** specifically for full-PSF `SNR >= 10` events), drop to `26%` for `0.70×` PSF flashes at `SNR ~ 9`, and achieve **`0.0%` (`0/160`) for crisp sub-second `0.45×` brief glints** that escape guiding blur—quantitatively validating why the uncalibrated `v1.0.2` bound is withdrawn.

Together, the three archives show that: (i) on the full 107,875-source Palomar catalog, neither the Earth's-shadow deficit nor the nuclear-test correlation remains statistically distinguishable from unity once regional sky sparsity, within-plate spatial structure, plate-level overdispersion, and calendar/pointing covariates are accounted for (though low-power pooled contrasts remain sensitive to a handful of sparse fields); and (ii) 1,086 independent bright/blue original glass negatives show no pre-Sputnik shadow deficit or nuclear excess. A strictly faint ($R \approx 18\text{–}20$) or red-only population on original Caltech POSS-I negatives remains outside the reach of these shallower blue archives and warrants direct microscopic and deeper multi-plate follow-up.

---

## 1. Introduction & `v1.0.2 -> v2` Scope

The Vanishing & Appearing Sources during a Century of Observations (VASCO) program cataloged single-epoch star-like sources on digitized pre-Sputnik Palomar Observatory Sky Survey I (POSS-I, 1949–1957) red (`103a-E`, $R \lesssim 20.0$) glass-plate copies absent from modern CCD surveys (Villarroel et al., 2020, 2021; Solano et al., 2022). Two statistical claims on the resulting $\sim 107{,}875$-source catalog drew widespread attention:

1. **Earth's-Shadow Deficit (Villarroel et al., 2025, *PASP*):** A reported $\sim 65\text{–}68\%$ deficit of transient detections inside Earth's geometric shadow at geosynchronous altitude ($r_{\mathrm{GEO}} = 42{,}164\text{ km}$), proposed as a signature of solar glints off pre-Sputnik reflective objects in high Earth orbit.
2. **Atmospheric Nuclear-Test Association (Bruehl & Villarroel, 2025, *Scientific Reports*; Bruehl et al., 2026, `arXiv:2604.18799`):** A reported excess of detections within $\pm 1\text{ day}$ of 1949–1957 atmospheric nuclear detonations.

Subsequent independent examinations of POSS-I reached sharply divergent conclusions:
- **Hambly & Blair (2024)** microscopically inspected Royal Observatory Edinburgh POSS-I glass contact copies scanned by SuperCOSMOS, showing that 2nd/3rd-generation copies carry abundant star-like emulsion pinholes and bubbles that reproduce identically across independent scanners.
- **Watters, Dominé, Little, Pratt, Knuth, & Szenher (2026, `arXiv:2601.21946`)** argued that uniform-sky shadow expectations fail due to spatial inhomogeneity and plate-edge structure, and that nuclear-test timing loses significance after controlling for observing schedule.
- **Doherty (2026, `arXiv:2604.00056`)** re-analyzed the VASCO processed POSS-I catalog and reproduced the pooled shadow deficit and daily/regression nuclear signals.
- **Hill (2026)** derived asteroid-calibrated exposure midpoints, durations, completeness, FWHM, and reddening across all 635 represented northern POSS-I `E` plates (`donalhill/poss-transients`), showing that unadjusted calendar tests and pooled shadow contrasts are sensitive to plate timing, pointing, and regional sky structure.
- **Busko (2026a, 2026b)** analyzed pre-Sputnik Hamburg Observatory plates (`APPLAUSE`) and demonstrated that optical coma/vignetting and faint plate artifacts can generate star-like single-plate transients with non-uniform radial distributions.

### Summary of `v1.0.2 -> v2` Corrections and Withdrawals
Following Dr. Beatriz Villarroel's prompt review of our `v1.0.2` draft (highlighting that `Set R` is not the 107,875-source catalog analyzed in the 2025 papers and pointing us to VASCO's July 2026 replication notes) and a comprehensive code-and-data audit across all three archives, **`v2` explicitly withdraws or corrects six items from `v1.0.2`**:

| Item from `v1.0.2` | Issue Identified in `v2` Audit | Resolution in `v2` |
|---|---|---|
| Palomar `Set R` `+79%` shadow reversal | `Set R` ($N=5{,}399$) is a multi-wavelength subset missing `93/645` northern plates (`34.7%` overlap with `VASCO-ML v2.0.0`). | **Withdrawn** as a test of Villarroel et al. (2025); replaced with full 107,875-source reanalysis (`Section 3.1`). |
| Palomar `Set R` `1.43×` radial density | Computed counts per radial bin without dividing by annular plate area (`r > 2°` vs `r <= 2°`). | **Withdrawn**; replaced with exact gnomonic $60 \times 60$ empirical plate-density modeling (`Section 3.1.2`). |
| Palomar STScI clock parsing (`06:67` $\to$ `07:07`) | STScI `SurveyPlateList.txt` encodes decimal hours as `HH:MM` (e.g., `06:67` = `06.67 hr` = `06:40 UT`), not minutes. | **Fixed** in `02_audit_palomar_setR.py` and calibrated against Hill (2026) midpoints in `04_palomar_v2_full_audit.py`. |
| Palomar Figure 5C cutout `SU_SetR_1` | Hardcoded target `(49.95, +12.44)` landed on plate `08RS/XE472` (`98.5%` obscured), not a sunlit control. | **Corrected** in `data/palomar/v2/cutouts.csv` and new **Figure 6**; legacy Figure 5 archived in `figures/legacy-v1/`. |
| Un-precessed Meeus Sun/observer vectors | Equinox-of-date solar/observer vectors compared directly against J2000 catalog coordinates ($\sim 0.6^\circ\text{–}0.7^\circ$ drift in 1950s). | **Fixed** with IAU 1976 Lieske J2000 precession in `v2_shadow_geom.c` (verified to `0.04%` vs. Astropy GCRS) and audited on Harvard (`18/241` boundary shifts) & Heidelberg (`7/50` start-epoch shifts). |
| Heidelberg `0.148 deg⁻² hr⁻¹` (`8.2×` tighter) bound | Omitted post-hoc cut completeness (`6/22 = 27.3%` on persistent stars; `0%` on brief `0.45×` glints) and used listed min durations rather than exact unmasked shutter overlap. | **Withdrawn**; replaced with exact unmasked overlap (`20.181 deg²·hr`), `B5984a/b` halo proof, and 2,400-source real FITS synthetic flash injection curves (**Figure 4C**). |

---

## 2. Methods

### 2.1 Zero-Dependency J2000 Exposure-Integrated Shadow Engine (`v2_shadow_geom.c`)
All `v2` shadow computations use a compiled C99 geometry engine (`scripts/palomar/v2_shadow_geom.c`, zero external dependencies) implementing:
- Meeus (Ch. 25) solar ecliptic longitude and nutation/aberration transformed to equatorial coordinates of date and precessed to **ICRS/J2000** via the exact IAU 1976 Lieske equatorial precession matrix $(\zeta_A, z_A, \theta_A)$,
- Topocentric observatory position on the **WGS84 ellipsoid** (`a = 6378.137 km`, `f = 1/298.257223563`) precessed from true equinox of date to J2000,
- Exact ray intersection with the geosynchronous shell ($r_{\mathrm{GEO}} = 42{,}164\text{ km}$) and exact **circle–circle solar-disc obscuration fraction** (evaluating partial penumbral obscuration by Earth's limb against the apparent solar disc at $r_{\mathrm{GEO}}$, averaged over **21 uniformly spaced epochs** spanning `[t_mid - exp/2, t_mid + exp/2]`).

Cross-validation against `Astropy` GCRS ephemerides across all `107,875` Palomar candidates and `63,500` random controls ($\times 21$ epochs) agrees to **`0.04%`** on both pooled (`0.5802` vs. `0.5804`) and 6-plate within-plate (`0.8169` vs. `0.8173`) shadow ratios.

### 2.2 Archive 1: Full-Catalog Palomar POSS-I Reanalysis (`04_palomar_v2_full_audit.py`)
We pin 10 external input files by exact **SHA-256 checksum** (`scripts/palomar/archive.sha256`) from `dca-doherty/VASCO-ML` (`da491087de97de4e024bb6ba4f7dbe850118e64a`, `v2.0.0`) and `donalhill/poss-transients` (`8f2fde1fa7f5f69d32e1e3f348ae59f247ae9d48`, `v1.4`):
- `vasco_catalog_v2.0.0.csv` ($107{,}875$ candidates across $635$ northern POSS-I `E` plates), `alina_control_sample_v2.0.0.csv` ($63{,}500$ plate-level controls, exactly $100$ per plate across $\pm 3^\circ$), `merged_validation_data_2.csv` ($2{,}718$ daily totals), `poss_i_observing_dates_strict.csv`, `nuclear_tests_1949_1957.csv`, and `scored_catalog.zip` (legacy ML scores).
- `plate_times_all.csv` (asteroid- and label-calibrated midpoints and exposure durations), `plate_depth.csv` (Gaia completeness and stellar FWHM), `plate_dust.csv` (plate-mean $E(B-V)$), and `us_shot_times.csv` (exact UTC detonation timestamps and local site dates), plus Hill's `plate_date_corrections.csv` and `label_readings.csv` for auditing all 5 multi-day date shifts.

**Shadow Contrasts & Placebo-Shadow Cross-Validation:** We evaluate both **pooled** (survey-wide) and **within-plate** (conditioned on each partial-shadow plate's total count) observed-to-expected obscured ratios with **10,000-draw UT-night block bootstraps**. On the 6 resolved partial-shadow plates (where at least 1 control lies inside and 1 outside shadow), we build a **frozen-support central $6^\circ \times 6^\circ$ gnomonic density ladder** (`60 × 60` bins, $0.1^\circ$/bin) comparing cropped controls, a uniform grid, and a Gaussian-smoothed empirical candidate-density map ($\sigma \in \{1, 2, 3\}$ bins) trained strictly on the **562 unshadowed plates** $> 25^\circ$ from the anti-solar point. To measure empirical calibration and sampling variance directly, we apply the **6 exact real shadow masks to 1,000 random 6-plate draws** from those 562 unshadowed plates (**Placebo-Shadow CV**).

**Nuclear-Test Regressions & Robustness:** On the `633` pre-Sputnik plates inside `1949-11-19` to `1957-04-28`, we implement exact pure-Python joint MLE **Negative Binomial (NB2)** and **Poisson** log-link regressions (with $\ln(\mathrm{exp}/45)$ exposure offset), **year-month (`G = 68` clusters) CR1 clustered sandwich standard errors**, and exact Student-$t_{G-1}$ 95% confidence intervals—verified to **5–6 significant digits** against `statsmodels`. We evaluate **6 nuclear windows** (`US 0–2 d`, exact `US 0–72 h`, `US ±1 d`, `US PST 0–2 d`, `US site-date 0–2 d`, `published worldwide ±1 d`) across `{year_factors, sky_dust, no_year_dummies}` covariates, a direct **sunlit-only (`N = 625`)** subset removing all 8 shadow-intersecting plates, **shifted-calendar placebos** preserving within-campaign structure (clearing $\pm 14\text{ d}$ around real shots and matching exposed count within $\pm 30\%$), **leave-one-campaign-out** across all 8 US test series (1951–1956), March 1955 influence checks, and disputed-date sensitivity (`XE098`, `XE128`).

### 2.3 Archive 2: Harvard DASCH DR7 (858 Clean Matched Plates + `v2` Forensics & Live Rematch)
The original pre-registered protocol (`docs/PROTOCOL.md`, 24 patches, $15^\circ$ spacing, `1:2` matching) was expanded after a pilot emulsion-batch audit to **54 high-latitude ($|b| \ge 18^\circ$) Ecliptic patches** ($5^\circ$ spacing, $20' \times 20'$ each) using strict **1:1 unique-night matching** (`|Δyr| <= 3 yr`, `|Δm_lim| <= 0.5 mag`): **Arm 1** (241 pre-Sputnik shadow pairs, 1935–1953, $m_{\lim} = 15.0\text{–}18.2$), **Arm 2** (148 post-1965 shallow Damon control pairs, 1970–1989), and **Arm 3** (40 sunlit 1945–1956 nuclear-window pairs).

In `v2` (`scripts/audit_archives_v2.py`), we audit four protocol-vs-code items transparently:
1. `01_survey_54_patches.py` permitted `|Δairmass| <= 0.50` (vs. `<= 0.35` described in `v1.0.2`), `03_hardened_analysis.py` used `0.50–2.00×` stellar FWHM (matching `docs/PROTOCOL.md`, vs. `0.55–1.85×` described), and Arm 3 matched quiet controls `> 7 d` from detonations (leaving `5` controls at `8–10 d` vs. `> 10 d` described). We report exact sensitivity rows for every one of these cuts in `data/v2/harvard.csv`.
2. We audited all `607` planned pairs directly in the raw DASCH `cache_platephot` JSONs to verify how many pairs were dropped by `T2_starlike > 10`.
3. We precessed all Arm 1 exposure intervals to J2000 across all 5 epochs (`[-1, -0.5, 0, +0.5, +1] * exp/2`) to isolate the strictly J2000-umbrae subset (`N = 223`).
4. To test Arm 3 under strict `> 10 d` quiet controls without losing sample size, we queried DASCH DR7's `POST /dasch/dr7/platephot` live for the best eligible `> 10 d` replacement plates across all `5` affected pairs (12 fresh `platephot` JSONs), archiving the exact rematched result in `data/v2/harvard_nuke_rematch_gt10d.json`.

### 2.4 Archive 3: Heidelberg HDAP Simultaneous Twin-Tube Survey (228 Clean Plates + `v2` Injection Audit)
From `15,663` pre-1957 WCS-solved plates in GAVO `lsw.plates`, we streamed **138 simultaneous Bruce Double Astrograph twin pairs** (`276` glass plates, $1.02''/\mathrm{px}$, median `2.6 hr`), extracted sources via our C matched-filter utility (`extract_fits.c`), locked WCS to proper-motion-backpropagated **Gaia DR3** (`~1"` RMS), rejected `5` Max Wolf multi-exposure asteroid-hunting twins, and retained **50 shadow/sunlit pairs (200 plates, 1920–1933)** and **7 nuclear-window pairs (28 plates, 1945–1957)**.

In `v2`, we execute four targeted audits:
1. **Exact Shutter Rollover & Unmasked ROI Area:** Correcting all `7/138` midnight-rollover `end_iso` timestamps and computing exact simultaneous `(start, end)` shutter overlap and deterministic circular bright-star-halo unmasked area (`r = 13.5'`, $0.159043\text{ deg}^2$; `95"` mask for $B_P < 8.0$, `48"` for $B_P < 10.5$) directly on the 50+7 retained pairs (`data/hdap/hdap_clean_pairs_summary.json`), plus exact J2000 3-epoch precession check.
2. **Persistent-Star Failure Breakdown & `B5984a_B5985b` Resolution:** Quantifying why only `6/22` Pan-STARRS persistent stars pass our post-hoc strict cut, and inspecting raw Plate A/B pixel stamps, unfiltered Pan-STARRS DR2, and a live **Legacy Survey DR10** cutout at the coordinates of the sole deep Tier B survivor (`B5984a_B5985b`, `16.637906°, +6.699596°`).
3. **2,400-Source Real FITS Synthetic Flash Injection & Recovery (`data/hdap/hdap_flash_injection.json`):** Using two real archived Bruce twin FITS pairs (`B5113a/B5114b` [1926, `med_FWHM = 10.2/11.1 px`] and `B7807a/B7808b` [1957, `med_FWHM = 12.6/14.1 px`]), we inject `80` synthetic simultaneous Gaussian flashes at clean unmasked sky sites across **3 PSF widths** (`1.0×` full tracked stellar PSF, `0.70×` moderate PSF, and `0.45×` crisp brief glint without 2.6-hr guiding blur) $\times$ **5 peak amplitudes** (`1.5σ` to `10.0σ` local sky noise; `2 × 80 × 3 × 5 = 2,400` twin injections) and run every injected FITS pair end-to-end through `extract_fits.c`, Gaia WCS calibration, and our exact Tier B, Tier A, and post-hoc strict cuts.

---

## 3. Results

### 3.1 Archive 1: Full-Catalog Palomar POSS-I (`VASCO-ML v2.0.0`, 107,875 Candidates)

#### 3.1.1 Crosswalk, `Set R` Mismatch, and Plate-Date Calibration
Of `645` northern POSS-I `E` plates ($\delta \ge -4^\circ$) in STScI's official log, `635` are represented in `VASCO-ML v2.0.0` (`10` absent: `XE001A`, `XE001B`, `XE203`, `XE357`, `XE370`, `XE528`, `XE544`, `XE547`, `XE632`, `XE876`) and `2` are post-Sputnik (`XE115`, `XE198`, carrying `13` candidates total), leaving **`633` pre-Sputnik plates (`107,862` candidates)** inside `1949-11-19` to `1957-04-28`. Every one of the `2,718` daily totals in `merged_validation_data_2.csv` reconstructs **identically** from `vasco_catalog_v2.0.0.csv` grouped by STScI log date (`sum = 107,862`).

Our `v1.0.2` audit relied on SVO's publicly vetted `Set R` ($N = 5{,}399$). Direct coordinate cross-matching explains why `Set R` cannot serve as a proxy for the full catalog: **`93/645` northern plates are empty in `Set R`**, `2,255` rows sit inside overlapping plate boxes (`90` discordant plate assignments), `2,081` (`38.5%`) lie at $|b| < 18^\circ$ (vs. `15,928 = 14.8%` in `v2.0.0`), and only **`1,874` (`34.7%`) match within $1''$ of `VASCO-ML v2.0.0`**. We therefore withdraw our `v1.0.2` `Set R` shadow reversal (`+79%`) and un-normalized radial-density claim entirely.

Comparing STScI log dates to calibrated `NEW_UT` dates across the 635 represented plates reveals `471` `+1 d` civil-to-UT night shifts, `159` `0 d` shifts, and **5 multi-day shifts** (`XE098` `+62 d`, `XE128` `-729 d`, `XE217` `-829 d`, `XE498` `+62 d`, `XE603` `+365 d`). Auditing Hill's `label_readings.csv` and `plate_date_corrections.csv` confirms that all 5 plate labels were human-verified; `3` (`XE217`, `XE498`, `XE603`) are independently corroborated by the Palomar observing log or own-plate asteroids, while `2` (`XE098`, `XE128`) show label-vs-log disagreement (`+62/-729 d` vs. `+1 d`).

#### 3.1.2 Exposure-Integrated J2000 Earth's-Shadow Suite & Taurus–Perseus Sparsity
**Table 1** and **Figure 5B** summarize the full Palomar `v2` Earth's-shadow reanalysis (`data/palomar/v2/shadow.csv` & `influence.csv`).

**Table 1. Archive 1 — Palomar POSS-I Full-Catalog (`N = 107,875`) J2000 Exposure-Integrated Earth's-Shadow Audit**

| Sample / Contrast | Plates (Support) | Observed Dark | Expected Dark | Ratio (`Obs/Exp`) | 95% Night-Boot CI | Diagnostic Note |
|---|---:|---:|---:|---:|---:|---|
| *Legacy `Set R` Pooled (STScI log, withdrawn)* | *645 (9)* | *63.00* | *32.02* | *1.967* | *[0.844, 3.547]* | *Withdrawn (`93` empty plates; `08L9` burst)* |
| **Full Catalog Pooled (Calibrated 21-bin)** | **635 (8)** | **338.61** | **583.61** | **0.580** | **[0.120, 1.217]** | Only 8 plates on 8 nights |
| Full Catalog Pooled, Pre-Sputnik Only | 633 (8) | 338.61 | 585.38 | 0.578 | [0.108, 1.223] | Identical |
| **Full Pooled, Omit `XE472` + `XE532`** | **633 (6)** | **328.92** | **354.58** | **0.928** | **[0.636, 2.721]** | **2 low-count Taurus plates drive deficit** |
| Full Pooled, Score-Weighted (`sum prob`) | 635 (8) | 114.01 | 215.73 | 0.528 | [0.121, 1.218] | Within-plate: `0.762 [0.694, 1.552]` |
| Within-Plate (All 7 Partial-Shadow Plates) | 7 (7) | 216.61 | 261.80 | 0.827 | [0.713, 1.781] | Excludes fully shadowed `XE422` (`N=122`) |
| **Within-Plate Resolved (6 Plates, $\ge 1$ each)** | **6 (6)** | **213.63** | **261.50** | **0.817** | **[0.704, 1.633]** | `XE356, XE369, XE413, XE415, XE472, XE532` |
| Within-Plate Resolved, Omit `XE415` | 5 (5) | 73.16 | 65.22 | **1.122** | [0.614, 2.393] | Reverses above 1.0 |
| Central $6^\circ \times 6^\circ$ Cropped Random Controls | 6 (6) | 210.63 | 250.14 | 0.842 | [0.729, 1.744] | Frozen central support (`703` cands) |
| Central $6^\circ \times 6^\circ$ Uniform $60 \times 60$ Grid | 6 (6) | 210.63 | 230.63 | 0.913 | [0.820, 1.796] | Removes random-control Monte Carlo noise |
| **Central $6^\circ \times 6^\circ$ Empirical Density ($\sigma=2$)** | **6 (6)** | **210.63** | **221.85** | **0.949** | **[0.859, 1.710]** | **$\sigma=1$: `0.948`; $\sigma=3$: `0.951`; Placebo IQR `[0.923, 1.062]`** |
| Central Empirical Density, Omit `XE415` | 5 (5) | 72.16 | 68.46 | **1.054** | [0.783, 2.397] | Centered on unity |
| Top-Decile `D9` Pooled (`prob >= 0.7804`) | 635 (8) | 22.38 | 58.36 | 0.383 | [0.003, 0.982] | Extreme plate clustering (`Fano = 171.6×`) |
| Top-Decile `D9` Within-Plate (`4` Plates) | 4 (4) | 13.38 | 20.73 | 0.645 | [0.049, 2.931] | Only `90` total `D9` rows (`3/7` plates have `0`) |

Three concrete findings resolve the Palomar Earth's-shadow debate:
1. **Regional Taurus–Perseus Sparsity Drives the Pooled Deficit:** Only **8** of 635 plates intersect Earth's exposure-integrated shadow, and just two deeply obscured plates—**`XE472`** (`08RS`, `1949-11-19`, `N = 13`, $87.4\%$ obscured, `148.5` pooled expected) and **`XE532`** (`090W`, `1955-11-16`, `N = 12`, $48.0\%$ obscured, `81.6` pooled expected)—account for almost the entire pooled gap (`0.580 -> 0.928` when omitted). Both plates sit in the heavily reddened Taurus–Perseus dust complex ($E(B-V) = 0.395$ and $0.258$, completeness `0.629` and `0.610`). Directly auditing all **9 unshadowed neighbor plates within $9^\circ$** of `XE472` and `XE532` (`XE411 [N=5]`, `XE471 [7]`, `XE591 [15]`, `XE531 [16]`, `XE592 [18]`, `XE593 [19]`, `XE412 [32]`, `XE473 [73]`, `XE533 [362]`) yields a **median $N = 18$** (`7/9` have $N \le 35$, vs. survey median `131` and mean `169.9`). Thus, `XE472` and `XE532` are completely typical of their unshadowed Taurus–Perseus neighborhood; comparing them against the survey-wide mean confuses regional sky sparsity with Earth's shadow.
2. **Within-Plate Spatial Gradients Close the Remaining Gap:** Conditioning on each plate's own candidate count moves the 6-plate resolved ratio to `0.817 [0.704, 1.633]`, and adjusting for the empirical non-uniform plate-coordinate density learned strictly from the 562 unshadowed plates brings the central $6^\circ \times 6^\circ$ ratio to **`0.949 [0.859, 1.710]`** (insensitive across smoothing scales $\sigma \in \{1, 2, 3\}$: `0.948–0.951`), sitting directly inside the interquartile range of our **1,000-draw J2000 placebo-shadow cross-validation** (`median = 0.994`, IQR `[0.923, 1.062]`, 95% band `[0.733, 1.211]`). Moreover, omitting a single partial plate (`XE415`) flips both unadjusted (`1.122`) and density-adjusted (`1.054`) within-plate ratios above `1.0`.
3. **Top-Decile `D9` Hyper-Clustering & Legacy ML Score Lineage:** While the top-decile `D9` subset (`prob >= 0.7804`, `10,788` rows) produces a lower raw pooled ratio (`0.383`, within-plate `0.645 [0.049, 2.931]`), `D9` is **severely hyper-clustered by plate**: its plate-level **Fano factor (`Var/Mean`) is `171.6×`**, `175 / 635` plates (`27.6%`) contain **zero** `D9` objects, and just **5 plates carry `25.2%`** of the entire top decile (`XE564`: `806/1148 = 70.2%`, `XE435`: `635/1218 = 52.1%`, `XE499`: `494/799 = 61.8%`, `XE476`: `438/510 = 85.9%`, `XE524`: `347/4166`), driven by plate-level aggregate inputs to the ML classifier. Separately, a bijective 1-mas replay across the `99,933` candidates on `276/370` strict observing days (`data/palomar/v2/legacy_ml.csv`) reproduces the exact score-lineage split between `scored_catalog.zip` (`ratio = 1.877, perm p = 0.0189, D9 shadow = 22`) and `v2.0.0` release scores on identical coordinates (`ratio = 1.842, perm p = 0.0214, D9 shadow = 31`).

#### 3.1.3 Palomar Atmospheric Nuclear-Test Timing Suite (633 Pre-Sputnik Plates)
**Table 2** and **Figure 5A** summarize the calendar decomposition and month-clustered plate-level regressions (`data/palomar/v2/calendar.csv`, `rates.csv`, `models.csv`, `campaigns.csv`).

**Table 2. Archive 1 — Palomar POSS-I Full-Catalog Nuclear-Test Timing (`N = 633` Pre-Sputnik Plates, `68` Year-Month Clusters)**

| Window & Estimator | Sample | Exposed / Unexposed | Point Ratio (IRR) | 95% CI (Month-Clustered $t_{67}$) | Shifted Placebo $p$ / Note |
|---|---|---:|---:|---:|---|
| **2,718-Day Calendar Decomposition** | | | | | |
| Published Binary Calendar (`±1 d`, log) | 2,718 d | `54/347` vs `255/2371` | 1.447 | [0.912, 2.030] | Exact reconstruction (`107,862` rows) |
| Pure Dome-Open Schedule (STScI log) | 2,718 d | `54/347` vs `258/2371` | 1.430 | [0.900, 2.009] | Zero transient data |
| Pure Dome-Open Schedule (Calibrated) | 2,718 d | `46/347` vs `268/2371` | 1.173 | [0.707, 1.692] | All 937 log plates: `1.042 [0.635, 1.509]` |
| Conditional Observing-Day Binary | 308–309 d | `46/46` vs `262/262` | **1.000** | [1.000, 1.000] | Every represented night has $\ge 1$ row |
| **Plate-Level Models (Exposure Offset)** | | | | | |
| `US 0–2 d` Unadjusted Per-Plate / Per-Min | 633 pl | `60` vs `573` pl | `1.262` / `1.178` | `[0.896, 1.555]` / `[0.818, 1.474]` | Month-block bootstrap |
| **`US 0–2 d` NB2 (`year_factors`)** | **633 pl** | **`60` vs `573` (12 mo)** | **1.009** | **[0.748, 1.360]** | **`p_placebo = 0.812` (`121` cals), $\alpha=0.508$** |
| **`US 0–2 d` NB2 Sunlit-Only (`year_factors`)** | **625 pl** | **No shadow plates** | **1.026** | **[0.757, 1.389]** | **Directly rules out shadow dilution (`sky_dust`: `1.004`)** |
| `US 0–2 d` NB2 (`sky_dust` / `no_year_dummies`) | 633 pl | `60` vs `573` pl | `0.978` / `1.049` | `[0.781, 1.224]` / `[0.863, 1.274]` | Poisson `year_factors`: `1.036 [0.772, 1.390]` |
| `US 0–72 h` Exact NB2 (`year_factors`) | 633 pl | `52` vs `581` (13 mo) | **0.957** | **[0.780, 1.173]** | `p_placebo = 0.910` (`143` cals); `26` plates flip vs `0–2 d` |
| `US ±1 d` NB2 (`year_factors` / `sky_dust`) | 633 pl | `42` vs `591` (9 mo) | **`1.137`** / `1.029` | `[0.918, 1.407]` / `[0.856, 1.236]` | `p_placebo = 0.309` (`151` cals); sunlit NB2: `1.149` |
| `US ±1 d` Poisson (`year_factors`) | 633 pl | `42` vs `591` (9 mo) | 1.247 | [1.003, 1.551] | Borderline; **excl. Mar 1955: `1.328 [0.976, 1.809]`** |
| `US PST 0–2 d` NB2 (`year_factors`) | 633 pl | `55` vs `578` (14 mo) | **0.951** | **[0.758, 1.194]** | `p_placebo = 0.919` (`135` cals) |
| `US Site-Date 0–2 d` NB2 (`year_factors`) | 633 pl | `57` vs `576` (16 mo) | **0.950** | **[0.763, 1.184]** | `p_placebo = 0.917` (`131` cals) |
| `Worldwide ±1 d` (`published`) NB2 (`year_factors`) | 633 pl | `98` vs `535` (18 mo) | **0.931** | **[0.784, 1.105]** | Sunlit NB2: `0.937 [0.788, 1.115]` |

Every Negative Binomial model across all 6 windows, all 3 covariate specifications, and both full (`633`) and direct sunlit-only (`625`) samples yields 95% confidence intervals spanning `1.0` (`0.86–1.15`), with shifted-calendar placebo $p$-values of `0.31–0.92`. Across all 8 US test campaigns (`campaigns.csv`), leaving any single campaign out keeps `US 0–2 d` NB2 in `0.89–1.19` and `US ±1 d` NB2 in `1.06–1.20` (all CIs crossing `1.0`), and flipping the two label-vs-log disputed plates (`XE098`, `XE128`) back to Palomar log dates changes NB2 by $\le 0.003$ (`1.007` and `1.140`).

![Figure 5: Palomar POSS-I v2 Full-Catalog Reanalysis](../figures/fig5_palomar_v2_ratios.png)

#### 3.1.4 Header-Verified DSS Red vs. Blue Cutouts (Correcting `SU_SetR_1`)
Direct FITS-header inspection (`data/palomar/v2/cutouts.csv`, **Figure 6**) confirms both STScI's decimal-hour `DATE-OBS` encoding (e.g., `08L9`: `1953-01-09T06:67:00` = `06:40 UT`) and a `v1.0.2` cutout mislabeling: `SU_SetR_1_red.fits` was queried near `(49.95°, +12.44°)`, landing on plate **`08RS / XE472`** (`1949-11-19`, **`98.5%` obscured**), whereas `SU_SetR_2` (`06DF / XE322`) and `SU_SetR_3` (`06OE / XE323`) are genuine `0.0%`-obscuration sunlit controls. All cutouts display sharp Red-only (`103a-E`) point-like sources absent from near-simultaneous Blue (`103a-O`) scans.

![Figure 6: Header-Verified Archived DSS POSS-I Red vs Blue Cutouts](../figures/fig6_palomar_red_cutouts_v2.png)

---

### 3.2 Archive 2: Harvard DASCH DR7 (858 Clean Matched Plates + `v2` Forensics & Live `>10 d` Rematch)

Cross-matching our DASCH Tier 2 candidates against IMCCE SkyBoT validated astrometric and photometric transient sensitivity by recovering three pre-Sputnik main-belt asteroids across five exposures—`(2117) Danmark` ($\Delta = 4.2''$), `(1967) Menzel` ($\Delta = 6.9''\text{–}11.4''$), and a 62-year precovery of `(11732) 1998 KX48` (`1936-07-15`, $\Delta = 4.4''$)—confirmed directly on `BITPIX=16` FITS scan cutouts (**Figure 1**).

![Figure 1: Real Harvard DASCH DR7 FITS Scan Verification](../figures/fig1_fits_cutouts.png)

**Table 3** and **Figure 2** report the complete hardened Harvard replication alongside all `v2` protocol-sensitivity, J2000-precession, and live `>10 d` nuclear-rematch audits (`data/v2/harvard.csv`, `archives_summary.json`).

**Table 3. Archive 2 — Harvard DASCH DR7 Replication & `v2` Protocol/J2000/Nuclear-Rematch Sensitivity**

| Arm & Selection | Pairs ($N$) | Condition A | Control B | Rate Ratio | 95% Boot CI | Exact Paired $p$ |
|---|---:|---:|---:|---:|---:|---:|
| **Arm 1: Pre-Sputnik 3D Shadow (1935–1953)** | | **Shadow** | **Sunlit** | | | **$p_{\mathrm{def}}$** |
| Control: Matched ATLAS Reference Stars | 241 | 8,725 | 8,901 | 0.980 | [0.950, 1.010] | 0.103 (1s) |
| **Tier 2 [PRIMARY] As-Run (Ast-Subtracted)** | **241** | **93** | **100** | **0.930** | **[0.588, 1.470]** | **0.395** |
| **J2000-Precessed Strict All-5-Epoch Umbra** | **223** | **82** | **98** | **0.837** | **[0.516, 1.340]** | **0.245** |
| Strict Protocol Airmass Gap $\le 0.35$ | 232 | 88 | 99 | 0.889 | [0.556, 1.390] | 0.327 |
| Narrow Stellar FWHM (`0.55–1.85×`) | 241 | 84 | 81 | 1.037 | [0.637, 1.692] | 0.577 |
| Deep Subset: Shadow $m_{\lim} \ge 16.5$ (up to `18.2`) | 56 | 37 | 39 | 0.949 | [0.462, 1.818] | 0.470 |
| Both Plates $m_{\lim} \ge 16.5$ | 53 | 33 | 38 | 0.868 | [0.400, 1.686] | 0.379 |
| Original $15^\circ$ Geocentric Grid ($< 8^\circ$) | 75 | 36 | 27 | 1.333 | [0.667, 2.933] | 0.813 |
| Non-Defect Only (`bit25 = 0`) | 241 | 35 | 43 | 0.814 | [0.407, 1.774] | 0.326 |
| Forensic: Faint `bit25` Sharp-Round | 241 | 315 | 373 | 0.845 | [0.629, 1.128] | 0.132 |
| **Arm 2: Post-1965 Shallow Damon Control** | 148 | 13 | 3 | 4.333 | [0.833, 20.00] | 0.973 |
| **Arm 3: 1945–1956 Sunlit Nuclear Windows ($\pm 1\text{ d}$)** | | **In-Win** | **Out-Win** | | | **$p_{\mathrm{exc}}$** |
| Control: Matched ATLAS Stars (As-Run / Rematched) | 40 / 39 | `959` / `935` | `942` / `918` | `1.018` / `1.019` | `[0.973, 1.073]` | 0.247 / 0.245 |
| Tier 2 As-Run (`> 7 d` quiet controls) | 40 | 12 | 10 | 1.200 | [0.500, 7.000] | 0.438 |
| Tier 2 Strict `> 10 d` (5 Pairs Dropped) | 35 | 8 | 2 | 4.000 | [0.667, 11.00] | 0.125 |
| **Tier 2 Live-Rematched `> 10 d` Controls** | **39** | **12** | **10** | **1.200** | **[0.222, 10.00]** | **0.467** |
| Tier 2c (`bit25 = 0`) Live-Rematched `> 10 d` | 39 | 5 | 8 | 0.625 | [0.000, 5.000] | 0.688 |

Key `v2` Harvard findings:
1. **Bright Blue Shadow Null Survives Every Sensitivity Check:** Precessing Sun/observer vectors to J2000 moves `18/241` pairs off strict all-5-epoch umbra (`0/241` leave umbra completely); the strictly J2000 `N = 223` subset remains null (`82 vs 98`, `RR = 0.837 [0.516, 1.340]`, $p_{\mathrm{def}} = 0.245$), as do airmass $\le 0.35$, narrow FWHM `0.55–1.85×`, $15^\circ$ geocentric grid, and deep $m_{\lim} \ge 16.5$ plates. Across `607` planned pairs in the raw DASCH cache, **`0` pairs** were removed by `T2_starlike > 10` (`27` non-WCS drops were 100% genuine vector-shift double exposures).
2. **Live `> 10 d` Nuclear Rematch & Single-Plate Fragility:** Dropping the `5` pairs whose controls lay `8–10 d` from a detonation removes control `b70929` (`T2 = 7`), shifting the count to `8 vs 2` (`RR = 4.00`, $p_{\mathrm{exc}} = 0.125$). Fetching fresh `platephot` data live from DASCH DR7 cleanly replaced `4/5` controls with strict `> 10 d` plates (`mf40479 [57 d, T2=1]`, `rb14964 [250 d, T2=7]`, `b71539 [85 d, T2=0]`, `rb16519 [45 d, T2=0]`; `ir11751` has zero eligible `> 10 d` controls, `0 vs 0`), restoring **`12 vs 10` (`RR = 1.200 [0.222, 10.000]`, $p_{\mathrm{exc}} = 0.467$)** and `T0 = 113 vs 107` ($p_{\mathrm{exc}} = 0.443$). The wide `[0.22, 10.0]` interval confirms that Arm 3 is low-power and sensitive to individual defect-bearing plates (`b70929`, `rb14964`), rather than providing a tight upper limit on nuclear-window spikes.
3. **The Emulsion-Batch False-Positive Trap (**Figure 3**):** Remains intact as a methodological warning: before enforcing unique-night and $|\Delta\mathrm{yr}| \le 3\text{ yr}$ matching in our 18-patch pilot, faint `bit25` specks produced a fake $-41.4\%$ 3D-shadow deficit (`167 vs 285`, $p = 0.0045$) driven by flawed 1937/1945 emulsion batches paired against clean 1952 nights—collapsing immediately under proper epoch controls (`70/70` pair wins, $p = 0.132$ out-of-sample; deep binary `49/86` vs. `46/86`).

![Figure 2: Harvard DASCH DR7 Replication & v2 Sensitivity](../figures/fig2_harvard_v2.png)

![Figure 3: Anatomy of the Emulsion-Batch False-Positive Trap](../figures/fig3_emulsion_trap.png)

---

### 3.3 Archive 3: Heidelberg HDAP Simultaneous Twin-Tube Survey (228 Clean Plates + `v2` Flash Injection)

**Table 4** and **Figure 4** present the audited Heidelberg Bruce Double Astrograph results (`data/v2/heidelberg_*.csv`, `archives_summary.json`, `data/hdap/hdap_flash_injection.json`).

**Table 4. Archive 3 — Heidelberg HDAP Simultaneous Twin-Tube Results (`228` Clean Plates) & Synthetic Flash Recovery**

| Arm / Injection Regime | Metric / Exposure | Condition A | Control B | Rate Ratio / Recovery | 95% CI / Note |
|---|---|---:|---:|---:|---|
| **HDAP Shadow Arm (50 pairs, 200 plates, 1920–1933)** | **Exact unmasked overlap** | **19.995 deg²·hr** | **20.181 deg²·hr** | `127.06 vs 128.28 hr` | `7/50` J2000 start shifts; `50/50` mid/end in shadow |
| Control: Twin Gaia DR3 Stars (`a` AND `b`) | 50 matched twin pairs | 2,787 | 3,153 | 0.884 | [0.78, 1.00], 2s $p = 0.062$ |
| Single-Plate Non-Gaia Flaws ($\mathrm{SNR} \ge 4.5$) | 50 matched twin pairs | 5,691 | 6,226 | 0.914 | [0.63, 1.32], $p_{\mathrm{def}} = 0.346$ |
| **Tier A [STRICT]: All Twin Matches (`a` + `b`)** | **50 pairs (`99.7%` killed)** | **12** | **15** | **0.800** | **[0.273, 2.600], exact $p_{\mathrm{def}} = 0.428$ (bg `8.2 / 12.2`)** |
| Tier A: Unexplained Twin Matches (pre-extra cut) | 50 pairs | 4 | 8 | 0.500 | [0.077, 3.000], $p_{\mathrm{def}} = 0.328$ |
| Tier A: Unexplained Passing Post-Hoc Strict Cut | 50 pairs | **0** | **0** | — | Persistent stars passing cut: `6 / 22 (27.3%)` |
| Tier B [DEEP]: Inclusive Unexplained / Strict Cut | 50 pairs | `10` / **`1`** | `13` / **`0`** | `0.769` / — | Sole survivor **`B5984a/b`** = `BP=12.86` halo (`17.6"`) |
| **HDAP Nuclear Arm (7 pairs, 28 plates, 1945–1957)** | **Exact unmasked overlap** | **1.084 deg²·hr** | **0.968 deg²·hr** | `6.94 vs 6.16 hr` | `5` rollovers (`0` window changes) |
| Tier A [STRICT]: All / Unexplained Twin Matches | 7 pairs | `2` / `0` | `6` / `1` | `0.333` / `0.000` | $p_{\mathrm{exc}} = 1.000$ (`0` strict unexplained) |
| **Real FITS Flash Injection (`2,400` total, `N=160/pt`)** | **Single-Tube Peak SNR** | **`B5113a/b` (1926)** | **`B7807a/b` (1957)** | **Mean Tier A / Strict** | **Calibrated Interpretation** |
| Full Tracked Stellar PSF (`1.0× med_FWHM`) | `SNR ~ 6.6` | `73.8%` / `51.2%` | `88.7%` / `76.2%` | `81.3%` / `63.7%` | Moderate recovery near threshold |
| **Full Tracked Stellar PSF (`1.0× med_FWHM`)** | **`SNR ~ 10.0–14.7`** | **`91–95%` / `79–84%`** | **`99–100%` / `99–100%`** | **`95–98%` / `89–92%`** | **Calibrated bound: `<= 0.16–0.19 deg⁻² hr⁻¹`** |
| Moderate PSF (`0.70× med_FWHM`) | `SNR ~ 9.0` / `13.5` | `78.7%` / `31.2%` | `97.5%` / `21.2%` | `88.1%` / `26.2%` | `73.1%` strict only at `SNR ~ 13.5` |
| **Crisp Brief Glint (`0.45× med_FWHM`, no drift)** | **`SNR ~ 9.6–11.0`** | **`63.7%` / `0.0%`** | **`95.0%` / `0.0%`** | **`79.4%` / `0.0%`** | **Rejected `0/160` by `FWHM >= 0.60×` strict cut!** |

Three `v2` findings refine the Heidelberg physical conclusion:
1. **Exact Unmasked Exposure & Resolution of `B5984a_B5985b`:** Accounting for midnight shutter rollovers (`7/138` planned pairs, `0` zero-overlap, `0` nuclear window changes) and bright-star halo masks yields `19.995` (shadow) and `20.181 deg²·hr` (sunlit)—within `0.5%` of `v1.0.2`'s nominal `20.29`, while the quiet nuclear control drops from `7.05` to `6.16 hr` (`0.968 deg²·hr`) due to `B7662a/B7663b`'s 28-min common overlap. Direct visual inspection of the sole deep Tier B survivor (**`B5984a_B5985b`**, `16.637906°, +6.699596°`, in-shadow) alongside **Legacy Survey DR10** (**Figure 4A, Row 4**) shows completely empty center sky sitting squarely on the **unmasked photographic halo shoulder of `Gaia DR3 2576580327166267136` ($B_P = 12.86$, $17.6''$ away)**—resolving it cleanly as a known-star halo artifact rather than a transient flash.
2. **Why `v1.0.2`'s Uncalibrated `0.148 deg⁻² hr⁻¹` Bound Is Withdrawn:** Only `6/22` (`27.3%`) of verified Pan-STARRS persistent stars pass our post-hoc strict cut (`14` fail `FWHM >= 0.60×`, `10` fail `sep <= 2.5"`, `1` fails `SNR ratio <= 2.5×`). Our **2,400-source synthetic flash injection** directly onto archived Bruce FITS pixels (**Figure 4C**) establishes the exact physical sensitivity curve:
   - For **bright full-PSF (`1.0×`) tracked flashes at `SNR >= 10`**, end-to-end strict recovery is **`89–92%`**, yielding a calibrated 95% Poisson upper bound of **`<= 0.16–0.19 flashes deg⁻² hr⁻¹`** over `20.181 deg²·hr` of sunlit twin exposure.
   - For **crisp sub-second glints (`0.45×` stellar FWHM)** that do not accumulate 2.6 hours of telescope guiding blur, raw Tier A detection reaches `64–95%` at `SNR ~ 10–11`, yet **post-hoc `FWHM >= 0.60×` strict recovery is identically `0.0%` (`0/160`) on both pairs!**
   - Consequently, Heidelberg provides clean hardware immunity against single-plate defects (`13,132 -> 35` Tier A matches, zero shadow drop at $p = 0.428$, zero nuclear spike at $p = 1.000$) and tightly constrains bright full-PSF (`1.0×`, `SNR >= 10`) flashes, **without** ruling out crisp sub-second `0.45×` glints under the strict post-hoc FWHM cut.

![Figure 4: Heidelberg Simultaneous Twin-Tube Hardware, Halo Resolution & Flash Injection](../figures/fig4_heidelberg_v2.png)

---

## 4. Discussion & Honest Scope Boundaries

Synthesizing our full-catalog Palomar reanalysis with 1,086 independent original glass negatives across Harvard and Heidelberg points to four methodological lessons and clear boundaries for future work:

1. **Statistical Fragility vs. Normalization Choices on POSS-I:** Villarroel's July 2026 replication guidelines rightly caution against blindly conditioning away an astrophysical signal when controls could be contaminated. Here, however, three non-parametric diagnostics independently indicate that the pooled POSS-I shadow deficit (`0.580`) and nuclear spikes are driven by regional/temporal heterogeneity rather than high-altitude glints: (a) the two plates driving almost the entire pooled shadow drop (`XE472`, `XE532`) sit in dusty Taurus–Perseus where 9 **unshadowed** neighbor plates share the exact same sparse counts (`median N = 18` vs. `131` survey-wide); (b) within-plate density-matched shadow (`0.949 [0.859, 1.710]`) matches 1,000 placebo-shadow draws on unshadowed plates (`median 0.994`, IQR `[0.923, 1.062]`), and reverses above `1.0` without `XE415`; and (c) **direct sunlit-only nuclear regression (`625` plates, zero shadow overlap)** gives `IRR = 1.026 [0.757, 1.389]`, showing that removing shadow plates does not reveal a hidden nuclear excess.
2. **Photographic & Optical Defect Mechanisms:** Across independent archives, single-plate defects exhibit severe batch clustering (Harvard's `4` flawed 1937/1945 plates fabricating a $p = 0.0045$ shadow drop; POSS-I's `171.6×` Fano hyper-clustering in ML `D9`), copy-plate pinholes (Hambly & Blair, 2024), and optical coma/vignetting artifacts in Schmidt/reflector fields (Busko, 2026a, 2026b). Simultaneous dual-telescope hardware (Heidelberg's Bruce Double Astrograph) demonstrates physically that `99.7%` of single-plate non-Gaia detections vanish when a second simultaneous lens observes the exact same sky.
3. **Explicit Physical Scope Limits (What Remains Open):**
   - **Depth ($m \lesssim 16.0\text{–}18.2$ vs. POSS-I $R \approx 20.0$):** Harvard DASCH and Heidelberg Bruce are `2–4 mag` shallower than POSS-I `103a-E` red plates.
   - **Bandpass (Blue $B_{\mathrm{pg}}$ vs. Red `103a-E`):** Both independent archives are predominantly blue-sensitive, adding $\sim 1\text{ mag}$ penalty for solar-color glints ($B - R \approx +1.0$) and leaving any strictly red-band or Kodak `103a-E` phenomenon untested.
   - **Sub-Second Glint PSF Width on Long-Guided Plates:** Our 2,400-source FITS injection proves that strict stellar-FWHM filters ($\ge 0.60\,\mathrm{FWHM}_{\mathrm{med}}$) reject unguided sub-second glints (`0.45×` PSF) on 2.6-hr plates; future twin-plate searches should retain narrower point-like PSFs (`>= 0.38×`) paired with visual/multi-catalog verification.
4. **Decisive Next Observations:** Testing strictly faint ($R = 18\text{–}20$) red-only POSS-I candidates requires microscopic examination of **Caltech's original POSS-I glass negatives** (distinguishing original sky photons from 2nd/3rd-generation contact-copy pinholes) and extending pre-registered J2000 shadow tests to deeper pre-1957 original-negative archives (e.g., APPLAUSE DR4 once online, Lick 20-inch Astrograph, and Mt. Wilson 60"/100" plates).

---

## 5. Reproducibility

Every `v2` table, figure, and unit test runs using **only Python 3.9+ standard library and `clang`** (`0` third-party Python packages):

```bash
# 1. Run offline zero-dependency unit & invariant test suite
python3 -m unittest discover -s tests -v

# 2. Re-run full Palomar v2 audit (downloads & SHA-256-verifies all 10 pinned external inputs)
python3 scripts/palomar/04_palomar_v2_full_audit.py --fetch

# 3. Re-run unified Harvard + Heidelberg v2 archive audit (offline from archived JSONs)
python3 scripts/audit_archives_v2.py

# 4. Re-generate all active v2 publication figures (macOS Swift CoreGraphics, offline)
python3 scripts/06_generate_v2_figures.py
```

---

## Acknowledgments

We thank **Dr. Beatriz Villarroel** for her prompt, collegial feedback identifying the `Set R` sample mismatch in `v1.0.2` and pointing us to the VASCO replication documentation, and **Brian Doherty** and **Donal Hill** for publishing open, reproducible Palomar catalogs and plate calibrations. This work makes use of public data from **STScI POSS-I / DSS**, **VASCO-ML (`v2.0.0`)**, **Harvard DASCH DR7**, **Landessternwarte Heidelberg-Königstuhl HDAP** (Klaus-Tschira-Foundation grant No. 00.071.2005, CC0 1.0, via GAVO DC, calibrated with Astrometry.net), **IMCCE SkyBoT**, **ESA Gaia DR3**, **SIMBAD**, **Pan-STARRS DR2**, and the **DESI Legacy Imaging Surveys DR10**.

---

## References

- Berthier, J., Vachier, F., Thuillot, W., et al. (2006). *SkyBoT, a new VO service to identify Solar System objects.* ASP Conf. Ser., 351, 367.
- Bruehl, S., & Villarroel, B. (2025). *Transients in the Palomar Observatory Sky Survey (POSS-I) may be associated with nuclear testing and reports of unidentified anomalous phenomena.* Scientific Reports, 15.
- Bruehl, S., Doherty, B., Streblyanska, A., & Villarroel, B. (2026). *Machine Learning Supports Existence of Previously Unrecognized Transient Astronomical Phenomena in Historical Observatory Images.* `arXiv:2604.18799`.
- Busko, I. (2026a). *Optical coma aberrations and apparent point-like transients on historical Hamburg Observatory Schmidt plates.* Preprint / APPLAUSE technical note.
- Busko, I. (2026b). *Follow-up spatial and morphological analysis of single-plate transients on pre-Sputnik glass negatives.* Preprint.
- Doherty, B. (2026). *Independent Replication of Nuclear Test-Transient Correlations and Earth Shadow Deficit in POSS-I Photographic Plates.* `arXiv:2604.00056` (`dca-doherty/VASCO-ML`, commit `da49108`).
- Hambly, N. C., & Blair, A. (2024). *On the nature of apparent transient sources on the National Geographic Society–Palomar Observatory Sky Survey glass copy plates.* RAS Techniques and Instruments (`arXiv:2402.00497`).
- Hill, D. (2026). *Asteroid-calibrated exposure midpoints, durations, photometric depth, reddening, and statistical re-analysis of POSS-I transients (`v1.4`).* `donalhill/poss-transients` (commit `8f2fde1`).
- Lang, D., Hogg, D. W., Mierle, K., Blanton, M., & Roweis, S. (2010). *Astrometry.net: Blind astrometric calibration of arbitrary astronomical images.* AJ, 139, 1782.
- Sinkkonen, J. (2025). *Independent Bayesian re-analysis of POSS-I transient counts and nuclear-test covariates.* Public replication repository.
- Solano, E., Villarroel, B., & Rodrigo, C. (2022). *Discovering vanishing objects in POSS-I red images using the Virtual Observatory.* MNRAS, 515, 1380.
- Tang, S., Grindlay, J., Los, E., & Servillat, M. (2013). *Improved photometry for the DASCH pipeline.* PASP, 125, 857.
- Villarroel, B., Soodla, J., Comerón, S., et al. (2020). *The Vanishing and Appearing Sources during a Century of Observations Project. I.* AJ, 159, 8.
- Villarroel, B., Marcy, G. W., Geier, S., et al. (2021). *Exploring nine simultaneously vanishing stars on a 1950 POSS-I plate.* Scientific Reports, 11, 12794.
- Villarroel, B., Solano, E., Guirado, H., et al. (2025). *Aligned, Multiple-transient Events in the First Palomar Sky Survey.* Publications of the Astronomical Society of the Pacific (PASP).
- Villarroel, B. (2026, July 11). *Replications, validations and exciting developments.* VASCO Project Blog (`vasconsite.wordpress.com`).
- Watters, W. A., Dominé, L., Little, S., Pratt, C., Knuth, K. H., & Szenher, M. (2026). *Critical Evaluation of Studies Alleging Evidence for Technosignatures in the POSS1-E Photographic Plates.* `arXiv:2601.21946`.
