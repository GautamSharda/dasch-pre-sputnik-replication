# Testing Pre-Sputnik Optical Transient Claims Across Three Glass-Plate Archives: Palomar (POSS-I), Harvard (DASCH DR7), and Heidelberg Simultaneous Twin-Tube (HDAP) Plates

**Authors:** Gautam Sharda (`me@gautamsharda.com`) & Neon (Antigravity, Google DeepMind)  
**Version:** `2.1.0` (Concept DOI: [`10.5281/zenodo.25451744`](https://doi.org/10.5281/zenodo.25451744))  
**Repository & Data:** `https://github.com/GautamSharda/dasch-pre-sputnik-replication` — Complete reproduction code (`Python 3.9+` standard library + two C99 utilities, zero third-party packages), SHA-256 checksums, CSV/JSON tables, FITS cutouts, and raw twin-plate image stamps.  
**Pre-Registration & Revision History:** Original Harvard pre-registration in [`docs/PROTOCOL.md`](../docs/PROTOCOL.md); full `v1 → v2 → v2.1` revision history in **Appendix A** and [`docs/V2.md`](../docs/V2.md).

---

## Abstract

Recent papers analyzing digitized glass-plate copies from the first Palomar Observatory Sky Survey (POSS-I, 1949–1957) reported two pre-Sputnik optical-transient patterns: (i) a $\sim 65\text{–}68\%$ drop in star-like detections inside Earth's shadow at geosynchronous altitude (Villarroel et al., 2025), and (ii) a $1.45\text{–}3.98\times$ excess of detections near atmospheric nuclear weapons tests (Bruehl & Villarroel, 2025; Doherty, 2026; Bruehl et al., 2026). Independent re-analyses of the Palomar catalog have disagreed strongly (Watters et al., 2026; Doherty, 2026; Hill, 2026; Busko, 2026a, 2026b). Here we re-analyze the full Palomar catalog and test both claims on two independent archives of **original glass negatives** from the United States, South Africa, and Germany:

1. **Palomar POSS-I Full Catalog (`VASCO-ML v2.0.0`, $107{,}875$ candidates, $63{,}500$ controls, $635$ northern plates, with asteroid-calibrated exposure times, depth, and dust from Hill, 2026):**
   - **Earth's shadow (keeping all 635 plates):** Using J2000-precessed, exposure-integrated solar-disc geometry, the pooled shadow ratio across all 635 plates is **`0.580`** (`338.6 / 583.6`, 95% night-bootstrap CI `[0.129, 1.160]`, supported by only `8` shadowed plates). Without dropping a single plate, fitting a Negative Binomial (NB2) regression that controls *a priori* for plate dust $E(B-V)$, depth completeness, stellar FWHM, Galactic/Ecliptic latitude, and exposure time moves the shadow ratio to **`1.028` (`[0.299, 3.531]`, $p = 0.965$)**—consistent with `1.0`, though wide given only `8` shadowed plates. Inside the `6` partially shadowed plates, an **unattenuated Conditional-Poisson MLE** (which avoids the attenuation of naive within-plate conditioning) weighted by the empirical detection map of `562` unshadowed plates gives **`0.968` (95% profile CI `[0.806, 1.160]`, night-bootstrap `[0.700, 2.056]`)**. Restricting *a priori* to the `RA ∈ [100°, 250°], Dec > 3°` sky box used by Villarroel et al. (2025) leaves `239` plates with only **`2`** shadowed plates (`XE369`, `XE422`), giving a pooled ratio of **`0.491`** (exact 2-plate permutation $p = 0.071$; `XE369` within-plate MLE `1.122 [0.746, 1.681]`). The top ML score decile `D9` shows a raw pooled ratio of **`0.384` (`[0.003, 0.967]`)**, which is non-monotonic across `D0–D9` (`D6 = 0.264`, `D7 = 0.651`, `D8 = 0.731`) and driven by `40` `MODERATE`-quality plates that carry `38.2%` of all `D9` rows (`103.1/plate` vs. `11.2/plate` on `595` `GOOD` plates, `Fano = 171.6×`); because all `8` shadowed plates are rated `GOOD`, `D9` within `GOOD` plates is **`0.582 [0.005, 1.361]`** (empirical within-plate MLE `0.735 [0.353, 1.463]`, plate-permutation $p = 0.291$).
   - **Atmospheric nuclear tests:** Across all `6` US and worldwide test windows on the `633` pre-Sputnik plates, every month-clustered NB2 model is consistent with `1.0`—including `US 0–2 d` at **`1.009` (`[0.748, 1.360]`, shifted-calendar placebo $p = 0.81$)**, a direct **sunlit-only fit (`625` plates) at `1.026 [0.757, 1.389]`**, and ML probability-weighted (`score_sum`) quasi-Poisson models on actual observing dates (`0.962 [0.734, 1.260]` `sky_dust`; `1.063 [0.729, 1.551]` `year_factors`). Single-covariate ablation shows that exposure time (`1.262 → 1.181`) plus any one of depth completeness (`1.008`), Galactic latitude (`1.028`), or dust reddening (`1.021`) accounts for the raw `US 0–2 d` excess; window plates are deeper (`0.749` vs. `0.658`) because US tests cluster in spring near the Galactic pole, while within-month differences concentrate in just two months (`1951-11` Galactic-plane pointing and `1955-03` clear Mojave/Southern California weather plus one Galactic-plane plate). Because Palomar's `US 0–2 d` (`[0.75, 1.36]`) and `US ±1 d` (`1.14 [0.92, 1.41]`) intervals still allow a modest excess, Palomar alone is best read as consistent with `1.0` / inconclusive rather than proving strict zero.
2. **Harvard College Observatory DASCH DR7 (`858` clean matched original negatives across `54` Ecliptic patches and `14` telescopes, 1935–1989, $m_{\lim} = 15.0\text{–}18.2$):** Real transient sensitivity is confirmed by recovering 1936–1949 asteroids within arcseconds, including `(11732) 1998 KX48` 62 years before its discovery. Asteroid-subtracted Tier 2 detections show **no Earth's-shadow drop**: **`93` shadow vs. `100` sunlit (`RR = 0.930 [0.588, 1.470]`, $p_{\mathrm{def}} = 0.395$)** across `241` unique-night pairs (`82` vs. `98`, `RR = 0.837`, $p = 0.245$ in the `223`-pair strict J2000 umbra subset; **star-free Monte Carlo random-point baseline `0.958 [0.728, 1.191]`** using zero ATLAS stars; sub-stellar `< 0.50×` FWHM sources `39` vs. `40`, `RR = 0.975`), and **no 1945–1956 nuclear-window spike** (`12` vs. `10`, `RR = 1.200 [0.222, 10.00]`, $p_{\mathrm{exc}} = 0.467$ across `39` strict `>10 d` pairs).
3. **Heidelberg Observatory HDAP Simultaneous Twin-Tube Survey (`228` clean Bruce Double Astrograph original negatives, 1920–1957, exact unmasked overlap `19.995` shadow and `20.181` sunlit $\mathrm{deg}^2\cdot\mathrm{hr}$):** Requiring a flash to appear on both parallel 16-inch refractors at the exact same time removes **`99.7%` of `13,132` single-plate flaws**. Keeping our **original pre-specified `FWHM >= 0.38×` cut** (without post-hoc tuning, retaining `64–95%` recovery on crisp `0.45×` brief glints at $\mathrm{SNR} \sim 10$) leaves **`12` shadow vs. `15` sunlit** Tier A matches (`RR = 0.800 [0.273, 2.600]`, $p_{\mathrm{def}} = 0.428$; star-free Monte Carlo baseline **`0.880 [0.422, 1.411]`**; nuclear arm `2` vs. `6`, $p_{\mathrm{exc}} = 1.000$). Unexplained matches under this original cut (`4` vs. `8` Tier A, `10` vs. `13` Tier B) sit strictly **below** the empirical $\pm 30''$ shifted-plate random overlap background (`8.25` vs. `12.25` Tier A; `14.75` vs. `19.75` Tier B). Individual inspection of **all `24` unexplained candidates** (Figure 8) shows that one flaw-dense sunlit pair (`B4447a/B4448b`, `886` flaws, random `bg_B = 7.75`) accounts for `8` of the `13` sunlit matches (leaving `4` vs. `4` Tier A and `10` vs. `5` Tier B on the other 49 pairs), `22/24` sit at large random-overlap separations (`2.38"–4.03"`), and the only two below `2.3"` are a bright-star halo shoulder (`B5984a/b`) and a corrupted scan block (`B7636a/b`).

Taken together, the Palomar shadow and nuclear patterns are consistent with regional sky dust, plate-quality grouping, within-plate spatial gradients, and observing-schedule scatter, while `1,086` independent original glass negatives from Harvard and Heidelberg show neither effect. Because Harvard and Heidelberg are mostly blue-sensitive and `2–4 mag` shallower than Palomar red plates ($R \approx 20$), strictly faint ($R = 18\text{–}20$) or red-only transients on Caltech's original POSS-I negatives remain open to direct microscopic and deeper multi-plate tests.

---

## 1. Introduction

The Vanishing & Appearing Sources during a Century of Observations (VASCO) team cataloged roughly `107,875` star-like objects that appear on a single digitized red (`103a-E`, $R \lesssim 20.0$) glass copy plate from the first Palomar Observatory Sky Survey (POSS-I, 1949–1957) but are absent from modern sky surveys (Villarroel et al., 2020, 2021; Solano et al., 2022). Two statistical findings from this pre-Sputnik catalog sparked broad interest:

1. **Earth's-Shadow Deficit (Villarroel et al., 2025):** Fewer transient detections inside Earth's geometric shadow at geosynchronous altitude ($42{,}164\text{ km}$)—a $\sim 65\text{–}68\%$ drop—which could arise if reflective objects in high Earth orbit produced solar glints only in sunlight.
2. **Nuclear-Test Association (Bruehl & Villarroel, 2025; Bruehl et al., 2026):** More transient detections within $\pm 1\text{ day}$ of 1949–1957 atmospheric nuclear tests.

Follow-up studies of the same Palomar data have reached very different conclusions:
- **Hambly & Blair (2024)** examined Royal Observatory Edinburgh POSS-I glass contact copies under a microscope and found that 2nd- and 3rd-generation copies contain many round emulsion pinholes and bubbles that look star-like across independent scans.
- **Watters et al. (2026)** argued that uniform-sky shadow expectations break down because detections cluster toward plate edges and across sky regions, and that nuclear-test timing weakens once Palomar's observing calendar is taken into account.
- **Doherty (2026)** independently re-modeled the VASCO POSS-I catalog and reproduced both the raw pooled shadow drop and the daily/regression nuclear correlations.
- **Hill (2026)** used asteroid trails and plate labels to calibrate exact exposure midpoints, durations, photometric depth, seeing (FWHM), and dust reddening across all 635 northern POSS-I `E` plates, showing how sensitive the pooled tests are to plate dates, sky coverage, and regional variation.
- **Busko (2026a, 2026b)** studied pre-Sputnik Hamburg Observatory plates (`APPLAUSE`) and showed how optical coma and plate defects produce single-plate star-like sources with strong gradients across the field.

To help separate real sky flashes from photographic and statistical artifacts, we do two things: (1) re-analyze the **full `107,875`-source Palomar catalog** using J2000 exposure-integrated shadow geometry, covariate adjustment without dropping plates, unattenuated within-plate MLE, relative-FWHM bins, and plate-level nuclear regressions; and (2) run independent tests on **`1,086` original glass negatives** from **Harvard (DASCH DR7)** and **Heidelberg's Bruce Double Astrograph (HDAP)**, where two separate telescopes photographed the exact same sky simultaneously.

---

## 2. Data & Methods

### 2.1 J2000 Exposure-Integrated Earth's-Shadow Geometry
We compute Earth's shadow using a standalone C99 program (`scripts/palomar/v2_shadow_geom.c`, zero external libraries). For every source or random control point, it:
1. Calculates the Sun's position (Meeus Ch. 25, with aberration and nutation) and precesses both the Sun and the observatory's WGS84 position to **J2000** using the IAU 1976 Lieske precession matrix.
2. Intersects the line of sight with the geosynchronous sphere ($r_{\mathrm{GEO}} = 42{,}164\text{ km}$) and calculates the exact **fraction of the solar disc blocked by Earth** (both full umbra and partial penumbra) at **21 evenly spaced times** from exposure start to exposure end.

Across all `107,875` Palomar candidates and `63,500` controls ($\times 21$ time steps), this engine agrees with `Astropy` GCRS ephemerides to **`0.04%`** on both pooled (`0.5802` vs. `0.5804`) and within-plate (`0.8169` vs. `0.8173`) shadow ratios.

### 2.2 Archive 1: Palomar POSS-I (`107,875` Candidates, `635` Plates)
We use 10 external data files verified by exact **SHA-256 checksums** (`scripts/palomar/archive.sha256`):
- From `dca-doherty/VASCO-ML` (`v2.0.0`, commit `da49108`): `vasco_catalog_v2.0.0.csv` (`107,875` candidates on `635` northern `E` plates), `alina_control_sample_v2.0.0.csv` (`63,500` random plate controls, `100` per plate), `merged_validation_data_2.csv` (`2,718` daily totals), `poss_i_observing_dates_strict.csv`, `nuclear_tests_1949_1957.csv`, and `scored_catalog.zip` (which provides `red_fits_fwhm`, `plate_quality`, and SHAP feature importances for `107,874` of `107,875` rows).
- From `donalhill/poss-transients` (`v1.4`, commit `8f2fde1`): `plate_times_all.csv` (asteroid- and label-calibrated exposure midpoints and lengths), `plate_depth.csv` (Gaia faint-star completeness and stellar FWHM per plate), `plate_dust.csv` (plate-mean reddening $E(B-V)$), `us_shot_times.csv` (UTC detonation times), plus `plate_date_corrections.csv` and `label_readings.csv`.

**Shadow Methods (Addressing Normalization and Selection Bias):**
We evaluate Earth's shadow four complementary ways—**without removing any plates based on their transient counts** in our primary analyses:
1. **All-635 Pooled Ratio & All-Plate NB2 Covariate Regression:** Compare observed vs. expected obscured counts across all `635` plates (10,000-draw UT-night block bootstrap), then fit a Negative Binomial (NB2) regression of plate counts on plate shadow fraction `f_dark` adjusting *a priori* for independent physical covariates—log dust $\ln E(B-V)$, Gaia depth completeness, stellar FWHM, $|b|$, $|\beta_{\mathrm{ecl}}|$, and $\ln(\mathrm{exp}/45)$ offset—across all `632` plates with complete depth/dust data (retaining all `8` shadowed plates).
2. **Unattenuated Within-Plate Conditional-Poisson MLE:** Naive within-plate normalization ($O / \sum n_i f_i$) conditions on each plate's total count $n_i$, which answers a different question than the pooled test and pulls any true shadow ratio $\rho = \lambda_{\mathrm{dark}} / \lambda_{\mathrm{sun}}$ toward `1.0` by the factor $1 / [1 - f_i(1 - \rho)]$. For instance, if true $\rho = 0.35$ and $f = 0.45$, a naive within-plate ratio reads `0.494`. To remove this attenuation completely while still eliminating plate-to-plate rate differences, we solve the exact **Conditional-Poisson maximum likelihood equation**:
   $$\sum_i k_i = \sum_i n_i \frac{\rho f_i}{\rho f_i + (1 - f_i)},$$
   where $k_i$ is the shadowed count on partial plate $i$ and $f_i$ is its shadowed weight. We compute $f_i$ three ways on the central $6^\circ \times 6^\circ$ of the `6` resolved partial plates: (a) raw random controls, (b) a uniform $60 \times 60$ grid, and (c) an empirical 2D detection-density map learned strictly from the `562` unshadowed plates ($> 25^\circ$ from the anti-solar point). We also check sampling scatter with a **1,000-draw placebo-shadow test**, dropping the 6 real shadow masks onto random sets of 6 unshadowed plates.
3. **A Priori Sky Footprint (`RA ∈ [100°, 250°], Dec > 3°`):** Following Villarroel et al. (2025), we restrict *a priori* to `RA ∈ [100°, 250°], Dec > 3°` (which naturally excludes Taurus–Perseus without touching counts) and compute pooled ratios, NB2 regressions, exact 50,000-draw plate-permutation $p$-values, and within-plate MLE.
4. **Full ML Decile (`D0–D9`) and Relative-FWHM Stratification:** We inspect all 10 ML score deciles (`D0` through `D9`), their SHAP feature drivers, and `plate_quality` groupings, as well as shadow ratios binned by relative candidate width (`red_fits_fwhm * 1.70" / plate_stellar_fwhm` and `red_fits_fwhm / plate_median_cand_fwhm`).

**Nuclear-Test Regressions:** On the `633` pre-Sputnik plates (`1949-11-19` to `1957-04-28`), we fit joint-MLE Negative Binomial (NB2) and Poisson models with $\ln(\mathrm{exp}/45)$ exposure offsets, year-month (`G = 68`) CR1 clustered standard errors, and Student-$t_{67}$ 95% confidence intervals (verified to 5–6 digits against `statsmodels`). We test all `6` US and worldwide windows (`US 0–2 d`, exact `0–72 h`, `US ±1 d`, `US PST 0–2 d`, `US site-date 0–2 d`, `worldwide ±1 d`), sunlit-only fits (`625` plates), shifted-calendar placebos, leave-one-campaign-out checks across all 8 US test series, and disputed-date sensitivity (`XE098`, `XE128`).

### 2.3 Archive 2: Harvard College Observatory DASCH DR7 (`858` Clean Matched Plates)
Building on our pre-registered protocol (`docs/PROTOCOL.md`), we surveyed **54 high-Galactic-latitude ($|b| \ge 18^\circ$) Ecliptic patches** ($5^\circ$ spacing, $20' \times 20'$ each) across `21,096` pre-Sputnik and `6,783` post-1965 DASCH DR7 plates from 14 telescopes in Massachusetts and South Africa (excluding Palomar `"poss"` plates). Matching 1-to-1 on unique nights within the same `(patch, telescope series, |Δyr| <= 3 yr, |Δm_lim| <= 0.5 mag)` prevents flawed glass batches from one decade from biasing another:
- **Arm 1 (Pre-Sputnik 3D Shadow, 1935–1953):** `241` pairs (`482` plates, $m_{\lim} = 15.0\text{–}18.2$, median `15.72`), plus deep (`>= 16.5`, `56` pairs) and strict J2000 all-5-epoch umbra (`223` pairs) checks.
- **Arm 2 (Post-1965 Shallow Damon Control, 1970–1989):** `148` pairs (`296` plates, median $m_{\lim} = 14.53$).
- **Arm 3 (1945–1956 Sunlit Nuclear Windows, $\pm 1\text{ d}$ across 157 detonations):** `40` initial pairs (`>7 d` controls) and `39` strict `>10 d` pairs after replacing `4/5` controls live from DASCH DR7 (`data/v2/harvard_nuke_rematch_gt10d.json`).

Quality control applies standard `daschlab` bitmasks plus a 2D vector-shift double-exposure detector (which caught `27` genuine unlogged multi-exposure plates across `607` planned pairs; `0/607` pairs were dropped by `T2_starlike > 10`). Primary **Tier 2** detections are unmatched sources $\ge 0.5\text{ mag}$ brighter than the local limit, round ($e \le 0.35$), and within `0.50–2.00×` the plate's median stellar FWHM. We also extract raw unmatched round sources down to **`< 0.50×` stellar FWHM** directly from the cached plate photometry to test narrow sub-stellar pinpoints, and evaluate a **pure star-free Monte Carlo random-point shadow baseline** (`500` random sky points per plate $\times 21$ epochs, using **zero ATLAS stars**). Note that our matched-pair test never divides transient counts by ATLAS star counts; matched stars serve only to verify equal photometric depth on identical sky patches.

### 2.4 Archive 3: Heidelberg HDAP Simultaneous Twin-Tube Survey (`228` Clean Plates)
From `15,663` pre-1957 plates in GAVO `lsw.plates`, we selected Max Wolf's **40 cm (16-inch) Bruce Double Astrograph** in Heidelberg, Germany. Its two parallel telescopes exposed two glass plates (`a` and `b`) of the exact same sky simultaneously ($1.02''/\mathrm{px}$, median `2.6 hr`). We streamed `138` matched twin pairs (`276` plates), extracted sources with a matched-filter C tool (`extract_fits.c`), locked coordinates to proper-motion-backpropagated **Gaia DR3** ($\sim 0.7''\text{–}1.5''$ RMS), and removed `5` multi-exposure asteroid-hunting twins—leaving **50 clean shadow/sunlit pairs (`200` plates, 1920–1933)** and **7 clean nuclear-window pairs (`28` plates, 1945–1957)**.

Inside each $13.5'$-radius region ($0.159043\text{ deg}^2$, masking halos within $95''$ of $B_P < 8.0$ and $48''$ of $B_P < 10.5$), non-Gaia sources ($> 7.5''$ from Gaia stars) are tested for **simultaneous detection on both tubes within $4.2''$**: **Tier A** ($\mathrm{SNR}_a, \mathrm{SNR}_b \ge 4.2$, $\mathrm{SNR}_{\mathrm{joint}} \ge 6.5$) and **Tier B** ($\mathrm{SNR}_a, \mathrm{SNR}_b \ge 3.6$, $\mathrm{SNR}_{\mathrm{joint}} \ge 5.6$), compared against the exact random-overlap background measured by shifting Tube A by $(\pm 30'', \pm 30'')$.

**Selection Thresholds, Injection Calibration & Star-Free MC:** We keep our pre-specified **`FWHM >= 0.38×`** selection as the primary sample so that narrow, unguided short-duration flashes are not filtered out, and report a full threshold sensitivity table (`>= 0.30, 0.38, 0.50, 0.60×`). To calibrate detection completeness directly on real plate noise, we inject `2,400` synthetic twin Gaussian flashes (`80` per bin across `3` PSF widths—`0.45×`, `0.70×`, `1.0×`—and `5` amplitudes on real Bruce FITS pairs `B5113a/b` and `B7807a/b`) through the exact extraction and Gaia WCS pipeline. Alongside matched pairs, we compute a **pure star-free Monte Carlo random-point shadow baseline** (`500` random unmasked points per twin $\times 21$ epochs, **zero Gaia stars**), and individually inspect the raw Tube A and Tube B cutouts of **all `24` unexplained candidates** (**Figure 8**).

---

## 3. Results

### 3.1 Archive 1: Palomar POSS-I Full Catalog (`107,875` Candidates)

#### 3.1.1 Plate Crosswalk & Dates
Of `645` northern POSS-I `E` plates ($\delta \ge -4^\circ$) in STScI's plate list (parsed using STScI's decimal-hour `HH:cc` format), `635` appear in `VASCO-ML v2.0.0` (`10` are absent) and `2` are post-Sputnik (`XE115`, `XE198`, `13` rows), leaving **`633` pre-Sputnik plates (`107,862` candidates)** between `1949-11-19` and `1957-04-28`. All `2,718` daily totals in `merged_validation_data_2.csv` reconstruct exactly. Five plates have multi-day date shifts (`XE098`, `XE128`, `XE217`, `XE498`, `XE603`); all five are human-checked in Hill's label table, with label-vs-log disagreement on two (`XE098`, `XE128`).

#### 3.1.2 Earth's Shadow: All-Plate Covariates, Unattenuated MLE, `RA 100–250°`, and `D9`
**Table 1**, **Figure 5B**, and **Figure 7A–C** summarize the full Palomar shadow tests (`data/palomar/v2/shadow.csv` & `v21_beatriz_tests.json`).

**Table 1. Archive 1 — Palomar POSS-I Full-Catalog (`N = 107,875`) Earth's-Shadow Results**

| Test / Sample | Plates (Shadowed) | Obs. Dark | Exp. Dark | Ratio / IRR | 95% CI | Notes |
|---|---:|---:|---:|---:|---:|---|
| **Primary (Zero Plates Dropped)** | | | | | | |
| All 635 Plates Pooled (21-bin J2000) | 635 (8) | 338.61 | 583.61 | **0.580** | [0.129, 1.160] | Night-bootstrap CI; only 8 shadowed plates |
| All Plates NB2 (Exposure Offset Only) | 632 (8) | — | — | **0.614** | [0.200, 1.883] | Month-clustered $t$, $p = 0.385$ |
| **All Plates NB2 + Dust, Depth, FWHM, Sky** | **632 (8)** | — | — | **1.028** | **[0.299, 3.531]** | **Zero plates dropped; $t = +0.04, p = 0.965$** |
| **Within-Plate Partial Plates (Unattenuated MLE)** | | | | | | |
| 6 Partial Plates: Naive vs. Unattenuated MLE (Raw Ctrl) | 6 (6) | 213.63 | 261.50 | `0.817` / **`0.660`** | Prof `[0.549, 0.793]` | Boot `[0.487, 2.345]` (ignores plate-edge density) |
| 6 Partial Plates: Central $6^\circ \times 6^\circ$ Uniform Grid MLE | 6 (6) | 210.91 | — | **`0.833`** | Prof `[0.693, 1.000]` | Boot `[0.624, 2.572]` |
| **6 Partial Plates: Empirical Plate-Density MLE** | **6 (6)** | **210.91** | — | **`0.968`** | **Prof `[0.806, 1.160]`** | **Boot `[0.700, 2.056]`; Placebo IQR `[0.923, 1.062]`** |
| 5 Partial Plates (Omit `XE415`): Empirical MLE | 5 (5) | 71.44 | — | **`1.077`** | Prof `[0.770, 1.502]` | Boot `[0.445, 2.767]` |
| **A Priori Sky Box (`RA 100–250°, Dec > 3°`)** | | | | | | |
| Plate-Center Footprint Pooled | 239 (2) | 166.82 | 339.49 | **0.491** | [0.399, 0.556]* | *Only 2 shadowed plates (`XE369, XE422`); **2-pl perm $p = 0.071$** |
| Footprint NB2 + Dust, Depth, FWHM, Sky | 239 (2) | — | — | 0.551 | [0.377, 0.806]* | *Asymptotic SE with $N_{\mathrm{shadow}} = 2$ plates |
| Footprint Partial Plate (`XE369`) Within-Plate MLE | 1 (1) | 44.82 | — | **1.122** | Prof `[0.746, 1.681]` | Empirical plate-density ratio on `XE369`: `0.852` |
| **Influence & Top-Decile `D9` Checks** | | | | | | |
| Influence Sensitivity: Omit `XE472` + `XE532` | 633 (6) | 328.92 | 354.58 | 0.928 | [0.636, 2.721] | 9 unshadowed Taurus neighbors (`<9°`) have median $N=18$ |
| Top-Decile `D9` Pooled (`prob >= 0.7804`, All Plates) | 635 (8) | 22.38 | 58.36 | **0.384** | [0.003, 0.967] | `Fano = 171.6×`; **20k plate-perm $p = 0.291$** |
| **Top-Decile `D9` Within `plate_quality == GOOD`** | **595 (8)** | **22.38** | **38.48** | **0.582** | **[0.005, 1.361]** | **All 8 shadowed plates are `GOOD` (0 `MODERATE`)** |
| Top-Decile `D9` Empirical Within-Plate MLE | 3 (3) | 12.59 | — | **0.735** | Prof `[0.353, 1.463]` | Excludes plate-edge bias (`r >= 4°` has 33% less `D9`) |

Four clear takeaways emerge from these tests:

1. **Adjusting for Dust & Depth Without Dropping Any Plates Shifts the Pooled Ratio to `1.03` (Wide CI on 8 Plates):** Leaving all `635` plates in place, the raw pooled shadow ratio is `0.580 [0.129, 1.160]`. Simply controlling *a priori* for independent physical plate properties—dust reddening $E(B-V)$, Gaia depth completeness, stellar FWHM, Galactic latitude, Ecliptic latitude, and exposure time—in an NB2 regression across all `632` plates with complete covariates brings the shadow incidence-rate ratio to **`1.028 [0.299, 3.531]` ($p = 0.965$)**—consistent with `1.0`, though `8` shadowed plates cannot settle the full-plate rate tightly on their own. Sensitivity analysis shows why the raw ratio shifts so strongly: two heavily obscured plates (`XE472`, $N=13$, $E(B-V)=0.395$; `XE532`, $N=12$, $E(B-V)=0.258$) sit inside the dusty Taurus–Perseus region, where **all `9` unshadowed neighbor plates within $9^\circ$** have a **median of just `18` detections per plate** (`7/9` have $\le 35$, vs. `131` survey-wide).
2. **Unattenuated Within-Plate MLE Confirms No Shadow Drop Across Partial Plates:** Even after removing conditioning attenuation via the exact Conditional-Poisson MLE, matching the `6` partially shadowed plates against the empirical 2D plate-density map of the `562` unshadowed plates yields **`ρ_MLE = 0.968` (95% profile CI `[0.806, 1.160]`, night-bootstrap `[0.700, 2.056]`)**—directly inside our 1,000-draw placebo-shadow IQR (`[0.923, 1.062]`, median `0.994`), and excluding `0.35` cleanly. Omitting `XE415` gives **`1.077 [0.770, 1.502]`**.
3. **Inside `RA ∈ [100°, 250°], Dec > 3°`, Only Two Shadowed Plates Remain:** Restricting *a priori* to Villarroel et al.'s (2025) sky footprint avoids Taurus–Perseus without touching counts and leaves `239` plates (`255` object-level). The pooled ratio is **`0.491`** (`D9 = 0.218`) and NB2 dust-adjusted `IRR = 0.551`. However, **only `2` shadowed plates (`XE369`, $N=94$, $f=0.448$; and `XE422`, $N=122$, $f=1.000$) fall inside this box**, which makes bootstrap and clustered-SE intervals artificially tight. A direct 50,000-draw **2-plate permutation test** across those 239 plates gives **`p = 0.071`** (`D9`: `p = 0.190`), and the one partial plate inside the box (`XE369`) shows **no drop across its own shadow boundary** (`ρ_MLE = 1.122 [0.746, 1.681]`, empirical density `0.852`). Thus Palomar lacks statistical power inside `RA 100–250°` to distinguish `0.5` from `1.0`.
4. **Why Top-Decile `D9` Gives `0.384 [0.003, 0.967]`:** We examined all 10 ML score deciles (`D0 → D9`, **Figure 7B**). The pooled shadow ratio does **not** decrease smoothly with ML score: `D0 = 0.710`, `D1 = 0.746`, `D2 = 0.752`, `D3 = 0.587`, `D4 = 0.525`, `D5 = 0.454`, **`D6 = 0.264 [0.092, 0.516]`**, **`D7 = 0.651`**, **`D8 = 0.731`**, and **`D9 = 0.384 [0.003, 0.967]`**. Inspecting `scored_catalog.zip` reveals the exact mechanism behind `D9`'s extreme clustering (`Fano = 171.6×`, `175/635` plates have zero `D9` rows): **plate-level tags (`plate_quality_GOOD`, `plate_quality_MODERATE`, `plate_elongation_mean`) are among the top SHAP drivers of `D9`**. Just **`40` `MODERATE`-quality plates hold `38.2%` of all `D9` candidates (`4,124` rows, `103.1/plate`)**, whereas the **`595` `GOOD`-quality plates average only `11.2/plate`** (a `9.2×` jump). Because **all `8` shadowed plates are labeled `GOOD` (`0` are `MODERATE`)**, pooling `GOOD` and `MODERATE` plates inflates the `D9` denominator by `52%`. Comparing `D9` strictly within the `595` `GOOD` plates shifts the pooled ratio straight back to **`0.582 [0.005, 1.361]`**—identical to the unfiltered catalog (`0.580`). Likewise, `D9`'s empirical-density within-plate MLE is **`0.735 [0.353, 1.463]`**, and a 20,000-shuffle plate-permutation test across all 635 plates gives **`p = 0.291`**.
5. **Palomar Relative-FWHM Stratification:** Across all `107,669` candidates with both `red_fits_fwhm` and Hill stellar FWHM (**Figure 7C**), the **all-sky pooled** shadow ratio is flat from narrow to broad sources (`<1.0×`: `0.642`, `1.0–1.35×`: `0.581`, `1.35–1.75×`: `0.593`, `1.75–2.25×`: `0.550`, `>=2.25×`: `0.557`). On the 6 partial plates, empirical-density MLE climbs from **`0.593 [0.369, 0.928]` (`<1.0×`)** to **`1.838 [1.033, 3.288]` (`>=2.25×`)**. Per-plate inspection shows this tilt is driven by **`XE415`** (`335/708` partial-plate sources), whose shadowed east half has a **`3.48×` excess of broad blobs (`>=2.25×`)** alongside a **`0.59×` deficit of narrow ones (`<1.0×`)**, while conserving total candidate density at **`0.925`**—the signature of a cross-plate PSF/focus width gradient rather than disappearing glints.

#### 3.1.3 Palomar Atmospheric Nuclear-Test Timing (`633` Pre-Sputnik Plates)
**Table 2** and **Figure 5A** summarize the calendar and plate-level nuclear tests (`data/palomar/v2/calendar.csv`, `rates.csv`, `models.csv`, `campaigns.csv`).

**Table 2. Archive 1 — Palomar POSS-I Nuclear-Test Timing (`N = 633` Pre-Sputnik Plates, `68` Year-Month Clusters)**

| Window & Model | Sample | Exposed / Unexposed | Rate Ratio (IRR) | 95% CI | Placebo $p$ / Note |
|---|---|---:|---:|---:|---|
| **2,718-Day Calendar Breakdown** | | | | | |
| Published Binary Calendar (`±1 d`, log) | 2,718 d | `54/347` vs `255/2371` | 1.447 | [0.912, 2.030] | Exact match to `107,862` rows |
| Pure Dome-Open Schedule (STScI log) | 2,718 d | `54/347` vs `258/2371` | 1.430 | [0.900, 2.009] | Uses zero transient data |
| Pure Dome-Open Schedule (Calibrated) | 2,718 d | `46/347` vs `268/2371` | 1.173 | [0.707, 1.692] | All 937 log plates: `1.042` |
| Observing Nights Only (Any Transient) | 308–309 d | `46/46` vs `262/262` | **1.000** | [1.000, 1.000] | Every represented night has $\ge 1$ row |
| **Plate-Level Models (Exposure Offset)** | | | | | |
| `US 0–2 d` Unadjusted Per-Plate / Per-Min | 633 pl | `60` vs `573` pl | `1.262` / `1.178` | `[0.896, 1.555]` / `[0.818, 1.474]` | Month-block bootstrap |
| **`US 0–2 d` NB2 (`year_factors`)** | **633 pl** | **`60` vs `573` (12 mo)** | **1.009** | **[0.748, 1.360]** | **`p_placebo = 0.812` (`121` cals)** |
| **`US 0–2 d` NB2 Sunlit-Only (`year_factors`)** | **625 pl** | **No shadow plates** | **1.026** | **[0.757, 1.389]** | **Rules out shadow dilution (`sky_dust`: `1.004`)** |
| `US 0–2 d` NB2 (`sky_dust` / `no_year_dummies`) | 633 pl | `60` vs `573` pl | `0.978` / `1.049` | `[0.781, 1.224]` / `[0.863, 1.274]` | Poisson `year_factors`: `1.036 [0.772, 1.390]` |
| `US 0–72 h` Exact NB2 (`year_factors`) | 633 pl | `52` vs `581` (13 mo) | **0.957** | **[0.780, 1.173]** | `p_placebo = 0.910` (`143` cals) |
| `US ±1 d` NB2 (`year_factors` / `sky_dust`) | 633 pl | `42` vs `591` (9 mo) | **`1.137`** / `1.029` | `[0.918, 1.407]` / `[0.856, 1.236]` | `p_placebo = 0.309`; sunlit NB2: `1.149` |
| `US ±1 d` Poisson (`year_factors`) | 633 pl | `42` vs `591` (9 mo) | 1.247 | [1.003, 1.551] | Excl. Mar 1955: `1.328 [0.976, 1.809]` |
| `US PST 0–2 d` / `Site-Date 0–2 d` NB2 | 633 pl | `55` / `57` pl | **`0.951`** / **`0.950`** | `[0.758, 1.194]` / `[0.763, 1.184]` | `p_placebo = 0.919` / `0.917` |
| `Worldwide ±1 d` NB2 (`year_factors`) | 633 pl | `98` vs `535` (18 mo) | **0.931** | **[0.784, 1.105]** | Sunlit NB2: `0.937 [0.788, 1.115]` |

Every Negative Binomial model across all `6` windows, all covariate sets, and both full (`633`) and sunlit-only (`625`) samples spans `1.0` (`0.86–1.15`), with shifted-calendar placebo $p = 0.31\text{–}0.92$. Dropping any single US test campaign (`campaigns.csv`) keeps `US 0–2 d` NB2 in `0.89–1.19` and `US ±1 d` NB2 in `1.06–1.20` (all crossing `1.0`), and switching `XE098` and `XE128` back to Palomar log dates changes NB2 by $\le 0.003$. Replacing raw counts with **ML probability-weighted plate sums (`score_sum`)** in month-clustered quasi-Poisson models on actual observing dates (`data/palomar/v2/nuclear_ablation.csv`) gives the same result: `US 0–2 d` moves from `1.259 [0.937, 1.692]` (exposure offset only) to **`1.076 [0.812, 1.426]`** (`+ completeness`), **`0.962 [0.734, 1.260]`** (`sky_dust`), and **`1.063 [0.729, 1.551]`** (`year_factors`); `US ±1 d` gives **`1.020 [0.782, 1.330]`** (`sky_dust`) and **`1.235 [0.914, 1.670]`** (`year_factors`). Because intervals like `[0.75, 1.36]` (`US 0–2 d`) and `[0.92, 1.41]` (`US ±1 d` NB2; Poisson `1.25 [1.00, 1.55]`) still accommodate a modest excess, the Palomar plate-level nuclear window is properly described as **consistent with `1.0` / inconclusive** rather than ruling out every small effect.

**Single-Covariate Ablation & Why Window Plates Are Deeper (`Table 2b`):**
To see which variable drives the shift from raw `1.26` to `1.01`, **Table 2b** adds each physical covariate one at a time on top of the exposure-time offset across all `633` pre-Sputnik plates (`scripts/palomar/06_palomar_nuclear_ablation_weather.py`, `data/palomar/v2/nuclear_ablation_weather.json`). Exposure time alone lowers `US 0–2 d` NB2 from `1.262` to `1.181`, and adding **any one** of Hill's Gaia depth completeness (`1.008`), Galactic latitude $|b|$ (`1.028`), dust reddening $\ln(1+E(B-V))$ (`1.021`), or seasonal day-of-year (`1.040`) brings the rate ratio straight to `~1.0` (while stellar FWHM alone leaves it at `1.179`).

**Table 2b. Palomar Nuclear Single-Covariate NB2 Ablation (`N = 633` Pre-Sputnik Plates, `68` Year-Month Clusters)**

| Model Specification | `US 0–2 d` NB2 (`60` exp.) | `US 0–2 d` 95% CI | `US ±1 d` NB2 (`42` exp.) | `US ±1 d` 95% CI |
|---|---:|---:|---:|---:|
| Raw per-plate (no offset) | 1.262 | [1.023, 1.557] | 1.270 | [0.966, 1.671] |
| Exposure offset only (`ln(exp/45)`) | 1.181 | [0.943, 1.479] | 1.203 | [0.893, 1.620] |
| `+ Hill depth completeness` alone | **1.008** | [0.787, 1.291] | **1.054** | [0.772, 1.440] |
| `+ Galactic latitude |b|` alone | **1.028** | [0.835, 1.265] | **1.028** | [0.835, 1.267] |
| `+ Dust ln(1 + E(B-V))` alone | **1.021** | [0.831, 1.254] | **1.063** | [0.827, 1.367] |
| `+ Dust ln E(B-V)` alone | **0.950** | [0.770, 1.172] | **1.006** | [0.800, 1.265] |
| `+ Season (sin/cos DOY)` alone | **1.040** | [0.852, 1.270] | **1.070** | [0.856, 1.337] |
| `+ Seeing ln(FWHM)` alone | 1.179 | [0.948, 1.465] | 1.185 | [0.905, 1.552] |
| `+ Year indicators` alone | 1.218 | [0.859, 1.726] | 1.298 | [0.995, 1.692] |
| `+ 4 physical (comp, |b|, dust, FWHM)` | **0.948** | [0.774, 1.161] | **0.956** | [0.793, 1.153] |

Across the survey, `US 0–2 d` plates are deeper (`mean completeness = 0.749` vs. `0.658`, $+0.091$) primarily because US test campaigns clustered in spring when Palomar observed high Galactic latitudes near the north Galactic pole (survey-wide, completeness correlates strongly with $|b|$ at $r = +0.63$ and $-\ln(1+E(B-V))$ at $r = -0.69$). Even comparing exposed plates against unexposed plates from the **same `YYYY-MM` month**, the plate-weighted difference averages $+0.081$ across the `53` exposed plates in the `9` shared months (`YYYY-MM` fixed-effects OLS: $+0.052 \pm 0.030$, $p = 0.082$). Decomposing all `9` shared months resolves why: only **`4/9` months are positive** (unweighted mean $+0.008$, median $-0.017$), and the entire positive gap comes from just **two months** (`1951-11` and `1955-03`, holding `34/53` exposed plates; excluding both leaves $-0.021 \pm 0.041$, $p = 0.62$):
- **`1951-11` (`+0.153`, `9` vs. `7` plates) — Galactic-plane pointing:** Five of the `7` unexposed plates (`XE306`, `XE361`, `XE421`, `XE418`, `XE481`) lay inside the dusty Milky Way plane ($|b| = 2.4^\circ\text{–}9.0^\circ$, mean $|b| = 13.8^\circ$, $E(B-V) = 0.400$, completeness `0.42–0.53`), whereas the `9` window plates averaged $|b| = 27.0^\circ$ and $E(B-V) = 0.189$ (with *higher* San Diego cloud cover on window nights, `37%` vs. `17%`).
- **`1955-03` (`+0.134`, `25` vs. `7` plates, *Operation Teapot*) — one Galactic-plane plate plus regional clear weather:** On unexposed `1955-03-19` (`7%` clouds), the `3` high-latitude plates matched the window depth (`0.78–0.82`), while `XE601` sat on the Galactic equator ($|b| = 0.8^\circ$, $E(B-V) = 0.802$, completeness `0.371`). On unexposed `1955-03-27`, San Diego daily cloud cover (`VASCO-ML` weather series) jumped to **`71%`** with `4.28"` seeing and completeness dropped to **`0.540`** (`XE222`, `XE505`), whereas `0–2 d` nights around *Tesla* (`03-01`), *Bee*/*Ess* (`03-22..25`, `17` plates), and *Apple-1*/*Wasp Prime* (`03-31`) had **`0–3%` clouds** and completeness `0.76–0.83`—consistent with the Nevada Test Site holding atmospheric shots for clear Mojave/Southern California high-pressure weather ~250 miles northeast of Palomar. Adding $|b| + \ln(1+E(B-V))$ inside the `YYYY-MM` fixed-effects regression cuts the all-633-plate within-month completeness gap from `+0.052` ($p = 0.082$) to **`+0.028` ($p = 0.171$)**.

![Figure 5: Palomar POSS-I Full-Catalog Nuclear & Earth's-Shadow Reanalysis](../figures/fig5_palomar_v2_ratios.png)

#### 3.1.4 Header-Verified DSS Red vs. Blue Morphology
Checking FITS headers on our archived STScI DSS cutouts (`data/palomar/v2/cutouts.csv`, **Figure 6**) confirms decimal-hour `DATE-OBS` encoding (`06:67` = `06:40 UT`) and exact modeled obscuration on both shadowed (`08L9/XE422`, `100.0%`; `08RS/XE472`, `98.5%`) and sunlit (`06DF/XE322`, `06OE/XE323`, `0.0%`) fields. Both shadowed and sunlit plates show crisp Red-only point-like dots absent from Blue plates.

![Figure 6: Header-Verified DSS POSS-I Red vs Blue Cutouts](../figures/fig6_palomar_red_cutouts_v2.png)

---

### 3.2 Archive 2: Harvard DASCH DR7 (`858` Clean Matched Plates)

**Sky Validation:** IMCCE SkyBoT cross-matching recovered three pre-Sputnik main-belt asteroids across five Harvard exposures—`(2117) Danmark` ($\Delta = 4.2''$), `(1967) Menzel` ($\Delta = 6.9''\text{–}11.4''$), and a 62-year precovery of `(11732) 1998 KX48` (`1936-07-15`, $\Delta = 4.4''$)—verified directly on raw FITS cutouts (**Figure 1**).

![Figure 1: Real Harvard DASCH DR7 FITS Scan Verification](../figures/fig1_fits_cutouts.png)

**Table 3**, **Figure 2**, and **Figure 7C–D** show the full Harvard results, including the **star-free Monte Carlo baseline** and **relative-FWHM breakdown down to `< 0.50×`** (`data/v2/harvard.csv`, `v21_archives_beatriz_audit.json`).

**Table 3. Archive 2 — Harvard DASCH DR7 Replication, Star-Free MC Baseline & Relative-FWHM Breakdown**

| Arm / Check | Pairs ($N$) | Condition A | Control B | Rate Ratio | 95% Boot CI | Exact Paired $p$ |
|---|---:|---:|---:|---:|---:|---:|
| **Arm 1: Pre-Sputnik 3D Shadow (1935–1953)** | | **Shadow** | **Sunlit** | | | **$p_{\mathrm{def}}$** |
| Depth Check: Matched ATLAS Stars (not a divisor) | 241 | 8,725 | 8,901 | 0.980 | [0.950, 1.010] | 0.103 |
| **Tier 2 [PRIMARY] As-Run (Asteroid-Subtracted)** | **241** | **93** | **100** | **0.930** | **[0.588, 1.470]** | **0.395** |
| **Star-Free Monte Carlo Random-Point Baseline (0 Stars)** | **241 (482 pl)** | **89.90 obs** | **93.89 exp** | **0.958** | **[0.728, 1.191]** | **Exp-weighted MC** |
| J2000-Precessed Strict All-5-Epoch Umbra | 223 | 82 | 98 | 0.837 | [0.516, 1.340] | 0.245 |
| Strict Airmass Gap $\le 0.35$ / Deep $m_{\lim} \ge 16.5$ | 232 / 56 | `88/99` · `37/39` | — | `0.889` / `0.949` | `[0.56, 1.39]` / `[0.46, 1.82]` | `0.327` / `0.470` |
| Non-Defect (`bit25 = 0`) / Original $15^\circ$ Grid | 241 / 75 | `35/43` · `36/27` | — | `0.814` / `1.333` | `[0.41, 1.77]` / `[0.67, 2.93]` | `0.326` / `0.813` |
| **Relative-FWHM Bins (Raw Round Unmatched, Down to `<0.50×`)** | | | | | | |
| `< 0.50×` Stellar FWHM (Sub-Stellar Pinpoints) | 241 | **39** | **40** | **0.975** | [0.588, 1.560] | 0.500 |
| `0.50–0.70×` Stellar FWHM (Narrow; SkyBoT: `38 vs 50`) | 241 | 38 | 51 | 0.745 | [0.444, 1.262] | 0.160 |
| `0.70–0.90×` Stellar FWHM (Slightly Narrow) | 241 | 27 | 23 | 1.174 | [0.622, 2.500] | 0.726 |
| `0.90–1.15×` Stellar FWHM (Stellar) | 241 | 19 | 10 | 1.900 | [0.750, 7.000] | 0.936 |
| `1.15–1.50×` / `1.50–2.00×` Stellar FWHM (Broad) | 241 | `7/12` · `3/4` | — | `0.583` / `0.750` | `[0.11, 1.60]` / `[0.0, 4.0]` | `0.206` / `0.500` |
| **Arm 2: Post-1965 Shallow Damon Control** | 148 | 13 | 3 | 4.333 | [0.833, 20.00] | 0.973 |
| **Arm 3: 1945–1956 Sunlit Nuclear Windows ($\pm 1\text{ d}$)** | | **In-Win** | **Out-Win** | | | **$p_{\mathrm{exc}}$** |
| Tier 2 Initial (`>7 d`) / Strict `>10 d` Dropped | 40 / 35 | `12/10` · `8/2` | — | `1.200` / `4.000` | `[0.50, 7.00]` / `[0.67, 11.0]` | `0.438` / `0.125` |
| **Tier 2 Live-Rematched `>10 d` Controls** | **39** | **12** | **10** | **1.200** | **[0.222, 10.00]** | **0.467** |
| Tier 2c (`bit25 = 0`) Live-Rematched `>10 d` | 39 | 5 | 8 | 0.625 | [0.000, 5.000] | 0.688 |

Harvard shows no bright blue shadow deficit across every sensitivity cut, across our **star-free Monte Carlo random-point baseline (`0.958 [0.728, 1.191]`)**, and across every relative-FWHM bin—including sub-stellar pinpoints `< 0.50×` (`39` vs. `40`, `RR = 0.975`, $p = 0.500$). At 95% confidence, pre-Sputnik sunlit excess at $m \lesssim 16.5$ is $\le 1.22\text{ glints deg}^{-2}\text{ hr}^{-1}$. Our early pilot also showed how easily unmatched plate batches fake a shadow drop (**Figure 3**): before restricting matches to `|Δyr| <= 3 yr`, flawed 1937/1945 glass batches paired against clean 1952 nights created a fake $-41.4\%$ deficit ($p = 0.0045$) that vanished once epochs were matched (`70` vs. `70` pair wins).

![Figure 2: Harvard DASCH DR7 Replication & Sensitivity Checks](../figures/fig2_harvard_v2.png)

![Figure 3: Anatomy of the Emulsion-Batch False-Positive Trap](../figures/fig3_emulsion_trap.png)

---

### 3.3 Archive 3: Heidelberg HDAP Simultaneous Twin-Tube Survey (`228` Clean Plates)

**Table 4**, **Figure 4**, **Figure 7C–D**, and **Figure 8** present the Heidelberg results using our **original pre-specified `FWHM >= 0.38×` selection as primary**, together with the full `0.30 → 0.60×` FWHM sensitivity ladder, star-free Monte Carlo baselines, real-FITS flash injection, and individual audit of **all `24` unexplained twin matches** (`data/v2/v21_archives_beatriz_audit.json`, `data/hdap/hdap_24_unexplained_audit.csv`).

**Table 4. Archive 3 — Heidelberg HDAP Simultaneous Twin-Tube Results (Original `FWHM >= 0.38×` Primary), FWHM Ladder & Flash Injection**

| Test / Threshold / Regime | Exposure / Pairs | Shadow (or A) | Sunlit (or B) | Rate Ratio | 95% CI / Random Background / Note |
|---|---:|---:|---:|---:|---|
| **HDAP Shadow Arm (`50` pairs, `200` plates, 1920–1933)** | **Exact unmasked** | **19.995 deg²·hr** | **20.181 deg²·hr** | `127.06 vs 128.28 hr` | `50/50` mid & end inside J2000 umbra |
| Single-Plate Non-Gaia Flaws ($\mathrm{SNR} \ge 4.5$) | 50 twin pairs | 5,691 | 6,226 | **0.914** | `[0.63, 1.32]`, $p_{\mathrm{def}} = 0.346$; **Star-Free MC: `0.960 [0.776, 1.143]`** |
| **Tier A [ORIGINAL `>=0.38×` PRIMARY]: All Twins** | **50 pairs (`99.7%` killed)** | **12** | **15** | **0.800** | **`[0.273, 2.600]`, $p_{\mathrm{def}} = 0.428$; bg `8.25 / 12.25`; Star-Free MC `0.880`** |
| **Tier A [ORIGINAL `>=0.38×`]: Unexplained Twins** | **50 pairs** | **4** | **8** | **0.500** | **`[0.077, 3.000]`, $p_{\mathrm{def}} = 0.328$; Star-Free MC `0.672 [0.147, 1.496]`** |
| **Tier B [ORIGINAL `>=0.38×`]: Unexplained Twins** | **50 pairs** | **10** | **13** | **0.769** | **`[0.286, 2.333]`, $p_{\mathrm{def}} = 0.391$; bg `14.75 / 19.75`; Star-Free MC `0.861`** |
| **Leave-Out `B4447a/B4448b` (`886` flaws, `bg_B=7.75`)** | **49 pairs** | **`4` (TA) · `10` (TB)** | **`4` (TA) · `5` (TB)** | **`1.000` / `2.000`** | **TA `[0.20, 4.00]`, $p=0.656$; TB `[0.71, 8.00]`, $p=0.940$** |
| **FWHM Threshold Sensitivity Ladder (All / Unexplained)** | | | | | |
| `>= 0.30×` (Looser) | 50 pairs | `23` (TA) · `60` (TB) | `28` (TA) · `70` (TB) | `0.821` / `0.857` | Random bg TA `22.25 / 26.50` |
| `>= 0.38×` (**Original Primary**) | 50 pairs | `12` (`4` unex) | `15` (`8` unex) | `0.800` (`0.500`) | Random bg TA `8.25 / 12.25` |
| `>= 0.50×` (Intermediate) | 50 pairs | `4` (`0` unex) | `5` (`2` unex) | `0.800` (`0.000`) | TB unex: `1 vs 3` (`0.333`) |
| `>= 0.60×` (Post-Hoc Strict; **kills 14/22 real stars**) | 50 pairs | `3` (`0` unex) | `2` (`1` unex) | `1.500` (`0.000`) | TB unex: `1 vs 1` (`1.000`) |
| **Single-Plate Relative-FWHM Strata ($\mathrm{SNR} \ge 4.5$)** | | | | | |
| `< 0.38×` / `0.38–0.60×` / `0.60–0.85×` | 50 pairs | `4,619` / `3,795` / `562` | `4,159` / `4,193` / `908` | `1.111` / `0.905` / `0.619` | $p = 0.685$ / `0.296` / `0.338` (all CIs span `1.0`) |
| `0.85–1.15×` / `1.15–2.30×` | 50 pairs | `515` / `842` | `525` / `650` | `0.981` / `1.295` | $p = 0.470$ / `0.689` |
| **HDAP Nuclear Arm (`7` pairs, `28` plates, 1945–1957)** | `1.084` vs `0.968` | `2` (`0` unex) | `6` (`1` unex) | `0.333` / `0.000` | $p_{\mathrm{exc}} = 1.000$; `#24` = bad Tube B scan block |
| **2,400-Source Real FITS Flash Injection (`N=160/pt`)** | **Peak SNR** | **Orig. `0.38×` Tier A** | **Orig. `0.38×` Tier B** | **Post-Hoc `0.60×`** | **Sensitivity Takeaway** |
| Crisp Brief Glint (`0.45×` stellar FWHM, no drift) | `SNR ~ 9.6–11.0` | **`79.4%` (`64–95%`)** | **`79.4%`** | `0.0%` | **Retained by original `0.38×` cut; killed by `0.60×`** |
| Moderate PSF (`0.70×`) / Full Stellar PSF (`1.0×`) | `SNR ~ 10–15` | **`91–98%`** | **`91–98%`** | `70–92%` | High recovery under original `0.38×` cut |

**Individual Forensic Audit of All 24 Unexplained Heidelberg Candidates (Figure 8):**
Retaining our original `FWHM >= 0.38×` cut leaves **`24`** unexplained twin matches across the entire survey (`4` shadow Tier A, `8` sunlit Tier A, `6` shadow Tier B, `5` sunlit Tier B, and `1` out-of-nuclear Tier A). Inspecting every single candidate individually (`data/hdap/hdap_24_unexplained_audit.csv`, **Figure 8**) establishes three clear facts without tuning any threshold:

1. **Random Flaw Coincidences Account for 100% of the Unexplained Counts:** Shifting Tube A by $(\pm 30'', \pm 30'')$ relative to Tube B yields **`8.25` shadow vs. `12.25` sunlit** random Tier A overlaps and **`14.75` shadow vs. `19.75` sunlit** random Tier B overlaps—meaning the observed unexplained counts (`4 vs 8` Tier A; `10 vs 13` Tier B) sit *below* the empirical random-overlap background in both arms.
2. **One Flaw-Dense Sunlit Pair Explains the Apparent `4 vs 8` Imbalance:** Just **one** sunlit pair—**`B4447a_B4448b`** (Orion, 1920-12-16, WCS RMS `2.03"/1.90"`, a 6th-mag star centered in the field, and **`886` single-plate flaws**, the highest in the entire survey)—produces **`8` of the `13` sunlit unexplained matches** (`4/8` Tier A and `4/5` Tier B). Shifting that single pair by $\pm 30''$ produces **`7.75` random Tier B coincidences (`5.25` Tier A)**, matching the observed `8` (`4` Tier A) almost identically, and all 8 have random-direction sky offsets of `2.55"–4.01"` (whereas real Pan-STARRS stars on that same pair lock to `0.76"–1.22"`). Across the other `49` clean pairs, unexplained matches are **`4` shadow vs. `4` sunlit** in Tier A (`RR = 1.000`, $p = 0.656$) and **`10` shadow vs. `5` sunlit** in Tier B (`RR = 2.000`, $p = 0.940$).
3. **Visual Stamp Audit (`Figure 8`):** Across all `24` unexplained matches, **`22/24` (`91.7%`) sit at wide sky separations (`2.38"–4.03"`, median `3.50"`)**—matching the outer-annulus geometry expected for chance overlaps within $4.2''$, compared to `20/42` (`47.6%`, median `2.39"`) below `2.3"` for verified persistent Pan-STARRS stars. The only **two** unexplained matches with separation `< 2.3"` resolve immediately on visual inspection: **`#1` (`B5984a_B5985b`, `2.22"`, shadow Tier B)** is the photographic halo shoulder of a $B_P = 12.86$ star `17.6"` away (verified in Legacy DR10, **Figure 4A**), and **`#24` (`B7636a_B7637b`, `1.92"`, out-of-nuclear Tier A)** sits on a **corrupted checkerboard FITS scan block on Tube B** (**Figure 8**, bottom right).

![Figure 4: Heidelberg Simultaneous Twin-Tube Hardware, Halo Resolution & Flash Injection](../figures/fig4_heidelberg_v2.png)

![Figure 7: Diagnostic Checks Across All Three Archives](../figures/fig7_v21_beatriz_diagnostics.png)

![Figure 8: Raw Tube A & Tube B Cutouts of ALL 24 Unexplained Heidelberg Twin Matches](../figures/fig8_hdap_all24_stamps.png)

---

## 4. Discussion & Open Questions

Combining our full Palomar reanalysis with `1,086` independent original glass negatives from Harvard and Heidelberg leads to four clear conclusions:

1. **Palomar's Shadow & Nuclear Signals Do Not Require Reflective Orbital Objects:** Keeping all `635` Palomar plates, adjusting *a priori* for dust, depth, seeing, and sky latitude brings the all-plate shadow NB2 ratio from `0.61` to **`1.03 [0.30, 3.53]` ($p = 0.965$)**—consistent with `1.0`, though wide on `8` shadowed plates. Inside the `6` partial-shadow plates, the unattenuated Conditional-Poisson MLE weighted by the unshadowed plate-density map is **`0.97 [0.81, 1.16]`** (boot `[0.70, 2.06]`), right inside 1,000 random placebo draws (`0.99`). Inside the `RA ∈ [100°, 250°], Dec > 3°` sky box, only `2` shadowed plates remain (`2-plate permutation p = 0.071`; `XE369` within-plate MLE `1.12`). The top ML decile `D9` (`0.38`) is non-monotonic across `D0–D9` and is pulled down by `40` `MODERATE`-quality plates that contain `38%` of `D9` while zero shadowed plates are `MODERATE` (within `GOOD` plates, `D9 = 0.58`; empirical within-plate MLE `0.74`; plate-permutation $p = 0.29$). On the nuclear side, every plate-level NB2 model across all `6` windows—including the `625` sunlit-only plates (`1.03`) and ML probability-weighted (`score_sum`) quasi-Poisson models (`0.96–1.06`)—is consistent with `1.0`, with single-covariate ablation showing that exposure time plus any one of depth completeness (`1.01`), Galactic latitude (`1.03`), or dust (`1.02`) accounts for the raw `1.26` excess (and within-month depth differences trace to Galactic-plane pointing in `1951-11` and clear Mojave/Southern California weather plus `XE601` in `1955-03`). Because Palomar's plate-level nuclear CIs (`[0.75, 1.36]` for `US 0–2 d`, `[0.92, 1.41]` for `US ±1 d`) remain wide, Palomar alone is inconclusive regarding modest effects.
2. **Independent Original Negatives Replicate Neither Pattern:** Across `858` Harvard plates and `228` Heidelberg simultaneous twin plates, neither matched pairs nor **pure star-free Monte Carlo random-point baselines** (`0.96` Harvard, `0.88–0.96` Heidelberg) show an Earth's-shadow drop or nuclear spike. Relative-FWHM stratification down to sub-stellar pinpoints (`< 0.50×` Harvard: `0.98`; `< 0.38×` Heidelberg: `1.11`) likewise shows no narrow-PSF deficit.
3. **Why Pre-Specified Thresholds & Visual Audits Matter:** Keeping Heidelberg's pre-specified `FWHM >= 0.38×` cut (rather than applying a stricter `0.60×` filter that removes brief `0.45×` glints) strengthens the twin-tube test: our pipeline retains `64–95%` recovery even for crisp `0.45×` flashes at $\mathrm{SNR} \sim 10$, yet all `24` unexplained matches sit below the empirical $\pm 30''$ random-overlap background and resolve on individual inspection (**Figure 8**).
4. **What Remains Open:** Harvard and Heidelberg are mainly blue-sensitive and `2–4 mag` shallower ($m_{\lim} \approx 15\text{–}18.2$) than POSS-I `103a-E` red plates ($R \approx 20$). A strictly faint ($R = 18\text{–}20$) or red-only population on Palomar plates cannot be ruled out by shallower blue archives. The decisive next step is direct microscopic inspection of **Caltech's original POSS-I glass negatives** (to separate real sky photons from 2nd/3rd-generation contact-copy pinholes) alongside pre-registered J2000 shadow tests on deeper pre-1957 original-negative collections (such as APPLAUSE DR4, Lick 20-inch Astrograph, and Mt. Wilson plates).

---

## 5. Reproducibility

Every calculation, table, figure, and test runs offline using only **`Python 3.9+` standard library and `clang`** (zero third-party Python packages):

```bash
# 1. Run offline unit & archived data-invariant test suite
python3 -m unittest discover -s tests -v

# 2. Re-run full Palomar analyses (downloads & SHA-256-verifies inputs)
python3 scripts/palomar/04_palomar_v2_full_audit.py --fetch
python3 scripts/palomar/05_palomar_v21_beatriz_tests.py --fetch
python3 scripts/palomar/06_palomar_nuclear_ablation_weather.py --fetch

# 3. Re-run Harvard + Heidelberg archive analyses
python3 scripts/audit_archives_v2.py
python3 scripts/07_v21_fwhm_mc_and_hdap_audit.py

# 4. Re-generate publication figures (macOS Swift CoreGraphics, offline)
python3 scripts/06_generate_v2_figures.py
python3 scripts/08_generate_v21_figures.py
```

---

## Appendix A: Revision Notes (`v1.0.2 → v2.0.1 → v2.1.0`)

- **`v1.0.2 → v2.0.1`:** Following Dr. Beatriz Villarroel's feedback that `v1` used SVO's `5,399`-source `Set R` subset (which leaves 93 northern plates empty), `v2` replaced `Set R` with the full `107,875`-source `VASCO-ML v2.0.0` + Hill (`v1.4`) reanalysis, fixed STScI decimal-hour timestamps (`06:67` = `06:40 UT`), fixed IAU 1976 J2000 precession across all three archives, corrected mislabeled cutout `SU_SetR_1` (`XE472`), rematched Harvard's `>10 d` nuclear controls live, and added 2,400-source real-FITS flash injection on Heidelberg. Full details in [`docs/V2.md`](../docs/V2.md); superseded `v1` figures in [`figures/legacy-v1/`](../figures/legacy-v1/).
- **`v2.0.1 → v2.1.0`:** Following Beatriz Villarroel's detailed 8-point review of `v2.0.1`, we: (1) kept all 635 Palomar plates in primary analyses and added an all-plate dust/depth/sky NB2 regression (`IRR = 1.028, p = 0.965`); (2) explicitly noted naive within-plate conditioning attenuation and added the exact unattenuated Conditional-Poisson MLE (`0.968 [0.806, 1.160]`); (3) tested her *a priori* `RA ∈ [100°, 250°], Dec > 3°` sky box (`0.491`, 2 shadowed plates, permutation $p = 0.071$, `XE369` MLE `1.122`); (4) reverted Heidelberg's primary selection to the original `FWHM >= 0.38×` cut, added the `0.30 → 0.60×` sensitivity table, and individually audited & plotted all `24` unexplained twin matches (**Figure 8**); (5) added pure star-free Monte Carlo random-point baselines on Harvard (`0.958`) and Heidelberg (`0.861–0.960`); (6) stratified shadow ratios by relative FWHM across all three archives (**Figure 7C**); (7) expanded the `D0 → D9` ML decile & `plate_quality` audit (**Figure 7B**); and (8) simplified the manuscript prose throughout for clarity.
- **`v2.1.1 / v2.1.2`:** Made all figures and text fully standalone; following independent verification and feedback from Brian Doherty and Stephen Bruehl, added **Table 2b** (single-covariate Palomar nuclear NB2 ablation), ML probability-weighted (`score_sum`) quasi-Poisson models on actual observing dates, the within-month completeness decomposition (`1951-11` Galactic-plane pointing and `1955-03` Operation Teapot clear weather + `XE601`), and calibrated confidence-interval phrasing throughout.

---

## Acknowledgments

We warmly thank **Beatriz Villarroel** for two rounds of thorough, constructive critique that substantially strengthened both our methodology and clarity, **Brian Doherty** for independently verifying our `plates.csv` nuclear model and prompting the single-covariate ablation, within-month completeness check, and confidence-interval wording refinements, **Stephen P. Bruehl** for sharing the published ML follow-up paper, and **Donal Hill** for publishing open, reproducible Palomar plate calibrations. This study uses public data from **STScI POSS-I / DSS**, **VASCO-ML (`v2.0.0`)**, **Harvard DASCH DR7**, **Landessternwarte Heidelberg-Königstuhl HDAP** (Klaus-Tschira-Foundation grant No. 00.071.2005, CC0 1.0, via GAVO DC, calibrated with Astrometry.net), **IMCCE SkyBoT**, **ESA Gaia DR3**, **SIMBAD**, **Pan-STARRS DR2**, and **DESI Legacy Imaging Surveys DR10**.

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
