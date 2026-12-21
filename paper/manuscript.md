# A Three-Archive Pre-Sputnik Audit of the Earth's-Shadow Transient Deficit and Nuclear-Test Correlation Across Palomar (POSS-I), Harvard (DASCH DR7), and Heidelberg Simultaneous Twin-Tube (HDAP) Glass Plates

**Authors:** Gautam Sharda (`me@gautamsharda.com`) & Neon (Antigravity, Google DeepMind)  
**Version:** `2.0.1` (Concept DOI: [`10.5281/zenodo.25451744`](https://doi.org/10.5281/zenodo.25451744))  
**Repository & Data:** `https://github.com/GautamSharda/dasch-pre-sputnik-replication` — Complete zero-dependency reproduction pipeline (`Python 3.9+` standard library + two single-file C99 utilities), SHA-256-pinned input manifests, verified CSV/JSON tables, FITS scan cutouts, DSS scans, and simultaneous twin-plate pixel stamps.  
**Pre-Registration & Revision History:** Original Harvard pre-registration preserved in [`docs/PROTOCOL.md`](../docs/PROTOCOL.md); full revision history from `v1.0.2` documented in **Appendix A** and [`docs/V2.md`](../docs/V2.md).

---

## Abstract

Studies of digitized Palomar Observatory Sky Survey I (POSS-I, 1949–1957) red (`103a-E`) glass-plate copies have reported two pre-Sputnik optical-transient anomalies: (i) a $\sim 65\text{–}68\%$ deficit of star-like detections inside Earth's geometric shadow at geosynchronous altitude (Villarroel et al., 2025), and (ii) a $1.45\text{–}3.98\times$ excess of detections near atmospheric nuclear-weapons tests (Bruehl & Villarroel, 2025; Doherty, 2026; Bruehl et al., 2026). Subsequent re-analyses of the POSS-I catalog have sharply diverged (Watters et al., 2026; Doherty, 2026; Hill, 2026; Busko, 2026a, 2026b). Here we combine a full-catalog reanalysis of Palomar POSS-I with two independent, original-negative glass-plate surveys across North America, South Africa, and Europe:

1. **Palomar POSS-I Full Catalog (`VASCO-ML v2.0.0`, $N = 107{,}875$ candidates, $63{,}500$ controls, $635$ northern plates + asteroid-calibrated plate times/depth/dust from Hill, 2026):** Using J2000-precessed, 21-bin exposure-integrated solar-disc geometry, the survey-wide pooled shadow ratio is **`0.580`** (`338.6 / 583.6`, 95% night-bootstrap CI `[0.120, 1.217]`, supported by only `8` plates). Omitting two low-count shadowed plates in dusty Taurus–Perseus—`XE472` ($N=13$) and `XE532` ($N=12$)—shifts the pooled ratio to **`0.928` (`[0.636, 2.721]`)**, and **9 unshadowed neighbor plates within $9^\circ$** share the exact same low-count regime (**median $N = 18$**, vs. survey median `131`), indicating regional sky/dust sparsity rather than Earth's shadow. Inside the `6` resolved partial-shadow plates (`0.817`, reversing to `1.122` without `XE415`), matching against an empirical plate-coordinate density learned from `562` unshadowed plates yields **`0.949` (`[0.859, 1.710]`)**, squarely inside the interquartile range of a 1,000-draw placebo-shadow cross-validation (`median = 0.994`, IQR `[0.923, 1.062]`). Across all `6` US and worldwide nuclear-test windows on the `633` pre-Sputnik plates, every month-clustered Negative Binomial (NB2) specification spans unity—including `US 0–2 d` **`1.009` (`[0.748, 1.360]`, placebo $p = 0.81$)** and a direct **sunlit-only (`625` plates) fit (`1.026 [0.757, 1.389]`)**.
2. **Harvard College Observatory DASCH DR7 (`858` clean matched original negatives across `54` high-latitude Ecliptic patches and `14` telescopes, 1935–1989, $m_{\lim} = 15.0\text{–}18.2$):** Astrometric and transient sensitivity is validated by recovering known 1936–1949 asteroids within arcseconds—including a 62-year precovery of `(11732) 1998 KX48`. Primary asteroid-subtracted Tier 2 detections show **no bright blue Earth's-shadow deficit**: **`93` vs. `100` (`RR = 0.930 [0.588, 1.470]`, $p_{\mathrm{def}} = 0.395$)** across `241` unique-night pairs (`82` vs. `98`, `RR = 0.837`, $p = 0.245$ in the `223`-pair strictly J2000-precessed subset; `37` vs. `39` at $m_{\lim} \ge 16.5$), and **no 1945–1956 nuclear-window excess** (`12` vs. `10`, `RR = 1.200 [0.222, 10.00]`, $p_{\mathrm{exc}} = 0.467$ across `39` strict `>10 d` matched pairs).
3. **Heidelberg Observatory HDAP Simultaneous Twin-Tube Survey (`228` clean Bruce Double Astrograph original negatives, 1920–1957, exact unmasked overlap `19.995` shadow & `20.181` sunlit $\mathrm{deg}^2\cdot\mathrm{hr}$):** Requiring simultaneous detection across two parallel 16-inch refractors eliminates **`99.7%` of `13,132` single-plate flaws** down to `35` strict Tier A matches (`12` shadow vs. `15` sunlit, `RR = 0.800`, $p_{\mathrm{def}} = 0.428$; nuclear `2` vs. `6`, $p_{\mathrm{exc}} = 1.000$; random background `22.2`), leaving `22` verified Pan-STARRS persistent stars/galaxies and **`0` strict unexplained flashes** (a deep Tier B candidate, `B5984a/b`, resolves in Legacy Survey DR10 as the unmasked halo shoulder of a $B_P = 12.86$ star $17.6''$ away). A **2,400-source synthetic flash injection** directly onto real Bruce FITS scans establishes **`89–92%` strict recovery for bright full-PSF (`1.0×`) flashes at $\mathrm{SNR} \ge 10$** (calibrated 95% bound $\le 0.16\text{–}0.19\text{ deg}^{-2}\text{ hr}^{-1}$) while showing `0.0%` strict recovery for crisp sub-second (`0.45×`) glints under an $\mathrm{FWHM} \ge 0.60\times$ filter.

Together, these three archives show that the full-catalog Palomar shadow and nuclear patterns are statistically indistinguishable from regional sky sparsity, within-plate spatial gradients, and plate/month overdispersion, while 1,086 independent bright/blue original glass negatives replicate neither effect. Because Harvard and Heidelberg are predominantly blue-sensitive and $2\text{–}4\text{ mag}$ shallower than POSS-I `103a-E` ($R \approx 20$), a strictly faint ($R = 18\text{–}20$) or red-only population on original Caltech POSS-I negatives remains open for microscopic and deeper multi-plate testing.

---

## 1. Introduction

The Vanishing & Appearing Sources during a Century of Observations (VASCO) project cataloged single-epoch star-like detections on digitized pre-Sputnik Palomar Observatory Sky Survey I (POSS-I, 1949–1957) red (`103a-E`, $R \lesssim 20.0$) glass-plate copies absent from modern CCD surveys (Villarroel et al., 2020, 2021; Solano et al., 2022). Two statistical claims drawn from the resulting $\sim 107{,}875$-source POSS-I transient catalog prompted intense debate:

1. **Earth's-Shadow Deficit (Villarroel et al., 2025, *PASP*):** A reported $\sim 65\text{–}68\%$ drop in transient surface density inside Earth's geometric shadow at geosynchronous altitude ($r_{\mathrm{GEO}} = 42{,}164\text{ km}$), proposed as a signature of solar glints off reflective pre-Sputnik objects in high Earth orbit.
2. **Atmospheric Nuclear-Test Association (Bruehl & Villarroel, 2025, *Scientific Reports*; Bruehl et al., 2026, `arXiv:2604.18799`):** A reported excess of transient detections within $\pm 1\text{ day}$ of 1949–1957 atmospheric nuclear detonations.

Independent investigations of POSS-I and related historical plate archives have reached sharply divergent conclusions:
- **Hambly & Blair (2024)** microscopically inspected Royal Observatory Edinburgh POSS-I glass contact copies scanned by SuperCOSMOS, showing that 2nd/3rd-generation copies harbor abundant star-like emulsion pinholes and bubbles that reproduce identically across independent scanners.
- **Watters, Dominé, Little, Pratt, Knuth, & Szenher (2026, `arXiv:2601.21946`)** argued that uniform-sky shadow baselines fail due to plate-edge gradients and spatial clustering, and that nuclear-test timing loses significance after controlling for Palomar's observing schedule.
- **Doherty (2026, `arXiv:2604.00056`)** independently re-modeled the VASCO processed POSS-I catalog and reproduced the raw pooled shadow deficit and daily/regression nuclear correlations.
- **Hill (2026)** derived asteroid-calibrated exposure midpoints, durations, completeness, stellar FWHM, and dust extinction across all 635 represented northern POSS-I `E` plates (`donalhill/poss-transients`), showing that calendar-level tests and pooled shadow contrasts depend sensitively on plate timing, pointing, and regional sky structure.
- **Busko (2026a, 2026b)** analyzed pre-Sputnik Hamburg Observatory plates (`APPLAUSE`) and demonstrated that optical coma, vignetting, and plate artifacts can produce star-like single-plate detections with strong spatial gradients.

Resolving this debate requires two complementary steps: (i) auditing the **full 107,875-source Palomar POSS-I catalog** with accurate J2000 exposure-integrated geometry, regional sky diagnostics, and overdispersion-robust regressions; and (ii) testing **independent, original-negative glass-plate archives**—including simultaneous dual-telescope hardware where single-plate film flaws cannot mimic real sky photons. Here we carry out both across **Palomar (POSS-I)**, **Harvard (DASCH DR7)**, and **Heidelberg (HDAP Bruce Double Astrograph)**. *(A complete changelog documenting updates made since our preliminary `v1.0.2` draft appears in **Appendix A** and [`docs/V2.md`](../docs/V2.md).)*

---

## 2. Data & Methods

### 2.1 J2000 Exposure-Integrated 3D Earth's-Shadow Engine (`v2_shadow_geom.c`)
All shadow geometry is computed with a standalone C99 engine (`scripts/palomar/v2_shadow_geom.c`, zero external dependencies) implementing:
- Meeus (Ch. 25) solar ecliptic longitude with aberration and nutation, converted to equatorial coordinates of date and precessed to **ICRS/J2000** using the exact IAU 1976 Lieske equatorial precession matrix $(\zeta_A, z_A, \theta_A)$;
- Topocentric observatory coordinates on the **WGS84 ellipsoid** (`a = 6378.137 km`, `f = 1/298.257223563`) precessed from true equinox of date to J2000;
- Exact ray intersection with the geosynchronous shell ($r_{\mathrm{GEO}} = 42{,}164\text{ km}$) and exact **circle–circle solar-disc obscuration fraction** (accounting for both umbra and partial penumbra across **21 uniformly spaced epochs** spanning `[t_mid - exp/2, t_mid + exp/2]`).

Cross-validation against `Astropy` GCRS ephemerides across all `107,875` Palomar candidates and `63,500` controls ($\times 21$ epochs) agrees to **`0.04%`** on both pooled (`0.5802` vs. `0.5804`) and 6-plate within-plate (`0.8169` vs. `0.8173`) shadow ratios.

### 2.2 Archive 1: Palomar POSS-I Full-Catalog Reanalysis (`04_palomar_v2_full_audit.py`)
We pin 10 external input files by exact **SHA-256 checksum** (`scripts/palomar/archive.sha256`) from `dca-doherty/VASCO-ML` (`da491087de97de4e024bb6ba4f7dbe850118e64a`, `v2.0.0`) and `donalhill/poss-transients` (`8f2fde1fa7f5f69d32e1e3f348ae59f247ae9d48`, `v1.4`):
- `vasco_catalog_v2.0.0.csv` ($107{,}875$ candidates across $635$ northern POSS-I `E` plates), `alina_control_sample_v2.0.0.csv` ($63{,}500$ plate-level random controls, $100$ per plate across $\pm 3^\circ$), `merged_validation_data_2.csv` ($2{,}718$ daily totals), `poss_i_observing_dates_strict.csv`, `nuclear_tests_1949_1957.csv`, and `scored_catalog.zip` (legacy ML scores);
- `plate_times_all.csv` (asteroid- and label-calibrated midpoints and exposure durations), `plate_depth.csv` (Gaia completeness and stellar FWHM), `plate_dust.csv` (plate-mean $E(B-V)$), and `us_shot_times.csv` (exact UTC detonation timestamps and local site dates), alongside Hill's `plate_date_corrections.csv` and `label_readings.csv` to audit multi-day date corrections.

**Shadow Contrasts & Placebo-Shadow Cross-Validation:** We compute both **pooled** (survey-wide) and **within-plate** (conditioned on each partial-shadow plate's total count) observed-to-expected obscured ratios with **10,000-draw UT-night block bootstraps**. On the `6` resolved partial-shadow plates (each with $\ge 1$ control inside and $\ge 1$ outside shadow), we evaluate a **frozen-support central $6^\circ \times 6^\circ$ gnomonic density ladder** (`60 × 60` bins, $0.1^\circ$/bin) progressing from cropped random controls to a uniform grid and a Gaussian-smoothed empirical plate-density map ($\sigma \in \{1, 2, 3\}$ bins) trained strictly on the **562 unshadowed plates** $> 25^\circ$ from the anti-solar direction. To directly measure sampling variance under the null, we project the **6 exact real shadow masks onto 1,000 random 6-plate draws** from those 562 unshadowed plates (**Placebo-Shadow CV**).

**Nuclear-Test Regressions & Robustness:** On the `633` pre-Sputnik plates inside `1949-11-19` to `1957-04-28`, we implement exact pure-Python joint MLE **Negative Binomial (NB2)** and **Poisson** log-link regressions (with $\ln(\mathrm{exp}/45)$ exposure offset), **year-month (`G = 68` clusters) CR1 clustered sandwich standard errors**, and exact Student-$t_{G-1}$ 95% confidence intervals—verified to **5–6 significant digits** against `statsmodels`. We test **6 nuclear windows** (`US 0–2 d`, exact `US 0–72 h`, `US ±1 d`, `US PST 0–2 d`, `US site-date 0–2 d`, `published worldwide ±1 d`) across `{year_factors, sky_dust, no_year_dummies}` covariates, a direct **sunlit-only (`N = 625`)** subset excluding all 8 shadow-intersecting plates, **shifted-calendar placebos** (clearing $\pm 14\text{ d}$ around real detonations and matching exposed plate count within $\pm 30\%$), **leave-one-campaign-out** across all 8 US test series (1951–1956), March 1955 influence checks, and disputed-date sensitivity (`XE098`, `XE128`).

### 2.3 Archive 2: Harvard College Observatory DASCH DR7 (858 Clean Matched Plates)
Building on our pre-registered protocol (`docs/PROTOCOL.md`, originally 24 patches at $15^\circ$ spacing) and hardening against pilot batch clustering, we survey **54 high-Galactic-latitude ($|b| \ge 18^\circ$) Ecliptic patches** ($5^\circ$ spacing, $20' \times 20'$ each) drawn from `21,096` clean pre-Sputnik and `6,783` post-1965 DASCH DR7 exposures across 14 telescopes in Massachusetts and Boyden Station, South Africa (explicitly excluding Palomar `"poss"` plates). Greedy 1:1 unique-night matching within the same `(patch, telescope series)` (`|Δyr| <= 3.0 yr`, `|Δm_lim| <= 0.5 mag`) produces:
- **Arm 1 (Pre-Sputnik 3D Shadow, 1935–1953):** `241` clean pairs (`482` plates, $m_{\lim} = 15.0\text{–}18.2$, median `15.72`), plus deep subsets $m_{\lim} \ge 16.0$ (`86` pairs) and $m_{\lim} \ge 16.5$ (`56` pairs), and a strictly J2000-precessed all-5-epoch umbra subset (`223` pairs);
- **Arm 2 (Post-1965 Shallow Damon Control, 1970–1989):** `148` pairs (`296` plates, median $m_{\lim} = 14.53$);
- **Arm 3 (1945–1956 Sunlit Atmospheric Nuclear Windows, $\pm 1\text{ d}$ across 157 US/USSR/UK detonations):** `40` initial pairs (`>7 d` controls) and `39` strict `>10 d` pairs after fetching `12` fresh `platephot` JSONs live from DASCH DR7 to replace `4` of `5` controls lying `8–10 d` from a test (`data/v2/harvard_nuke_rematch_gt10d.json`).

Automated QC enforces exact `daschlab` quality bitmasks plus a **2D vector-shift double-exposure detector** (which rejected `27` genuine unlogged multi-exposure plates across `607` planned pairs; raw-cache verification confirms `0/607` pairs were dropped by `T2_starlike > 10`). Primary **Tier 2** detections require unmatched sources $\ge 0.5\text{ mag}$ above local limit, round ($e \le 0.35$), and matching each plate's stellar PSF width (`0.50–2.00×` median stellar FWHM, with sensitivity checks at `0.55–1.85×`, airmass gap $\le 0.35$, original $15^\circ$ grid, and `bit25 = 0`). All Tier 2 candidates were cross-checked against **IMCCE SkyBoT**, and `8` raw `BITPIX=16` FITS scan cutouts were inspected visually (**Figure 1**).

### 2.4 Archive 3: Heidelberg Observatory HDAP Simultaneous Twin-Tube Survey (228 Clean Plates)
From `15,663` pre-1957 WCS-solved plates in GAVO `lsw.plates` (Landessternwarte Heidelberg-Königstuhl), we selected Max Wolf's **40 cm (16-inch) Bruce Double Astrograph**, whose twin parallel refractors exposed two separate glass plates (`a` and `b`) of the exact same sky simultaneously ($1.02''/\mathrm{px}$, median `2.6 hr`). We streamed **138 matched twin pairs (`276` glass plates)** via GAVO SODA cutouts (`31.2' × 31.2'`) alongside **Gaia DR3 (`gaia.dr3lite`)** star cones, extracted sources with a compiled C matched-filter utility (`extract_fits.c`, $\sigma = 2.0\text{ px}$), locked WCS to **proper-motion-backpropagated Gaia DR3** ($\sim 0.7''\text{–}1.5''$ RMS), and automatically rejected `5` Max Wolf multi-exposure asteroid-hunting twins—retaining **50 clean shadow/sunlit pairs (`200` plates, 1920–1933)** and **7 clean nuclear-window pairs (`28` plates, 1945–1957)**.

Inside each circular $13.5'$-radius ROI ($0.159043\text{ deg}^2$, masking bright-star halos within $95''$ of $B_P < 8.0$ and $48''$ of $B_P < 10.5$), non-Gaia star-like sources ($> 7.5''$ from both epoch-propagated and 2016 Gaia stars) are classified into **Single-Plate Only** vs. **Simultaneous Twin-Coincident (`a` AND `b` within $4.2''$)**: **Tier A [STRICT]** ($\mathrm{SNR}_a, \mathrm{SNR}_b \ge 4.2$, $\mathrm{SNR}_{\mathrm{joint}} \ge 6.5$) and **Tier B [DEEP]** ($\mathrm{SNR}_a, \mathrm{SNR}_b \ge 3.6$, $\mathrm{SNR}_{\mathrm{joint}} \ge 5.6$), benchmarked against 4-way $(\pm 30'', \pm 30'')$ shifted-plate empirical random overlap. All surviving twin matches were cross-checked against **IMCCE SkyBoT**, **SIMBAD**, **Pan-STARRS DR2**, and **Legacy Survey DR10** alongside raw pixel stamps.

**Exact Unmasked Exposure & 2,400-Source Real FITS Synthetic Flash Injection:** After correcting `7/138` midnight shutter rollovers (`0` zero-overlap, `0` nuclear window shifts), we compute exact simultaneous `(start, end)` shutter overlap and deterministic halo-unmasked ROI area directly on the `50+7` retained pairs (`data/hdap/hdap_clean_pairs_summary.json`). To calibrate end-to-end detection completeness directly on real plate noise, we inject `80` synthetic simultaneous Gaussian flashes at clean unmasked sky sites across **3 PSF widths** (`1.0×` full tracked stellar PSF, `0.70×` moderate PSF, and `0.45×` crisp brief glint without 2.6-hr guiding blur) $\times$ **5 amplitudes** (`1.5σ` to `10.0σ`) onto two archived Bruce twin FITS pairs (`B5113a/B5114b` [1926] and `B7807a/B7808b` [1957]; `2,400` total twin injections) and run every injected pair through `extract_fits.c`, Gaia WCS calibration, and our exact Tier B, Tier A, and post-hoc strict cuts (`sep <= 2.5"`, `FWHM >= 0.60×`, `SNR ratio <= 2.5×`).

---

## 3. Results

### 3.1 Archive 1: Palomar POSS-I Full Catalog (`107,875` Candidates)

#### 3.1.1 Plate Crosswalk & Date Calibration
Of `645` northern POSS-I `E` plates ($\delta \ge -4^\circ$) in STScI's official plate log (`SurveyPlateList.txt`, parsed correctly with STScI's decimal-hour `HH:cc` encoding), `635` are represented in `VASCO-ML v2.0.0` (`10` absent: `XE001A`, `XE001B`, `XE203`, `XE357`, `XE370`, `XE528`, `XE544`, `XE547`, `XE632`, `XE876`) and `2` are post-Sputnik (`XE115`, `XE198`, `13` candidates), leaving **`633` pre-Sputnik plates (`107,862` candidates)** inside `1949-11-19` to `1957-04-28`. All `2,718` daily totals in `merged_validation_data_2.csv` reconstruct identically (`sum = 107,862`). Comparing STScI log dates to calibrated `NEW_UT` dates gives `471` `+1 d` civil-to-UT night shifts, `159` `0 d` shifts, and `5` multi-day shifts (`XE098`, `XE128`, `XE217`, `XE498`, `XE603`)—all `5` human-verified in Hill's `label_readings.csv`, with `3` (`XE217`, `XE498`, `XE603`) corroborated by the Palomar observing log or own-plate asteroids and `2` (`XE098`, `XE128`) showing label-vs-log disagreement (`+62/-729 d` vs. `+1 d`).

#### 3.1.2 Exposure-Integrated J2000 Earth's-Shadow Suite, Taurus–Perseus Sparsity & `D9` Clustering
**Table 1** and **Figure 5B** summarize the full Palomar Earth's-shadow reanalysis (`data/palomar/v2/shadow.csv` & `influence.csv`).

**Table 1. Archive 1 — Palomar POSS-I Full-Catalog (`N = 107,875`) J2000 Exposure-Integrated Earth's-Shadow Contrasts**

| Sample / Contrast | Plates (Support) | Observed Dark | Expected Dark | Ratio (`Obs/Exp`) | 95% Night-Boot CI | Diagnostic Note |
|---|---:|---:|---:|---:|---:|---|
| **Full Catalog Pooled (Calibrated 21-bin)** | **635 (8)** | **338.61** | **583.61** | **0.580** | **[0.120, 1.217]** | Supported by only 8 plates on 8 nights |
| Full Catalog Pooled, Pre-Sputnik Only | 633 (8) | 338.61 | 585.38 | 0.578 | [0.108, 1.223] | Identical |
| **Full Pooled, Omit `XE472` + `XE532`** | **633 (6)** | **328.92** | **354.58** | **0.928** | **[0.636, 2.721]** | **2 low-count Taurus plates drive raw drop** |
| Full Pooled, Score-Weighted (`sum prob`) | 635 (8) | 114.01 | 215.73 | 0.528 | [0.121, 1.218] | Within-plate: `0.762 [0.694, 1.552]` |
| Within-Plate (All 7 Partial-Shadow Plates) | 7 (7) | 216.61 | 261.80 | 0.827 | [0.713, 1.781] | Excludes fully shadowed `XE422` (`N=122`) |
| **Within-Plate Resolved (6 Plates, $\ge 1$ each)** | **6 (6)** | **213.63** | **261.50** | **0.817** | **[0.704, 1.633]** | `XE356, XE369, XE413, XE415, XE472, XE532` |
| Within-Plate Resolved, Omit `XE415` | 5 (5) | 73.16 | 65.22 | **1.122** | [0.614, 2.393] | Reverses above 1.0 |
| Central $6^\circ \times 6^\circ$ Cropped Random Controls | 6 (6) | 210.63 | 250.14 | 0.842 | [0.729, 1.744] | Frozen central support (`703` cands) |
| Central $6^\circ \times 6^\circ$ Uniform $60 \times 60$ Grid | 6 (6) | 210.63 | 230.63 | 0.913 | [0.820, 1.796] | Removes control Monte Carlo noise |
| **Central $6^\circ \times 6^\circ$ Empirical Density ($\sigma=2$)** | **6 (6)** | **210.63** | **221.85** | **0.949** | **[0.859, 1.710]** | **$\sigma=1$: `0.948`; $\sigma=3$: `0.951`; Placebo IQR `[0.923, 1.062]`** |
| Central Empirical Density, Omit `XE415` | 5 (5) | 72.16 | 68.46 | **1.054** | [0.783, 2.397] | Centered on unity |
| Top-Decile `D9` Pooled (`prob >= 0.7804`) | 635 (8) | 22.38 | 58.36 | 0.383 | [0.003, 0.982] | Plate hyper-clustering (`Fano = 171.6×`) |
| Top-Decile `D9` Within-Plate (`4` Plates) | 4 (4) | 13.38 | 20.73 | 0.645 | [0.049, 2.931] | Only `90` total `D9` rows (`3/7` plates have `0`) |

Three diagnostics clarify the physical origin of the pooled Palomar shadow deficit:
1. **Regional Taurus–Perseus Sparsity Drives the Pooled Deficit:** Only `8` of `635` plates intersect Earth's exposure-integrated shadow, and just two deeply obscured plates—**`XE472`** (`08RS`, `1949-11-19`, `N = 13`, $87.4\%$ obscured, `148.5` pooled expected) and **`XE532`** (`090W`, `1955-11-16`, `N = 12`, $48.0\%$ obscured, `81.6` pooled expected)—account for nearly the entire pooled drop (`0.580 -> 0.928` when omitted). Both lie inside the dusty Taurus–Perseus complex ($E(B-V) = 0.395$ and $0.258$, completeness `0.629` and `0.610`). Directly measuring all **9 unshadowed neighbor plates within $9^\circ$** (`XE411 [N=5]`, `XE471 [7]`, `XE591 [15]`, `XE531 [16]`, `XE592 [18]`, `XE593 [19]`, `XE412 [32]`, `XE473 [73]`, `XE533 [362]`) gives a **median $N = 18$** (`7/9` have $N \le 35$, vs. survey median `131` and mean `169.9`). Thus `XE472` and `XE532` are completely typical of their unshadowed Taurus–Perseus neighborhood; comparing them against the survey-wide mean mistakes regional sky/dust sparsity for Earth's shadow.
2. **Within-Plate Spatial Gradients Close the Remaining Gap:** Conditioning on each plate's own total moves the 6-plate resolved ratio to `0.817 [0.704, 1.633]`, and adjusting for the empirical non-uniform plate-coordinate density learned strictly from the `562` unshadowed plates brings the central $6^\circ \times 6^\circ$ ratio to **`0.949 [0.859, 1.710]`** (stable across smoothing widths $\sigma \in \{1, 2, 3\}$: `0.948–0.951`), sitting directly inside the interquartile range of our **1,000-draw J2000 placebo-shadow cross-validation** (`median = 0.994`, IQR `[0.923, 1.062]`, 95% band `[0.733, 1.211]`). Omitting a single partial plate (`XE415`) flips both unadjusted (`1.122`) and density-adjusted (`1.054`) within-plate ratios above `1.0`.
3. **Top-Decile `D9` Hyper-Clustering & Legacy ML Score Lineage:** Although the top-decile `D9` subset (`prob >= 0.7804`, `10,788` rows) produces a lower raw pooled ratio (`0.383`, within-plate `0.645 [0.049, 2.931]`), `D9` is **severely hyper-clustered by plate**: its plate-level **Fano factor (`Var/Mean`) is `171.6×`**, `175 / 635` plates (`27.6%`) contain **zero** `D9` rows, and just **5 plates carry `25.2%`** of the entire top decile (`XE564`: `70.2%`, `XE435`: `52.1%`, `XE499`: `61.8%`, `XE476`: `85.9%`, `XE524`: `347` rows), driven by plate-level aggregate inputs to the ML classifier. Separately, a bijective 1-mas replay across the `99,933` candidates on `276/370` strict observing days (`data/palomar/v2/legacy_ml.csv`) reproduces the exact score-lineage difference between `scored_catalog.zip` (`ratio = 1.877`, $p = 0.0189$, `D9` shadow = `22`) and `v2.0.0` release scores on identical coordinates (`ratio = 1.842`, $p = 0.0214$, `D9` shadow = `31`).

#### 3.1.3 Palomar Atmospheric Nuclear-Test Timing Suite (633 Pre-Sputnik Plates)
**Table 2** and **Figure 5A** summarize the 2,718-day calendar decomposition and month-clustered plate-level regressions (`data/palomar/v2/calendar.csv`, `rates.csv`, `models.csv`, `campaigns.csv`).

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
| **`US 0–2 d` NB2 Sunlit-Only (`year_factors`)** | **625 pl** | **No shadow plates** | **1.026** | **[0.757, 1.389]** | **Rules out shadow dilution (`sky_dust`: `1.004`)** |
| `US 0–2 d` NB2 (`sky_dust` / `no_year_dummies`) | 633 pl | `60` vs `573` pl | `0.978` / `1.049` | `[0.781, 1.224]` / `[0.863, 1.274]` | Poisson `year_factors`: `1.036 [0.772, 1.390]` |
| `US 0–72 h` Exact NB2 (`year_factors`) | 633 pl | `52` vs `581` (13 mo) | **0.957** | **[0.780, 1.173]** | `p_placebo = 0.910` (`143` cals); `26` plates flip vs `0–2 d` |
| `US ±1 d` NB2 (`year_factors` / `sky_dust`) | 633 pl | `42` vs `591` (9 mo) | **`1.137`** / `1.029` | `[0.918, 1.407]` / `[0.856, 1.236]` | `p_placebo = 0.309` (`151` cals); sunlit NB2: `1.149` |
| `US ±1 d` Poisson (`year_factors`) | 633 pl | `42` vs `591` (9 mo) | 1.247 | [1.003, 1.551] | Borderline; **excl. Mar 1955: `1.328 [0.976, 1.809]`** |
| `US PST 0–2 d` NB2 (`year_factors`) | 633 pl | `55` vs `578` (14 mo) | **0.951** | **[0.758, 1.194]** | `p_placebo = 0.919` (`135` cals) |
| `US Site-Date 0–2 d` NB2 (`year_factors`) | 633 pl | `57` vs `576` (16 mo) | **0.950** | **[0.763, 1.184]** | `p_placebo = 0.917` (`131` cals) |
| `Worldwide ±1 d` (`published`) NB2 (`year_factors`) | 633 pl | `98` vs `535` (18 mo) | **0.931** | **[0.784, 1.105]** | Sunlit NB2: `0.937 [0.788, 1.115]` |

Every Negative Binomial model across all `6` windows, all `3` covariate specifications, and both full (`633`) and direct sunlit-only (`625`) samples spans unity (`0.86–1.15`), with shifted-calendar placebo $p$-values of `0.31–0.92`. Across all `8` US test campaigns (`campaigns.csv`), dropping any single campaign keeps `US 0–2 d` NB2 in `0.89–1.19` and `US ±1 d` NB2 in `1.06–1.20` (all CIs crossing `1.0`), and reverting the two label-vs-log disputed plates (`XE098`, `XE128`) to Palomar log dates moves NB2 by $\le 0.003$ (`1.007` and `1.140`).

![Figure 5: Palomar POSS-I Full-Catalog Nuclear & Earth's-Shadow Reanalysis](../figures/fig5_palomar_v2_ratios.png)

#### 3.1.4 Header-Verified DSS Red vs. Blue Morphology
Direct FITS-header verification of our archived STScI DSS cutouts (`data/palomar/v2/cutouts.csv`, **Figure 6**) confirms STScI's decimal-hour `DATE-OBS` encoding (`1953-01-09T06:67:00` = `06:40 UT`) and verifies exact modeled obscuration on both shadowed (`08L9 / XE422`, `100.0%`; `08RS / XE472`, `98.5%`) and sunlit (`06DF / XE322` and `06OE / XE323`, `0.0%`) fields. Both shadowed and sunlit plates show sharp Red-only (`103a-E`) point-like sources absent from near-simultaneous Blue (`103a-O`) scans.

![Figure 6: Header-Verified DSS POSS-I Red vs Blue Cutouts](../figures/fig6_palomar_red_cutouts_v2.png)

---

### 3.2 Archive 2: Harvard DASCH DR7 (858 Clean Matched Plates)

**Astrometric & Transient Validation:** Cross-matching DASCH Tier 2 candidates against IMCCE SkyBoT recovered three pre-Sputnik main-belt asteroids across five exposures—`(2117) Danmark` ($\Delta = 4.2''$), `(1967) Menzel` ($\Delta = 6.9''\text{–}11.4''$), and a 62-year precovery of `(11732) 1998 KX48` (`1936-07-15`, $\Delta = 4.4''$)—confirmed directly on `BITPIX=16` FITS scan cutouts (**Figure 1**).

![Figure 1: Real Harvard DASCH DR7 FITS Scan Verification](../figures/fig1_fits_cutouts.png)

**Table 3** and **Figure 2** present the full Harvard replication across all primary arms and sensitivity cuts (`data/v2/harvard.csv`, `archives_summary.json`).

**Table 3. Archive 2 — Harvard DASCH DR7 Replication & Sensitivity Checks**

| Arm & Selection | Pairs ($N$) | Condition A | Control B | Rate Ratio | 95% Boot CI | Exact Paired $p$ |
|---|---:|---:|---:|---:|---:|---:|
| **Arm 1: Pre-Sputnik 3D Shadow (1935–1953)** | | **Shadow** | **Sunlit** | | | **$p_{\mathrm{def}}$** |
| Control: Matched ATLAS Reference Stars | 241 | 8,725 | 8,901 | 0.980 | [0.950, 1.010] | 0.103 (1s) |
| **Tier 2 [PRIMARY] As-Run (Ast-Subtracted)** | **241** | **93** | **100** | **0.930** | **[0.588, 1.470]** | **0.395** |
| **J2000-Precessed Strict All-5-Epoch Umbra** | **223** | **82** | **98** | **0.837** | **[0.516, 1.340]** | **0.245** |
| Strict Airmass Gap $\le 0.35$ | 232 | 88 | 99 | 0.889 | [0.556, 1.390] | 0.327 |
| Narrow Stellar FWHM (`0.55–1.85×`) | 241 | 84 | 81 | 1.037 | [0.637, 1.692] | 0.577 |
| Deep Subset: Shadow $m_{\lim} \ge 16.5$ (up to `18.2`) | 56 | 37 | 39 | 0.949 | [0.462, 1.818] | 0.470 |
| Both Plates $m_{\lim} \ge 16.5$ | 53 | 33 | 38 | 0.868 | [0.400, 1.686] | 0.379 |
| Original $15^\circ$ Geocentric Grid ($< 8^\circ$) | 75 | 36 | 27 | 1.333 | [0.667, 2.933] | 0.813 |
| Non-Defect Only (`bit25 = 0`) | 241 | 35 | 43 | 0.814 | [0.407, 1.774] | 0.326 |
| Forensic: Faint `bit25` Sharp-Round | 241 | 315 | 373 | 0.845 | [0.629, 1.128] | 0.132 |
| **Arm 2: Post-1965 Shallow Damon Control** | 148 | 13 | 3 | 4.333 | [0.833, 20.00] | 0.973 |
| **Arm 3: 1945–1956 Sunlit Nuclear Windows ($\pm 1\text{ d}$)** | | **In-Win** | **Out-Win** | | | **$p_{\mathrm{exc}}$** |
| Control: Matched ATLAS Stars (Initial / Rematched) | 40 / 39 | `959` / `935` | `942` / `918` | `1.018` / `1.019` | `[0.973, 1.073]` | 0.247 / 0.245 |
| Tier 2 Initial (`> 7 d` quiet controls) | 40 | 12 | 10 | 1.200 | [0.500, 7.000] | 0.438 |
| Tier 2 Strict `> 10 d` (`5` Pairs Dropped) | 35 | 8 | 2 | 4.000 | [0.667, 11.00] | 0.125 |
| **Tier 2 Live-Rematched `> 10 d` Controls** | **39** | **12** | **10** | **1.200** | **[0.222, 10.00]** | **0.467** |
| Tier 2c (`bit25 = 0`) Live-Rematched `> 10 d` | 39 | 5 | 8 | 0.625 | [0.000, 5.000] | 0.688 |

Key Harvard findings:
1. **Bright Blue Shadow Null Holds Across Every Sensitivity Cut:** Precessing Sun/observer vectors to J2000 moves `18/241` pairs off strict all-5-epoch umbra (`0/241` leave umbra entirely); the strictly J2000 `N = 223` subset remains null (`82 vs 98`, `RR = 0.837 [0.516, 1.340]`, $p_{\mathrm{def}} = 0.245$), as do strict airmass $\le 0.35$, narrow FWHM `0.55–1.85×`, the original $15^\circ$ grid, and deep $m_{\lim} \ge 16.5$ plates. At 95% confidence, pre-Sputnik sunlit excess at $m \lesssim 16.5$ is $\le 1.22\text{ glints deg}^{-2}\text{ hr}^{-1}$ (max deficit $\le 36.4\%$).
2. **Nuclear-Window Rematch & Single-Plate Fragility:** Dropping the `5` initial pairs whose controls lay `8–10 d` from a detonation removes control `b70929` (`T2 = 7`), leaving `8 vs 2` (`RR = 4.00`, $p_{\mathrm{exc}} = 0.125$). Replacing `4/5` controls live from DASCH DR7 with strict `> 10 d` plates (`45–250 d` gaps: `mf40479`, `rb14964`, `b71539`, `rb16519`; `ir11751` has zero eligible `> 10 d` controls) restores **`12 vs 10` (`RR = 1.200 [0.222, 10.000]`, $p_{\mathrm{exc}} = 0.467$)** and `T0 = 113 vs 107` ($p = 0.443$). The wide `[0.22, 10.0]` interval confirms that Arm 3 is low-power and sensitive to individual defect-bearing plates (`b70929`, `rb14964`).
3. **The Emulsion-Batch False-Positive Trap (**Figure 3**):** In an early 18-patch pilot lacking unique-night and $|\Delta\mathrm{yr}| \le 3\text{ yr}$ matching, faint `bit25` specks produced an apparent $-41.4\%$ 3D-shadow deficit (`167 vs 285`, $p = 0.0045$) driven by flawed 1937/1945 glass batches paired against clean 1952 nights—collapsing immediately under proper epoch controls (`70/70` pair wins, $p = 0.132$ out-of-sample; deep binary presence `49/86` vs. `46/86`).

![Figure 2: Harvard DASCH DR7 Replication & Sensitivity Checks](../figures/fig2_harvard_v2.png)

![Figure 3: Anatomy of the Emulsion-Batch False-Positive Trap](../figures/fig3_emulsion_trap.png)

---

### 3.3 Archive 3: Heidelberg HDAP Simultaneous Twin-Tube Survey (228 Clean Plates)

**Table 4** and **Figure 4** summarize the Heidelberg Bruce Double Astrograph results alongside our 2,400-source real FITS synthetic flash injection (`data/v2/heidelberg_*.csv`, `archives_summary.json`, `data/hdap/hdap_flash_injection.json`).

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
| **Crisp Brief Glint (`0.45× med_FWHM`, no drift)** | **`SNR ~ 9.6–11.0`** | **`63.7%` / `0.0%`** | **`95.0%` / `0.0%`** | **`79.4%` / `0.0%`** | **Rejected `0/160` by `FWHM >= 0.60×` strict cut** |

Key Heidelberg findings:
1. **Hardware Rejection & Resolution of `B5984a_B5985b`:** Across `228` clean plates, simultaneous twin-tube coincidence eliminated `99.7%` of `13,132` single-plate non-Gaia detections down to `35` strict Tier A matches (`12` shadow vs. `15` sunlit, $p_{\mathrm{def}} = 0.428$; nuclear `2` vs. `6`, $p_{\mathrm{exc}} = 1.000$; empirical shifted random background `22.2`). External cross-matching confirmed `22` genuine persistent stars/galaxies in Pan-STARRS DR2 / SIMBAD (locked to `0.27"–1.4"`), leaving `0` unexplained strict Tier A flashes. Direct visual inspection of the sole deep Tier B survivor (**`B5984a_B5985b`**, `16.637906°, +6.699596°`, in-shadow) alongside **Legacy Survey DR10** (**Figure 4A, Row 4**) reveals empty center sky sitting directly on the **unmasked photographic halo shoulder of `Gaia DR3 2576580327166267136` ($B_P = 12.86$, $17.6''$ away)**—confirming it as a known-star halo artifact.
2. **Calibrated Flash Sensitivity via 2,400-Source Real FITS Injection:** Only `6/22` (`27.3%`) of verified Pan-STARRS persistent stars pass our post-hoc strict cut (`14` fail `FWHM >= 0.60×`, `10` fail `sep <= 2.5"`, `1` fails `SNR ratio <= 2.5×`). Running **2,400 synthetic twin flashes** directly through `extract_fits.c` + Gaia WCS on real Bruce FITS scans (**Figure 4C**) maps our exact sensitivity:
   - **Bright full-PSF (`1.0×`) tracked flashes at $\mathrm{SNR} \ge 10$:** `89–92%` strict recovery over `20.181 deg²·hr` of exact unmasked sunlit overlap, yielding a calibrated 95% Poisson upper limit of **`<= 0.16–0.19 flashes deg⁻² hr⁻¹`**.
   - **Crisp sub-second glints (`0.45×` stellar FWHM)** that do not accumulate 2.6 hours of telescope guiding blur: raw Tier A recovers `64–95%` at $\mathrm{SNR} \sim 10\text{–}11$, whereas the post-hoc `FWHM >= 0.60×` strict cut rejects **`100%` (`0/160`) on both pairs**. Thus Heidelberg rules out bright full-PSF (`1.0×`, $\mathrm{SNR} \ge 10$) flashes while leaving ultra-sharp sub-second glints unconstrained by the strict FWHM filter.

![Figure 4: Heidelberg Simultaneous Twin-Tube Hardware, Halo Resolution & Flash Injection](../figures/fig4_heidelberg_v2.png)

---

## 4. Discussion & Scope Boundaries

Synthesizing our full-catalog Palomar reanalysis with `1,086` independent original glass negatives across Harvard and Heidelberg highlights four main conclusions:

1. **Statistical Fragility vs. Normalization Choices on POSS-I:** Villarroel's July 2026 replication notes appropriately caution against blindly conditioning away an astrophysical signal when controls might be contaminated. Here, however, three non-parametric diagnostics independently indicate that the pooled POSS-I shadow deficit (`0.580`) and nuclear signals reflect regional and temporal heterogeneity rather than high-altitude glints: (a) the two plates driving nearly the entire pooled shadow drop (`XE472`, `XE532`) sit in dusty Taurus–Perseus where `9` **unshadowed** neighbor plates share the exact same sparse counts (`median N = 18` vs. `131` survey-wide); (b) within-plate density-matched shadow (`0.949 [0.859, 1.710]`) matches `1,000` placebo-shadow draws on unshadowed plates (`median 0.994`, IQR `[0.923, 1.062]`) and reverses above `1.0` without `XE415`; and (c) **direct sunlit-only nuclear regression (`625` plates, zero shadow overlap)** gives `IRR = 1.026 [0.757, 1.389]`, showing that removing shadow plates does not uncover a hidden nuclear excess.
2. **Photographic & Optical Defect Mechanisms:** Across independent glass-plate surveys, single-plate defects exhibit strong batch clustering (Harvard's `4` flawed 1937/1945 plates fabricating a $p = 0.0045$ shadow drop; POSS-I's `171.6×` Fano hyper-clustering in ML `D9`), contact-copy pinholes (Hambly & Blair, 2024), and optical coma/vignetting artifacts in Schmidt and reflector fields (Busko, 2026a, 2026b). Simultaneous dual-telescope hardware (Heidelberg's Bruce Double Astrograph) demonstrates physically that `99.7%` of single-plate non-Gaia detections vanish when a second simultaneous lens observes the exact same sky.
3. **Physical Scope Limits (What Remains Open):**
   - **Depth ($m \lesssim 16.0\text{–}18.2$ vs. POSS-I $R \approx 20.0$):** Harvard DASCH and Heidelberg Bruce are `2–4 mag` shallower than POSS-I `103a-E` red plates.
   - **Bandpass (Blue $B_{\mathrm{pg}}$ vs. Red `103a-E`):** Both independent archives are predominantly blue-sensitive, imposing an additional $\sim 1\text{ mag}$ penalty for solar-color glints ($B - R \approx +1.0$) and leaving strictly red-band or Kodak `103a-E` phenomena untested.
   - **Sub-Second Glint PSF Width on Long-Guided Plates:** Our 2,400-source FITS injection demonstrates that strict stellar-FWHM filters ($\ge 0.60\,\mathrm{FWHM}_{\mathrm{med}}$) reject unguided sub-second glints (`0.45×` PSF) on 2.6-hr plates; future twin-plate searches should retain narrower point-like PSFs (`>= 0.38×`) paired with visual and multi-catalog verification.
4. **Decisive Next Observations:** Testing strictly faint ($R = 18\text{–}20$) red-only POSS-I candidates requires microscopic examination of **Caltech's original POSS-I glass negatives** (separating sky photons from 2nd/3rd-generation contact-copy pinholes) and extending pre-registered J2000 shadow tests to deeper pre-1957 original-negative archives (e.g., APPLAUSE DR4 once online, Lick 20-inch Astrograph, and Mt. Wilson 60"/100" plates).

---

## 5. Reproducibility

Every table, figure, and test in this paper runs using **only Python 3.9+ standard library and `clang`** (`0` third-party Python packages):

```bash
# 1. Run offline unit & archived data-invariant test suite
python3 -m unittest discover -s tests -v

# 2. Re-run full Palomar POSS-I audit (downloads & SHA-256-verifies all 10 external inputs)
python3 scripts/palomar/04_palomar_v2_full_audit.py --fetch

# 3. Re-run unified Harvard + Heidelberg archive audit (offline from archived JSONs)
python3 scripts/audit_archives_v2.py

# 4. Re-generate updated publication figures (macOS Swift CoreGraphics, offline)
python3 scripts/06_generate_v2_figures.py
```

---

## Appendix A: Revision Notes (`v1.0.2 → v2.0.1`)

Following constructive feedback from Dr. Beatriz Villarroel noting that our preliminary `v1.0.2` Palomar check used SVO's multi-wavelength `Set R` subset ($N = 5{,}399$) rather than the full $\sim 107{,}875$-source POSS-I transient catalog—together with a comprehensive code-and-data audit across all three archives—`v2` made the following updates (superseded `v1.0.2` figures are preserved in [`figures/legacy-v1/`](../figures/legacy-v1/) and full details in [`docs/V2.md`](../docs/V2.md)):

| Item from `v1.0.2` | Finding from Audit | Update in `v2` |
|---|---|---|
| Palomar `Set R` `+79%` shadow check | `Set R` ($N=5{,}399$) leaves `93/645` northern plates empty (`38.5%` at $|b|<18^\circ$, `2,255` multi-box) and shares only `1,874` (`34.7%`) positions within $1''$ of `VASCO-ML v2.0.0`. | **Replaced** with the full `107,875`-candidate / `63,500`-control reanalysis (**Section 3.1**). |
| Palomar `Set R` `1.43×` radial density | Compared counts inside vs. outside $r = 2^\circ$ without dividing by annular plate area. | **Replaced** with exact $60 \times 60$ gnomonic empirical plate-density surfaces (**Section 3.1.2**). |
| STScI clock parsing (`06:67` $\to$ `07:07`) | STScI `SurveyPlateList.txt` encodes decimal hours as `HH:cc` (`06:67` = `06:40:12 UT`). | **Fixed** in `02_audit_palomar_setR.py` and calibrated against Hill (2026) midpoints in `04_palomar_v2_full_audit.py`. |
| Mislabeled DSS cutout `SU_SetR_1` | Target `(49.95°, +12.44°)` landed on shadowed plate `08RS/XE472` (`98.5%` obscured), not a sunlit control. | **Corrected** in `data/palomar/v2/cutouts.csv` and **Figure 6**. |
| Un-precessed Meeus Sun/observer vectors | Equinox-of-date solar/observer vectors compared directly to J2000 coordinates ($\sim 0.6^\circ\text{–}0.7^\circ$ offset in 1950s). | **Fixed** with IAU 1976 Lieske J2000 precession in `v2_shadow_geom.c` and audited on Harvard (`18/241` boundary shifts) & Heidelberg (`7/50` start-epoch shifts). |
| Uncalibrated Heidelberg `0.148 deg⁻² hr⁻¹` (`8.2×`) bound | Omitted post-hoc cut completeness (`6/22` persistent stars; `0%` on `0.45×` brief glints) and used listed min durations rather than exact unmasked shutter overlap. | **Replaced** with exact unmasked overlap (`20.181 deg²·hr`), Legacy DR10 resolution of `B5984a/b`, and 2,400-source real FITS flash injection (**Section 3.3, Figure 4C**). |
| Harvard protocol-vs-code alignment | `01_survey_54_patches.py` used `|Δairmass| <= 0.50` (vs `0.35`), `03_hardened_analysis.py` used `0.50–2.00×` FWHM (vs `0.55–1.85×`), and Arm 3 used `>7 d` controls (vs `>10 d`). | **Audited** with exact sensitivity rows in **Table 3** (`data/v2/harvard.csv`), raw-cache verification (`0/607` dropped by `T2 > 10`), and a live `>10 d` DASCH DR7 nuclear rematch (`N = 39`). |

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
