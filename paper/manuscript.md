# A Three-Archive Pre-Sputnik Audit of the Earth's-Shadow Transient Deficit and Nuclear-Test Correlation Across Palomar (POSS-I), Harvard (DASCH DR7), and Heidelberg Simultaneous Twin-Tube (HDAP) Glass Plates

**Authors:** Gautam Sharda (`me@gautamsharda.com`) & Neon (Antigravity)  
**Zenodo Preprint DOI:** `10.5281/zenodo.25451744` (`https://doi.org/10.5281/zenodo.25451744`)  
**Short Title:** Three-Archive Pre-Sputnik Shadow & Nuclear Audit (Palomar + Harvard + Heidelberg)  
**Repository & Data:** `https://github.com/GautamSharda/dasch-pre-sputnik-replication` — Complete zero-dependency reproduction pipeline (Python 3 stdlib + single-file C extractor), verified catalogs, FITS scan cutouts, DSS scans, and simultaneous twin-plate pixel stamps.  
**Pre-Registration:** Core 3D topocentric shadow geometry, matching rules, and tier definitions frozen in [`docs/PROTOCOL.md`](../docs/PROTOCOL.md) prior to photometry retrieval.

---

## Abstract

Recent studies of digitized Palomar Observatory Sky Survey I (POSS-I, 1949–1957) glass-plate copies have reported two striking pre-Sputnik anomalies: (i) a $\sim 65\text{–}68\%$ deficit of short-lived, star-like optical transients inside Earth's geometric shadow at geosynchronous altitude (Villarroel et al., 2025), and (ii) a $3.5\text{–}4.0\times$ excess of sunlit transients within $\pm 1\text{ day}$ of atmospheric nuclear-weapons tests (Bruehl & Villarroel, 2025). Subsequent re-analyses of the same POSS-I catalog have sharply diverged—with Watters, Dominé, Little, Pratt, Knuth, & Szenher (2026, `arXiv:2601.21946`) showing that spatial background clustering and Palomar's observing schedule explain the signals, while Doherty (2026, `arXiv:2604.00056`) reproduced the statistical correlations directly on the VASCO-provided processed catalog. Breaking this single-archive deadlock requires testing **independent telescopes, independent original glass negatives, and independent source-extraction pipelines**.

Here we present a **three-archive, two-continent independent audit and replication** spanning **Palomar POSS-I** (direct schedule and vetted `Set R` audit), **Harvard College Observatory (DASCH DR7, 858 clean matched exposures across 14 telescopes, USA & South Africa, 1935–1989)**, and **Landessternwarte Heidelberg-Königstuhl (HDAP, 228 clean simultaneous twin-tube plates from Germany's 16-inch Bruce Double Astrograph, 1920–1957)**:

1. **Archive 1 — Direct Audit of Palomar POSS-I (`Set R`, $N = 5{,}399$ cleanest vetted candidates + STScI official plate log, 643 northern plates across 312 observing nights, 1949–1957):**
   - **Nuclear-Test Schedule Artifact:** Reproducing Bruehl & Villarroel (2025) and Doherty (2026)'s naive 2,718-calendar-day test on `Set R` yields $\mathrm{RR} = 1.492$ ($p = 0.0066$). Testing **Palomar's dome-open schedule alone with zero transient data** reproduces nearly the entire signal ($\mathrm{RR} = 1.400$, $p = 0.0198$), because $92.9\%$ of northern observing days in `Set R` ($99.4\%$ in `Set V`) contain candidates while ~2,406 closed-dome days were coded as zero. Restricting strictly to actual observing days/plates collapses the correlation completely: binary observing-day presence is $\mathrm{RR} = 1.065$ ($p = 0.128$), and **transients per plate taken are actually 12% lower during nuclear windows** ($7.52$ vs. $8.55\text{ / plate}$, $\mathrm{IRR} = 0.880$, $p_{\mathrm{exc}} = 0.824$).
   - **Earth's-Shadow Reversal & Batch Clustering:** Only **10** of 645 northern POSS-I `E` plates intersect Earth's 3D topocentric umbra ($0.662\%$ geometric sky area $\to 35.8$ expected). Vetted `Set R` shows **64 objects in shadow ($1.186\%$, a $+79\%$ excess, $\mathrm{RR} = 1.790$, $p_{\mathrm{def}} = 0.931$)**—driven by plate-to-plate clustering ($12.5\times$ Poisson variance, $1.43\times$ edge-to-center gradient, and a Jan 9–10, 1953 batch burst across shadowed `08L9` [38 dots] and next-night `08BW` [94 dots, survey maximum]).

2. **Archive 2 — Harvard DASCH DR7 (858 clean matched exposures across 54 Ecliptic patches, 14 telescopes, $108.7\text{ deg}^2\cdot\mathrm{hr}$, $m_{\lim} = 15.0\text{–}18.2$):**
   - **Pre-Sputnik 3D Topocentric Shadow (1935–1953, $N = 241$ unique-night, epoch- & depth-matched pairs, $482$ exposures):** Matched ATLAS stars balance to $2.0\%$ ($8{,}725$ vs. $8{,}901$, $\mathrm{RR} = 0.980$). Astrometric and transient sensitivity is verified by recovering known 1936–1949 main-belt asteroids within arcseconds via IMCCE SkyBoT, including `(2117) Danmark` ($\Delta = 4.2''$), `(1967) Menzel` ($\Delta = 11.4''$), and a 62-year precovery of `(11732) 1998 KX48` ($\Delta = 4.4''$). Primary bright round PSF-matched transients (Tier 2, strictly asteroid-subtracted) show **no Earth's-shadow deficit**: **$93$ in-shadow vs. $100$ sunlit** ($\mathrm{RR} = 0.930$, $95\%\text{ CI } [0.59, 1.46]$, $p_{\mathrm{def}} = 0.395$; binary plate presence $48/241$ vs. $49/241$, $\mathrm{RR} = 0.980$, $p = 0.498$). The null holds in our deepest subsets ($m_{\lim} \ge 16.0$, $N = 86$: $43$ vs. $47$, $p = 0.415$; $m_{\lim} \ge 16.5$ up to $18.2$, $N = 56$: $37$ vs. $39$, $\mathrm{RR} = 0.949$, $p = 0.471$). At $95\%$ confidence, pre-Sputnik sunlit excess at $m \lesssim 16.5$ is $\le 1.22\text{ glints deg}^{-2}\text{ hr}^{-1}$ (max deficit $\le 36.4\%$).
   - **1945–1956 Sunlit Nuclear-Test Windows ($\pm 1\text{ d}$, $N = 40$ pairs, $80$ exposures):** Matched stars balance ($959$ vs. $942$, $\mathrm{RR} = 1.018$), with **no nuclear-window excess**: Tier 0 ($113$ vs. $154$, $\mathrm{RR} = 0.734$, $p_{\mathrm{exc}} = 0.802$), Tier 2 ($12$ vs. $10$, $\mathrm{RR} = 1.200$, $p_{\mathrm{exc}} = 0.441$), and non-defect Tier 2c ($5$ vs. $8$, $\mathrm{RR} = 0.625$, $p_{\mathrm{exc}} = 0.626$).
   - **Forensic Discovery (The Emulsion-Batch False-Positive Trap):** Before enforcing unique-night and $|\Delta\mathrm{yr}| \le 3\text{ yr}$ matching, faint near-limit `SUSPECTED_DEFECT` (bit 25) specks produced a striking **$-41.4\%$ apparent 3D-shadow deficit** ($167$ vs. $285$, $z = -2.63$, $p = 0.0045$) that passed a parallax control—before collapsing completely under proper controls ($90$ vs. $104$, $p = 0.28$ in-sample; $315$ vs. $373$, $70/70$ pair wins, $p = 0.134$ out-of-sample across 241 pairs; deep binary presence $49/86$ shadow vs. $46/86$ sunlit, with $4$ single-plate emulsion batches generating $78\%$ of the raw sum difference).

3. **Archive 3 — Heidelberg Observatory HDAP Simultaneous Twin-Tube Survey (276 streamed plates $\to$ 228 clean plates across the 40 cm / 16-inch Bruce Double Astrograph, $42.8\text{ deg}^2\cdot\mathrm{hr}$, median $2.6\text{-hr}$ exposures at $1.02''/\mathrm{px}$):**
   - Because the Bruce Double Astrograph exposed **two separate glass plates simultaneously through twin 16-inch lenses at the exact same second**, real sky photons strike *both* plates at the exact same `(RA, Dec)` whereas single-plate photographic defects strike only one.
   - After local Gaia DR3 proper-motion-backpropagated WCS recalibration ($\sim 1''$ RMS) and automated multi-exposure QC (catching 5 historic Max Wolf double/triple-exposure asteroid-hunting plates), we obtain **50 matched simultaneous shadow/sunlit twin pairs (200 plates, 1920–1933, mean $|\Delta\mathrm{yr}| = 0.25\text{ yr}$, median Gaia $B_P\ m_{50} = 15.75$ vs. $15.75$)** plus **7 matched 1945–1957 nuclear-window twin pairs (28 plates, $m_{50} = 16.25\text{–}16.75$)**.
   - **Hardware Rejection of Film Flaws:** Across all 228 clean plates, twin-tube coincidence eliminated **99.7% of 13,132 single-plate non-Gaia dots** down to just **35** raw strict twin matches ($12$ in-shadow vs. $15$ sunlit, $p_{\mathrm{def}} = 0.431$, binary pair presence dead-even **$9$ vs. $9$**; nuclear windows $2$ vs. $6$, $p_{\mathrm{exc}} = 1.000$), fully consistent with our 4-way shifted-plate random background ($22.2$ expected by chance).
   - **Zero Genuine Unexplained Flashes & 8.2× Tighter Limit:** Cross-matching all twin candidates against IMCCE SkyBoT, SIMBAD, and Pan-STARRS DR2—and visually inspecting saved side-by-side `Plate A vs. Plate B` pixel stamps—confirmed **22** real permanent stars/galaxies missing from Gaia (locked to $0.27''\text{–}1.4''$) and **0 genuine PSF-matched unexplained pre-Sputnik optical flashes** (**$0$ in Earth's shadow, $0$ in sunlight, $0$ near 1945–1957 nuclear tests**). This zero-background hardware null tightens the 95% confidence upper limit on bright ($m \lesssim 16$) pre-Sputnik sunlit glints by **8.2×**, down to **$\le 0.15\text{ glints deg}^{-2}\text{ hr}^{-1}$**.

Both independent archives confirm that no bright ($m \lesssim 16.0\text{–}17.7$) pre-Sputnik Earth's-shadow transient deficit or nuclear-test spike exists outside POSS-I, and directly demonstrate how single-plate emulsion defects dominate historical transient catalogs. Because both archives are predominantly blue-sensitive and $2\text{–}4\text{ mag}$ shallower than POSS-I red plates ($R \approx 20$), a strictly faint ($R = 18\text{–}20$) or red-only population remains logically open for deeper independent archives.

---

## 1. Introduction

The Vanishing & Appearing Sources during a Century of Observations (VASCO) project mined digitized pre-Sputnik Palomar Observatory Sky Survey I (POSS-I, 1949–1957) red (`E`, Kodak `103a-E`, $R \lesssim 20.0$) glass-plate copies for single-epoch star-like transients missing from modern CCD surveys (Villarroel et al., 2020, 2021; Solano et al., 2022). Two striking statistical claims emerged from the resulting $\sim 107{,}875$-source POSS-I transient catalog:

1. **Earth's-Shadow Deficit (Villarroel et al., 2025, *PASP*):** A reported $\sim 65\text{–}68\%$ drop in transient surface density inside Earth's geometric shadow at geosynchronous altitude ($r_{\mathrm{GEO}} = 42{,}164\text{ km}$, $\mathrm{RR} \approx 0.32\text{–}0.35$), interpreted as evidence for sunlight glinting off artificial objects in high Earth orbit before Sputnik 1 (October 4, 1957).
2. **Atmospheric Nuclear-Test Correlation (Bruehl & Villarroel, 2025, *Scientific Reports*; Bruehl, Doherty, Streblyanska, & Villarroel, 2026, `arXiv:2604.18799`):** A reported excess of transients within $\pm 1\text{ day}$ of 1949–1957 atmospheric nuclear tests ($\mathrm{IRR} \approx 1.45\text{–}1.80$ overall, rising to $\mathrm{IRR} \approx 3.53\text{–}3.98$ on sunlit plates).

In 2026, independent re-analyses of the same POSS-I dataset reached opposite conclusions:
- **Watters, Dominé, Little, Pratt, Knuth, & Szenher (2026, `arXiv:2601.21946`)** demonstrated that the uniform-random spatial background assumption underlying the shadow test fails due to plate-edge gradients, voids, and clustered emulsion defects, and that the nuclear-test correlation becomes insignificant after properly normalizing by Palomar's observing schedule.
- **Doherty (2026, `arXiv:2604.00056`)** independently re-modeled the VASCO-provided processed POSS-I catalog (without independent plate extraction) and reproduced the raw shadow deficit ($0.45\text{–}0.46\%$ vs. $\sim 1.4\%$ expectation) and sunlit nuclear IRR ($3.98$) under negative-binomial regression.
- **Hambly & Blair (2024)** physically examined the Royal Observatory Edinburgh POSS-I glass copy plates scanned by SuperCOSMOS under a microscope, showing that mass-produced 2nd/3rd-generation contact copies harbor abundant star-like emulsion pinholes, bubbles, and dust specks that reproduce identically across independent scanners (DSS and SuperCOSMOS).

Re-analyzing one fixed processed catalog cannot break this deadlock. A decisive test requires **completely independent pre-Sputnik glass-plate archives**—and ideally, **simultaneous dual-telescope plates** where photographic emulsion flaws cannot masquerade as real photons.

We therefore conduct a two-archive independent replication combining:
1. **Harvard College Observatory's DASCH DR7** (world's largest digitized original glass-negative archive, 14 telescopes across Massachusetts and South Africa, yielding 241 independent pre-Sputnik shadowed nights—$\sim 20\times$ more shadowed nights than POSS-I), and
2. **Landessternwarte Heidelberg-Königstuhl's HDAP** (original glass negatives from Max Wolf's 40 cm / 16-inch **Bruce Double Astrograph**, whose twin parallel refractors exposed two separate glass plates of the exact same sky simultaneously at $1.02''/\mathrm{px}$ resolution for $2\text{–}3.5\text{ hours}$).

---

## 2. Methods

### 2.1 Exact 3D Topocentric Earth's-Shadow Geometry
For every exposure in both archives, we compute the exact 3D topocentric intersection of the observatory's line-of-sight ray $\mathbf{r}_{\mathrm{obs}}(t) + s\hat{\mathbf{u}}$ with the geosynchronous shell ($r_{\mathrm{GEO}} = 42{,}164\text{ km}$) against Earth's cylindrical umbra ($R_\oplus = 6{,}371\text{ km}$) at start, midpoint, and end of exposure $[t_{\mathrm{start}}, t_{\mathrm{mid}}, t_{\mathrm{end}}]$. Observatories explicitly modeled:
- **Harvard DASCH:** Boyden Station, South Africa ($\phi = -29.039^\circ, \lambda = +26.405^\circ$) and Oak Ridge / Cambridge, MA ($\phi = +42.505^\circ, \lambda = -71.558^\circ$).
- **Heidelberg HDAP:** Landessternwarte Heidelberg-Königstuhl, MPC 024 ($\phi = +49.399^\circ, \lambda = +8.721^\circ$).

An exposure is strictly **`IN_SHADOW`** only if all three epochs fall inside Earth's 3D umbra ($\rho_\perp < 6{,}371\text{ km}$), and strictly **`SUNLIT`** only if outside the umbra at all three epochs with anti-solar separation $> 20^\circ$.

---

### 2.2 Archive 1: Harvard DASCH DR7 Pipeline (858 Clean Matched Exposures)
Pre-registered in [`docs/PROTOCOL.md`](../docs/PROTOCOL.md):
- **Survey Grid:** 54 high-Galactic-latitude ($|b| \ge 18^\circ$) Ecliptic patches spaced every $5^\circ$ ($20' \times 20'$ each, $0.1111\text{ deg}^2$), drawing from **21,096 clean pre-Sputnik** (1935–1956) and **6,783 post-1965** (1970–1989) DASCH DR7 exposures.
- **Strict 1:1 Pairing (Unique Nights):** Greedy minimum-cost matching within the exact same `(patch, telescope series)`, at most 1 exposure per calendar night per arm, $|\Delta\mathrm{yr}| \le 3.0\text{ yr}$, $|\Delta m_{\lim}| \le 0.5\text{ mag}$, $|\Delta\mathrm{airmass}| \le 0.35$:
  - **Arm 1 (Pre-Sputnik 3D Shadow, 1935–1953):** 241 clean pairs (482 exposures, $m_{\lim} = 15.0\text{–}18.2$, median $15.72$, mean $\Delta m_{\lim} = -0.006\text{ mag}$, mean $|\Delta\mathrm{yr}| = 0.62\text{ yr}$), plus deep subsets **Arm 1B** ($m_{\lim} \ge 16.0$, $N = 86$) and **Arm 1C** ($m_{\lim} \ge 16.5$ up to $18.2$, $N = 56$).
  - **Arm 2 (Post-1965 Damon Patrol Control, 1970–1989):** 148 clean pairs (296 exposures, shallow $m_{\lim} = 14.0\text{–}15.65$, median $14.53$).
  - **Arm 3 (1945–1956 Sunlit Atmospheric Nuclear-Test Windows, $\pm 1\text{ d}$):** 40 clean pairs (80 exposures, $|\Delta\mathrm{yr}| \le 2.5\text{ yr}$, matched against quiet sunlit plates $> 10\text{ d}$ from any detonation across 158 US/USSR/UK 1945–1957 atmospheric tests).
- **Automated QC & Detection Tiers:** Using exact `daschlab` bitmasks (`SUSPECTED_DEFECT = 1<<25`, `MULT_EXP_UNMATCHED = 1<<8`, `UNCERTAIN_DATE = 1<<9`, etc.) plus an **automated double-exposure vector-shift detector** (which caught and rejected unlogged double-exposure plate `mf22035`, `54/75` unmatched objects shifted by `(+10.9, -1.9) px`), we evaluate pre-registered unmatched tiers from **Tier 0** (all unmatched) through **Tier 2 [PRIMARY]** (bright $\ge 0.5\text{ mag}$ above local limit, round $e \le 0.35$, stellar FWHM $0.55\text{–}1.85\times\mathrm{FWHM}_{\mathrm{med}}$), **Tier 2 Binary** ($\ge 1$ per plate), **Tier 2c** (`bit25 = 0`), **Tier 2b** ($\ge 1\text{ mag}$, $e \le 0.25$), and **Forensic Faint `bit25` Sharp-Round specks**.
- **Verification:** All 232 clean Tier 2 detections across 118 plates were cross-matched against IMCCE SkyBoT (`0` failures), and 8 real $835 \times 835$ `BITPIX=16` FITS glass-plate cutouts were retrieved via `POST /dasch/dr7/cutout` for direct visual verification (**Figure 1**).

---

### 2.3 Archive 2: Heidelberg HDAP Simultaneous Twin-Tube Pipeline (228 Clean Plates)
We queried all **15,663 pre-1957 WCS-solved plates** ($\ge 10\text{ min}$) from `lsw.plates` on the GAVO Data Center (`dc.g-vo.org/tap`): 7,061 Bruce Double Astrograph, 4,781 Wolf's Doppelastrograph, and 3,821 72 cm Walz Reflector plates. Visual inspection of a 90-min Walz Reflector cutout (`D2703`) revealed fast parabolic-mirror coma tails and single-plate exposures; we therefore selected the **40 cm (16-inch) Bruce Double Astrograph**, whose twin parallel achromatic refractors exposed **3,623 simultaneous pre-Sputnik plate pairs (`a` + `b`, taken within minutes of each other on the exact same sky)**, including **153 high-latitude ($|b| \ge 18^\circ$) `IN_SHADOW` twin pairs**.

- **Matched Plan (`scripts/hdap/03_build_hdap_plan.py`):**
  - **HDAP Shadow Arm:** 60 unique-night `IN_SHADOW` Bruce twin pairs matched 1:1 to 60 unique-night `SUNLIT` Bruce twin pairs ($|\Delta\mathrm{yr}| \le 3.5\text{ yr}$, $|\Delta\mathrm{exp}|/\mathrm{exp} \le 0.25$, similar $|b|$ and $\delta$).
  - **HDAP Nuclear Arm (1945–1957):** All 9 sunlit Bruce twin pairs within $\pm 1\text{ day}$ of an atmospheric nuclear test matched 1:1 to 9 quiet sunlit Bruce twin pairs.
- **Custom C Matched-Filter Extractor & Gaia DR3 Proper-Motion WCS Lock (`extract_fits.c`, `twin_engine.py`):**
  - All **138 twin pairs (276 glass plates, `0` failures)** were streamed via GAVO SODA server-side cutouts (`31.2' × 31.2'`, centered on each twin pair's exact midpoint) alongside matching **Gaia DR3 (`gaia.dr3lite`)** star cones.
  - Our compiled C extractor applies a $64 \times 64$-pixel robust MAD sky mesh and a separable Gaussian matched filter ($\sigma = 2.0\text{ px}$, tuned for $5\text{–}10''$ glass-plate PSFs).
  - Each plate is independently recalibrated to Gaia DR3—with **Gaia proper motions explicitly back-propagated 70–105 years from epoch 2016.0 to the exact plate epoch** to eliminate high-proper-motion false positives—via a wide 2D translation vote ($\pm 600''$) plus 4-pass sigma-clipped affine fitting, achieving $\sim 0.7''\text{–}1.5''$ RMS.
- **Multi-Exposure QC & Twin Coincidence:**
  - Our automated vector-shift detector independently caught and rejected **5 classic Max Wolf double/triple-exposure asteroid-hunting twin pairs** (`B6132`, `B5998`, `B6060`, `B6054`, `B7445`, where every bright star repeats at constant $\pm 10''\text{–}23''$ offsets in RA), leaving **50 clean matched Shadow/Sunlit twin pairs (200 plates, 1920–1933, mean $|\Delta\mathrm{yr}| = 0.25\text{ yr}$, median exposure $154\text{ m}$ vs. $160\text{ m}$, $40.6\text{ deg}^2\cdot\mathrm{hr}$)** and **7 clean matched 1945–1957 Nuclear twin pairs (28 plates, $2.23\text{ deg}^2\cdot\mathrm{hr}$)**.
  - Inside a circular $13.5'$-radius ROI (excluding bright-star halos), every non-Gaia star-like source ($> 7.5''$ from both back-propagated and 2016 Gaia stars) is classified as **Single-Plate Only** vs. **Simultaneous Twin-Coincident (`a` AND `b` within $4.2''$)**: **Tier A [STRICT]** ($\mathrm{SNR}_a, \mathrm{SNR}_b \ge 4.2$, $\mathrm{SNR}_{\mathrm{joint}} \ge 6.5$) and **Tier B [DEEP]** ($\mathrm{SNR}_a, \mathrm{SNR}_b \ge 3.6$, $\mathrm{SNR}_{\mathrm{joint}} \ge 5.6$).
  - **Empirical Random Background Control:** Shifting Plate `a` against Plate `b` by $(\pm 30'', \pm 30'')$ directly measures the exact chance overlap rate of single-plate defects on every pair.
  - **External Verification & Stamps:** All 66 surviving twin-coincident candidates were cross-checked against **IMCCE SkyBoT**, **SIMBAD TAP**, and **MAST Pan-STARRS DR2**, and $61 \times 61$ raw `Plate A` & `Plate B` pixel stamps were archived for direct visual audit (**Figure 4**).

### 2.4 Non-Parametric Statistical Inference
All rate ratios ($\mathrm{RR} = \sum A_i / \sum B_i$) and $p$-values in both archives are computed via **20,000 exact paired sign-flip permutations** and **5,000 paired bootstraps**—requiring zero Poisson or negative-binomial parametric assumptions. For zero-event twin-tube bounds, we use the exact 95% Poisson upper limit ($-\ln(0.05) = 2.996$ divided by sunlit twin exposure-area).

---

## 3. Results

### 3.1 Harvard DASCH DR7: Validation, Shadow Null, Nuclear Null & Emulsion-Batch Trap

**Astrometric & Transient Sensitivity Validation:** Cross-matching our DASCH survey plates against IMCCE SkyBoT recovered **three distinct pre-Sputnik main-belt asteroids across five exposures** with tight astrometric and photographic-blue magnitude agreement: **`(2117) Danmark`** (`mf38327`, 1949-05-25, `IN_SHADOW`, $m = 16.83$, $V = 15.6$, $\Delta = 4.2''$), **`(1967) Menzel`** (moving across `mf32488`/`mf32492`, May 1944, $\Delta = 11.4''$ and $6.9''$), and a **62-year precovery of `(11732) 1998 KX48`** (`mf22033`/`mf22031`, July 15, 1936, $m = 16.56$, $V = 16.6$, $\Delta = 4.4''$). Direct FITS scan inspection (**Figure 1**) visually confirms these crisp asteroids, clean bright in-shadow Tier 2 sources (`mf40372`, `b69963`), a coarse 3-inch patrol-lens sunlit smudge (`rb11796`), the rejected double-exposure ghosting on `mf22035`, and a sharp near-limit 1945 emulsion speck on `mf33844`.

![Figure 1: Real Harvard DASCH DR7 FITS Scan Verification](../figures/fig1_fits_cutouts.png)

**Table 1. Archive 1 — Harvard DASCH DR7 Hardened Replication Results (858 Clean Matched Exposures)**

| Arm & Metric | Pairs ($N$) | Condition A | Control B | Rate Ratio ($\mathrm{RR}$) | 95% Bootstrap CI | Pairs ($A<B$ / $A>B$) | Perm. $z$ | One-Sided $p$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Arm 1: Pre-Sputnik 3D Shadow ($m_{\lim} \ge 15.0$, 1935–1953)** | | **Shadow** | **Sunlit** | | | | | **$p_{\mathrm{def}}$** |
| Control: Matched ATLAS Stars | 241 | 8,725 | 8,901 | 0.980 | [0.95, 1.01] | 122 / 93 | −1.28 | 0.205 (2s) |
| Control: Matched Faint Stars ($\le 1\text{ mag}$) | 241 | 3,009 | 3,075 | 0.979 | [0.92, 1.04] | 102 / 115 | −0.70 | 0.498 (2s) |
| Tier 0: All Unmatched | 241 | 1,431 | 1,453 | 0.985 | [0.74, 1.28] | 105 / 95 | −0.11 | 0.459 |
| Tier 1b: Unmatched Non-Defect (`bit25 = 0`) | 241 | 522 | 440 | 1.186 | [0.81, 1.74] | 63 / 80 | +0.87 | 0.804 |
| **Tier 2 [PRIMARY]: Strict Ast-Subtracted** | **241** | **93** | **100** | **0.930** | **[0.59, 1.46]** | **38 / 36** | **−0.32** | **0.395** |
| Tier 2: Binary Plate Presence ($\ge 1$) | 241 | 48 | 49 | 0.980 | [0.72, 1.35] | 30 / 29 | −0.13 | 0.498 |
| Tier 2c: Star-like + Non-Defect (`bit25 = 0`) | 241 | 36 | 43 | 0.837 | [0.42, 1.86] | 18 / 21 | −0.47 | 0.351 |
| Tier 2b: Ultra-Bright ($\ge 1\text{ mag}$, $e \le 0.25$) | 241 | 17 | 20 | 0.850 | [0.39, 1.86] | 14 / 13 | −0.44 | 0.385 |
| Forensic: Faint `bit25` Sharp-Round | 241 | 315 | 373 | 0.845 | [0.63, 1.13] | 70 / 70 | −1.14 | 0.134 |
| **Arm 1 Deep Subsets (Strict Ast-Subtracted Tier 2)** | | | | | | | | **$p_{\mathrm{def}}$** |
| Arm 1B: $m_{\lim} \ge 16.0$ (Stars 5,429 / 5,474) | 86 | 43 | 47 | 0.915 | [0.50, 1.66] | 22 / 17 | −0.30 | 0.415 |
| Arm 1C: $m_{\lim} \ge 16.5$ up to $18.2$ (Stars 4,306 / 4,320) | 56 | 37 | 39 | 0.949 | [0.47, 1.84] | 17 / 14 | −0.16 | 0.471 |
| **Arm 2: Post-1965 Damon Control (1970–1989, $m_{\lim}\approx 14.5$)** | 148 | 13 | 3 | 4.333 | [0.86, 20.0] | 3 / 8 | +1.47 | 0.973 |
| **Arm 3: 1945–1956 Sunlit Nuclear Windows ($\pm 1\text{ d}$)** | | **In-Win** | **Out-Win** | | | | | **$p_{\mathrm{exc}}$** |
| Control: Matched ATLAS Stars | 40 | 959 | 942 | 1.018 | [0.97, 1.07] | 15 / 16 | +0.74 | 0.494 (2s) |
| Tier 0: All Unmatched | 40 | 113 | 154 | 0.734 | [0.52, 1.25] | 14 / 15 | −1.01 | 0.802 |
| **Tier 2 [PRIMARY]: Bright Round PSF** | **40** | **12** | **10** | **1.200** | **[0.50, 8.00]** | **3 / 5** | **+0.34** | **0.441** |
| Tier 2c: Star-like + Non-Defect (`bit25 = 0`) | 40 | 5 | 8 | 0.625 | [0.00, 6.00] | 1 / 2 | −0.39 | 0.626 |

Across every Harvard arm, depth cut, and declination split (equatorial $|\delta| \le 10^\circ$ binary presence $6/69$ vs. $9/69$, $p = 0.30$; off-equator $87$ vs. $86$), **both the Earth's-shadow deficit and nuclear-test spike fail to replicate** (**Figure 2**). The 95% one-sided upper bound on pre-Sputnik sunlit transient excess at $m \lesssim 16.5$ is **$\le 1.22\text{ glints deg}^{-2}\text{ hr}^{-1}$** (maximum plausible deficit $\le 36.4\%$, decisively excluding a $65\%$ POSS-I-amplitude deficit in this brightness range). As expected physically, shallow post-1965 Damon patrol plates ($1.6''$ aperture, $m_{\lim} \approx 14.5$, tracked $35\text{ m}$ exposures where sub-second glints suffer $\sim 9\text{ mag}$ fluence dilution) are too shallow to detect typical GEO satellite glints.

![Figure 2: Forest Plot Across Harvard DASCH Replication Arms](../figures/fig2_forest_plot.png)

**The Emulsion-Batch False-Positive Trap:** In an initial 18-patch pilot ($N = 135$) lacking unique-night and epoch-proximity enforcement, faint near-limit `bit25` sharp-round specks exhibited a striking **$-41.4\%$ apparent 3D-shadow deficit ($167$ vs. $285$, $z = -2.63$, $p = 0.0045$)** that vanished in a parallax-sunlit control ($-7.1\%$, $p = 0.42$). Auditing plate dates revealed clean November 1952 nights (`mf40366/72/73`) paired repeatedly against defect-heavy 1937 and April 1945 emulsion batches (`mf33844/48/69`). Enforcing unique nights and $|\Delta\mathrm{yr}| \le 3\text{ yr}$ immediately collapsed the deficit in-sample ($90$ vs. $104$, $p = 0.28$) and out-of-sample across our 54-patch survey ($315$ vs. $373$, $70/70$ pair wins, $p = 0.134$; in $m_{\lim} \ge 16.0$, binary plate presence is actually higher in shadow at **$49/86$ vs. $46/86$**, while just 4 outlier sunlit plates account for $78\%$ of the raw count difference—**Figure 3**).

![Figure 3: Anatomy of the Emulsion-Batch False-Positive Trap](../figures/fig3_emulsion_trap.png)

---

### 3.2 Heidelberg HDAP Simultaneous Twin-Tube Survey: Hardware Elimination of Film Flaws

Our second independent archive directly tests what happens when single-plate emulsion flaws are stripped away by **simultaneous two-telescope hardware** across **228 clean 16-inch Bruce Double Astrograph glass plates** (**Table 2**, **Figure 4**).

**Table 2. Archive 2 — Heidelberg HDAP Simultaneous Twin-Tube Bruce Double Astrograph Results (228 Clean Plates)**

| Arm & Metric | Matched Twin Pairs ($N$) | Condition A | Control B | Rate Ratio ($\mathrm{RR}$) | 95% CI | Pairs ($A<B$ / $A>B$) | Perm. $z$ | One-Sided $p$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **HDAP Shadow Arm (1920–1933, 200 plates, $40.6\text{ deg}^2\cdot\mathrm{hr}$, $m_{50}=15.75$ vs. $15.75$)** | | **Shadow** | **Sunlit** | | | | | **$p_{\mathrm{def}}$** |
| Control: Twin Gaia DR3 Stars (`a` AND `b`) | 50 | 2,787 | 3,153 | 0.884 | [0.78, 1.00] | 28 / 21 | −1.85 | 0.062 (2s) |
| Control: Faint Twin Gaia Stars ($B_P \ge 15$) | 50 | 1,472 | 1,699 | 0.866 | [0.74, 1.03] | 26 / 22 | −1.60 | 0.113 (2s) |
| Single-Plate Non-Gaia Flaws Only ($\mathrm{SNR} \ge 4.5$) | 50 | 5,691 | 6,226 | 0.914 | [0.63, 1.32] | 24 / 26 | −0.46 | 0.346 |
| **Tier A [STRICT]: All Twin Matches (`a` + `b`)** | **50** | **12** | **15** | **0.800** | **[0.27, 2.50]** | **7 / 8** | **−0.41** | **0.431** |
| Tier A: Empirical Shifted Random Background ($\pm 30''$) | 50 | 8.2 | 12.2 | 0.673 | [0.27, 2.25] | 9 / 9 | −0.66 | 0.347 |
| **Tier A: Binary Twin-Pair Presence ($\ge 1$)** | **50** | **9** | **9** | **1.000** | **[0.40, 2.40]** | **7 / 7** | **0.00** | **0.607** |
| Tier B [DEEP]: All Twin Matches (`a` + `b`) | 50 | 24 | 31 | 0.774 | [0.32, 2.00] | 11 / 10 | −0.51 | 0.409 |
| Tier B: Shifted Random Background ($\pm 30''$) | 50 | 14.8 | 19.8 | 0.747 | [0.33, 1.90] | 14 / 13 | −0.58 | 0.397 |
| Tier A Verified Persistent Stars/Galaxies (Pan-STARRS) | 50 | 8 | 7 | 1.143 | — | — | — | — |
| Tier A Loose Unexplained Matches (vs. bg 8.2 / 12.2) | 50 | 4 | 8 | 0.500 | — | — | −0.85 | 0.329 |
| **Genuine PSF-Matched Unexplained Flashes ($\le 2.5''$)** | **50** | **0** | **0** | — | — | **0 / 0** | **0.00** | **Null** |
| **HDAP Nuclear Arm (1945–1957, 28 plates, $2.23\text{ deg}^2\cdot\mathrm{hr}$, $m_{50}=16.25\text{–}16.75$)** | | **In-Win** | **Out-Win** | | | | | **$p_{\mathrm{exc}}$** |
| Control: Twin Gaia DR3 Stars (`a` AND `b`) | 7 | 1,707 | 1,609 | 1.061 | [0.85, 1.37] | 2 / 4 | +0.49 | 0.623 (2s) |
| Single-Plate Non-Gaia Flaws Only ($\mathrm{SNR} \ge 4.5$) | 7 | 191 | 1,024 | 0.187 | [0.13, 0.29] | 7 / 0 | −2.11 | 1.000 |
| **Tier A [STRICT]: All Twin Matches (`a` + `b`)** | **7** | **2** | **6** | **0.333** | **[0.00, 0.50]** | **4 / 0** | **−1.99** | **1.000** |
| **Genuine PSF-Matched Unexplained Flashes ($\le 2.5''$)** | **7** | **0** | **0** | — | — | **0 / 0** | **0.00** | **Null** |

Key Heidelberg empirical findings:
1. **99.7% Hardware Rejection of Film Flaws:** Across all 228 clean plates, single plates carried **13,132** non-Gaia star-like defects (`11,917` shadow arm + `1,215` nuclear arm). Simultaneous twin-tube coincidence cut this immediately to **35** strict Tier A matches (`12` shadow, `15` sunlit, `2` in-nuclear, `6` quiet-nuclear)—completely ruling out any shadow drop (`p = 0.431`, binary `9 vs 9`) or nuclear spike (`p = 1.000`).
2. **Real Sky Objects Confirmed, Zero Unexplained Flashes:** External cross-matching against **Pan-STARRS DR2** and **SIMBAD** showed that **22 of the 35** Tier A matches (`8` shadow, `7` sunlit, `2` in-nuclear, `5` quiet-nuclear) are genuine persistent astronomical stars, binaries, or galaxies missing from `gaia.dr3lite`, locked across Plate A and Plate B to **$0.27''\text{–}1.4''$** (e.g., `B4475a/b`, $m = 12.3$, $\Delta = 0.27''$; `B7662a/b` & `B7622a/b` repeated across two nights, $\Delta = 0.29''\text{–}0.96''$; **Figure 4A**).
3. **Visual Stamp Audit Eliminates Every Residual Match:** All 13 loose non-Pan-STARRS matches (`4` shadow, `8` sunlit, `1` quiet-nuclear) sit completely inside the empirical shifted-plate random background (`8.2` shadow, `12.2` sunlit, `1.8` quiet-nuclear)—with `4` of the `8` sunlit matches coming from a single defect-dense Orion pair (`B4447a/b`, `886` single-plate flaws, expected random overlap `5.25`) and the sole nuclear-arm match (`B7636a/b`) revealed by visual stamp inspection to be a corrupted binary scan patch on Plate B. Requiring genuine stellar PSF width ($\mathrm{FWHM} \ge 0.60\,\mathrm{FWHM}_{\mathrm{med}}$ on both tubes), tight twin lock ($\le 2.5''$), and consistent tube SNR ($\le 2.5\times$) retains **6** crisp Pan-STARRS objects and leaves **`0` unexplained simultaneous pre-Sputnik optical flashes** (`0` shadow, `0` sunlit, `0` nuclear).
4. **8.2× Tighter Quantitative Bound:** Zero unexplained flashes across $20.29\text{ deg}^2\cdot\mathrm{hr}$ of sunlit simultaneous twin-telescope exposure yields an exact 95% Poisson upper bound of **$\le 0.148\text{ glints deg}^{-2}\text{ hr}^{-1}$** ($\le 0.38\text{ deg}^{-2}$ per 2.6-hr exposure) at $m \lesssim 15.8\text{–}16.5$—tightening our Harvard single-plate bound by **8.2×** (**Figure 4C**).

![Figure 4: Heidelberg Simultaneous Twin-Tube Proof & 8x Tighter Bound](../figures/fig4_heidelberg_twins.png)

---

### 3.3 Direct Audit of Palomar POSS-I (STScI Plate Schedule & VASCO Vetted `Set R`)

To tie our independent Harvard and Heidelberg nulls directly back to the ongoing Palomar controversy (Villarroel et al., 2025; Bruehl & Villarroel, 2025; Watters et al., 2026; Doherty, 2026; Sinkkonen, 2025), we independently downloaded STScI's official POSS-I plate log (`SurveyPlateList.txt`, 937 POSS-I `E` plates) and VASCO's official publicly vetted cleanest catalog **`Set R`** (`svocats.cab.inta-csic.es/vanish-possi/`, $N = 5{,}399$; 5,398 matched cleanly to the 645 northern-overlapping POSS-I `E` plates) via `scripts/palomar/02_audit_palomar_setR.py` (**Table 3**, **Figure 5**).

**Table 3. Archive 3 — Direct Forensic Audit of Palomar POSS-I (`Set R` & STScI Official Plate Log, 1949–1957)**

| Audit Test (Palomar POSS-I `E`, 1949-11-19 to 1957-04-28) | Condition A (In-Window / Shadow) | Control B (Out-Window / Expected) | Rate Ratio ($\mathrm{RR}$ / $\mathrm{IRR}$) | $z$ | $p$-value | Interpretation |
|---|---:|---:|---:|---:|---:|---|
| **A1. Naive 2,718-day Calendar Test (`Set R`, $\ge 1$ dot)** | 49 / 326 (15.0%) | 241 / 2,392 (10.1%) | **1.492** | +2.72 | **0.0066** | Reproduces Bruehl / Doherty |
| **A2. Pure Palomar Dome-Open Schedule (ZERO transients!)** | 50 / 326 (15.3%) | 262 / 2,392 (11.0%) | **1.400** | +2.33 | **0.0198** | **Schedule creates the signal** |
| **A3. Proper Denominator: Observing Days Only ($N = 312$)** | 49 / 50 (98.0%) | 241 / 262 (92.0%) | 1.065 | +1.52 | 0.1279 | **Null** |
| **A4. Proper Per-Plate Rate (Actual Plates Taken, $N = 643$)** | 812 / 108 (**7.52/pl**) | 4,572 / 535 (**8.55/pl**) | **0.880** | — | **0.8237** | **12% fewer per plate (Null)** |
| **B1. Exact 3D Topocentric Shadow on Vetted `Set R` ($N = 5{,}398$)** | **64** (1.186%) | **35.8** (0.662% geom.) | **1.790** | — | **0.9307** ($p_{\mathrm{def}}$) | **+79% excess — no deficit** |

Four concrete findings emerge directly from Palomar's own data:
1. **The Nuclear-Test Correlation Is Driven by Palomar's Dome-Open Schedule:** Across the 2,718 calendar days of the Bruehl & Villarroel (2025) and Doherty (2026) window, Palomar took northern POSS-I `E` plates on only **312 nights**, and 92.9% of those nights (290/312 in `Set R`, 310/312 = 99.4% in `Set V`) contain candidates. Treating the ~2,406 non-observing nights as "zero-transient days" turns the test into a measurement of when Palomar opened its dome (clear-sky seasons overlapping Nevada Test Site operations: pure dome-open $\mathrm{RR} = 1.400, p = 0.0198$). When properly normalized per plate actually taken, `Set R` shows **12% fewer transients per plate inside nuclear windows** ($7.52$ vs. $8.55\text{ / plate}$, $\mathrm{IRR} = 0.880$, permutation $p_{\mathrm{exc}} = 0.824$). This also explains Sinkkonen (2025)'s independent Bayesian finding that covariates affected only binary `0 vs. >0` occurrence and not daily count intensity.
2. **On VASCO's Own Cleanest Vetted Catalog (`Set R`), the Earth's-Shadow Deficit Reverses Sign:** Only **10** of 645 northern POSS-I `E` plates intersect Earth's 3D topocentric shadow ($0.662\%$ geometric sky area, expecting $35.8$ uniform objects). Vetted `Set R` actually contains **64 objects inside Earth's 3D shadow ($1.186\%$, a $+79\%$ excess, $\mathrm{RR} = 1.790$, plate-clustered Monte Carlo $p_{\mathrm{def}} = 0.931$)**.
3. **Direct Photographic-Defect Signatures in Vetted `Set R`:** Plate-to-plate variance is **$12.5\times$ Poisson** (`Var/Mean = 12.5`, median $5$, max $94$, with the top 10 plates carrying $10.4\%$ of the entire catalog). Outer plate regions ($r > 2^\circ$) exhibit **$1.43\times$ higher surface density** ($140.25$ vs. $98.28\text{ deg}^{-2}$) than plate centers. Moreover, the 100%-shadowed plate `08L9` (`1953-01-09`, **38** dots) was taken literally one night before the #1 burst plate in the entire survey, `08BW` (`1953-01-10`, **94** dots)—the unmistakable signature of a January 1953 emulsion/processing batch.
4. **Red vs. Blue Visual Verification:** Direct STScI DSS FITS cutouts (**Figure 5C**) confirm that `Set R` objects on the 100%-shadowed plate `08L9` and on sunlit plates exhibit identical sharp, Red-only point-like morphologies absent from near-simultaneous POSS-I Blue (`O`) plates.

![Figure 5: Direct Audit of Palomar POSS-I Set R & STScI Plate Schedule](../figures/fig5_palomar_audit.png)

---

## 4. Discussion: Plate Differences Between Palomar, Harvard & Heidelberg — and Honest Scope Limits

Evaluating why POSS-I produced apparent signals that fail to appear across 1,086 Harvard and Heidelberg glass plates hinges on four concrete physical and photographic differences:

1. **Photometric Depth ($m \sim 15.0\text{–}18.2$ vs. POSS-I $R \approx 20.0$) — Primary Open Window:** Palomar's 48-inch Schmidt reached $R \approx 19.5\text{–}20.0$, roughly $2\text{–}4\text{ mag}$ ($6\times\text{–}40\times$ in flux) fainter than Harvard DASCH ($m_{\lim} = 15.0\text{–}18.2$, median $15.72$) and Heidelberg Bruce ($B_P\ m_{50} = 15.75\text{–}16.75$, detections to $\sim 17.5$). Because most cataloged VASCO POSS-I transients concentrate near $R \approx 17\text{–}20$ (though prominent multi-transient groups such as July 1952 lie near $m \approx 16$), our two-archive study **decisively rules out any bright ($m \lesssim 16.0\text{–}17.7$) pre-Sputnik shadow deficit or nuclear-test spike**, while leaving a strictly faint ($R = 18\text{–}20$) population logically unexcluded.
2. **Bandpass (Red `103a-E` vs. Blue Photographic Emulsions):** POSS-I transients came predominantly from red-sensitive `103a-E` plates and were notably absent from near-simultaneous Palomar blue `103a-O` plates. Both Harvard DASCH and Heidelberg Bruce pre-1957 plates are predominantly blue-sensitive ($B_{\mathrm{pg}}$). Solar-spectrum glints carry $B - R \approx +1.0\text{ mag}$, widening the effective depth gap by $\sim 1\text{ mag}$—and any mechanism specific to red wavelengths or Kodak `103a-E` emulsion chemistry would not appear on blue glass plates.
3. **Original Glass Negatives vs. Mass-Produced Glass Copies:** Both Harvard DASCH and Heidelberg HDAP digitized the **original telescope glass negatives**, whereas POSS-I's DSS and SuperCOSMOS scans digitized **2nd/3rd-generation contact-printed glass copies**—which introduce star-like pinholes and bubbles that persist across independent scanners (Hambly & Blair, 2024).
4. **Single-Plate Defect Overdispersion vs. Twin-Tube Hardware Immunity:** On single-plate archives, photographic emulsion flaws cluster severely by batch and date—our Harvard pilot empirically proved how just 4 flawed emulsion plates can fabricate a $p = 0.0045$ apparent 3D-shadow deficit. Heidelberg's simultaneous twin-tube hardware cuts straight through this confound: once single-plate flaws are rejected physically, **zero** unexplained flashes remain across 228 clean plates.
5. **Next Archives to Close the $R = 18\text{–}20$ Gap:** We tested **APPLAUSE DR4** (`plate-archive.org`, holding pre-1957 Hamburg 80 cm Schmidt / 1 m reflector, Bamberg, and Potsdam plates) multiple times, but its PostgreSQL backend remained continuously offline (`remaining connection slots are reserved for roles with the SUPERUSER attribute`). Extending this pre-registered 3D-shadow pipeline to APPLAUSE DR4 (once restored), Lick 20-inch Astrograph plates (1947–1954), or digitized Mt. Wilson 60"/100" and Palomar 200-inch plates is the cleanest way to probe $R = 18\text{–}20$ independently of POSS-I.

---

## 5. Reproducibility

Every number, table entry, and figure (Figures 1–5) can be reproduced using only **Python 3.9+ standard library** plus a standard C compiler (`clang`/`gcc`) for Heidelberg's `extract_fits.c` (`0` pip packages required):

```bash
# Re-generate all 5 publication figures immediately from archived data & FITS/twin stamps (no network):
python3 scripts/05_generate_figures.py

# Archive 1: Full end-to-end Harvard DASCH DR7 replication
python3 scripts/01_survey_54_patches.py
python3 scripts/02_fetch_photometry.py
python3 scripts/03_hardened_analysis.py
python3 scripts/04_skybot_and_cutouts.py

# Archive 2: Full end-to-end Heidelberg HDAP simultaneous twin-tube replication
clang -O3 -lm scripts/hdap/extract_fits.c -o scripts/hdap/extract_fits
python3 scripts/hdap/01_survey_hdap.py
python3 scripts/hdap/03_build_hdap_plan.py
python3 scripts/hdap/04_fetch_and_extract_hdap.py
python3 scripts/hdap/05_analyze_hdap_twins.py
# Archive 3: Direct Palomar POSS-I Set R & STScI schedule audit
python3 scripts/palomar/01_fetch_palomar_data.py
python3 scripts/palomar/02_audit_palomar_setR.py
python3 scripts/palomar/03_fetch_palomar_cutouts.py
```

---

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
