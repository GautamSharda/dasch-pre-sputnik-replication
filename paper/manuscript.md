# A Three-Archive Pre-Sputnik Audit of the Earth's-Shadow Transient Deficit and Nuclear-Test Correlation Across Palomar (POSS-I), Harvard (DASCH DR7), and Heidelberg Simultaneous Twin-Tube (HDAP) Glass Plates

> **Draft v2 Revision Notice:** Independent methodological revision proposal prepared for author review, updating the `v1.0.2` baseline (`7d8fc03`) with audited timestamp handling, an exploratory reanalysis of the publicly released ~107,875-object `VASCO-ML v2.0.0` catalog, proxy-adjusted HDAP bound caveats, and harmonized DASCH method descriptions. All `v1.0.2` baseline values are preserved alongside corrected v2 values.

**Authors:** Gautam Sharda (`me@gautamsharda.com`) & Neon (Antigravity)  
**Zenodo Preprint DOI (`v1.0.2` baseline):** `10.5281/zenodo.25451744` (`https://doi.org/10.5281/zenodo.25451744`)  
**Short Title:** Three-Archive Pre-Sputnik Shadow & Nuclear Audit (Palomar + Harvard + Heidelberg)  
**Repository & Data:** `https://github.com/GautamSharda/dasch-pre-sputnik-replication` — Complete reproduction pipeline (Python 3 stdlib + single-file C extractor for DASCH/HDAP/Set R; optional `numpy`/`pandas`/`scipy`/`statsmodels` for the full-catalog Palomar v2 reanalysis), verified catalogs, FITS scan cutouts, DSS scans, and simultaneous twin-plate pixel stamps.  
**Pre-Registration & Post-Pilot Hardening:** Initial Harvard DASCH design frozen in [`docs/PROTOCOL.md`](../docs/PROTOCOL.md) prior to photometry retrieval; post-pilot hardening changes (`24 -> 54` patches, `K=2 -> 1:1` unique-night matching, `|Δyr| <= 3 yr`, `limMagAtlas >= 15.0/14.0/13.5`) and exploratory v2 Palomar full-catalog analyses are explicitly distinguished below.

---

## Abstract

Recent studies of digitized Palomar Observatory Sky Survey I (POSS-I, 1949–1957) glass-plate copies have reported two striking pre-Sputnik anomalies: (i) a $\sim 65\text{–}68\%$ deficit of short-lived, star-like optical transients inside Earth's geometric shadow at geosynchronous altitude (Villarroel et al., 2025), and (ii) a $3.5\text{–}4.0\times$ excess of sunlit transients within $\pm 1\text{ day}$ of atmospheric nuclear-weapons tests (Bruehl & Villarroel, 2025). Subsequent re-analyses of the same POSS-I catalog have sharply diverged—with Watters, Dominé, Little, Pratt, Knuth, & Szenher (2026, `arXiv:2601.21946`) showing that spatial background clustering and Palomar's observing schedule explain the signals, while Doherty (2026, `arXiv:2604.00056`) reproduced the statistical correlations directly on the VASCO-provided processed catalog. Breaking this single-archive deadlock requires testing **independent telescopes, independent original glass negatives, and independent source-extraction pipelines**.

Here we present a **three-archive, two-continent independent audit and replication** spanning **Palomar POSS-I** (direct schedule and vetted `Set R` audit), **Harvard College Observatory (DASCH DR7, 858 clean matched exposures across 14 telescopes, USA & South Africa, 1935–1989)**, and **Landessternwarte Heidelberg-Königstuhl (HDAP, 228 clean simultaneous twin-tube plates from Germany's 16-inch Bruce Double Astrograph, 1920–1957)**:

1. **Archive 1 — Palomar POSS-I (Exploratory Full-Catalog Reanalysis on `VASCO-ML v2.0.0`, $N = 107{,}875$ across 635 plates + Audited `Set R` Side Audit, $N = 5{,}399$):**
   - **Full-Catalog Nuclear-Window Analysis (633 Surveyed Plates, 1949–1957):** Naive 2,718-calendar-day tests that code ~2,400 unobserved nights as zero conflate telescope scheduling with transient rates. Using raw STScI plate dates, the pure northern observing schedule yields $\mathrm{RR} = 1.400$ ($p = 0.0198$), though replacing raw STScI dates with asteroid-calibrated plate dates (`donalhill/poss-transients`) reduces the pure schedule ratio to $\mathrm{RR} = 1.191$ ($p = 0.259$). Restricting the full 107,875-object catalog strictly to the 633 surveyed plates with exposure offsets, pointing/season/depth/FWHM/year covariates, and month-clustered standard errors yields **no clear nuclear-window excess**: U.S. post-test `[0, +1, +2]` UTC adjusted $\mathrm{IRR} = 1.010$ ($95\%\text{ CI } [0.75, 1.36]$, $p = 0.947$, shifted-calendar placebo $p = 0.345$; without year dummies $1.090$, $p = 0.371$; sunlit-only plates $1.012$, $p = 0.937$), with consistent near-null results for U.S. symmetric `[-1, 0, +1]` UTC ($1.100$, $[0.89, 1.37]$), U.S. local dates ($1.031$, $[0.82, 1.30]$), and worldwide symmetric UTC ($0.889$, $[0.73, 1.09]$). These intervals strongly disfavor a $3.5\text{–}4.0\times$ sunlit excess while remaining compatible with modest ($\sim 15\text{–}35\%$) effects.
   - **Full-Catalog Earth's-Shadow Analysis (Pooled vs. Within-Plate Estimands Separated):** Using calibrated midpoints and exposure-integrated topocentric geometry across all 635 plates (`114,300` plate-aware controls), only **7 nights** carry shadow support. The **pooled** ratio across all plates is $0.625\times$ ($407.9$ vs. $652.9$, night-bootstrap $95\%\text{ CI } [0.18, 1.36]$; conical-umbra sensitivity $0.606\times$, $[0.15, 1.25]$). Conditioning on each partly shadowed plate's own total (**within-plate estimand**, 5 nights, excluding 100%-shadowed `XE422`) yields $0.878\times$ ($[0.73, 10.63]$, rising to $1.519\times$ omitting `XE415`), and **$0.895\times$** ($[0.75, 11.07]$; placebo-shadow cross-validation median $0.897\times$) under an empirical tangent-plane density map from unshadowed plates. ML-weighted ($0.584\times$ pooled / $0.819\times$ matched) and top-decile ML ($0.444\times$ pooled, $[0.035, 1.12]$ / $0.736\times$ matched, dominated by `XE415`) sensitivities are reported transparently. Under cluster-aware uncertainty, the full catalog yields **no clear evidence** of a shadow deficit—which is not proof of zero effect, and within-plate contrasts cannot test a uniform whole-plate deficit.
   - **Audited `Set R` Side Audit ($N = 5{,}399$):** `Set R` is a vanishing-star subset (not a direct replication of the 107,875 catalog) with 93/645 empty northern plates ($+16.8\%$ sky-coverage shift). Fixing the `v1.0.2` STScI decimal-hour `UTobservation` parser (`360/937` records with `cc >= 60`, e.g., `08L9 = 06:67 -> 06:40:12 UTC`) shifts `Set R` from 10 to 9 shadowed plates ($63$ vs. $32.0$ all-plate / $37.4$ populated-plate expected) and collapses to $\mathrm{RR} = 1.063$ ($25$ vs. $23.5$) when single burst plate `08L9` is omitted. We therefore withdraw the `v1.0.2` `+79%` shadow-reversal headline while retaining `Set R`'s verified overdispersion ($12.5\times$ Poisson) and edge-gradient ($1.43\times$) diagnostics.

2. **Archive 2 — Harvard DASCH DR7 (858 clean matched exposures across 54 Ecliptic patches, 14 telescopes, $108.7\text{ deg}^2\cdot\mathrm{hr}$, $m_{\lim} = 15.0\text{–}18.2$):**
   - **Pre-Sputnik 3D Topocentric Shadow (1935–1953, $N = 241$ unique-night, epoch- & depth-matched pairs, $482$ exposures):** Matched ATLAS stars balance to $2.0\%$ ($8{,}725$ vs. $8{,}901$, $\mathrm{RR} = 0.980$). Astrometric and source-detection capability is verified by recovering known 1936–1949 main-belt asteroids within arcseconds via IMCCE SkyBoT, including `(2117) Danmark` ($\Delta = 4.2''$), `(1967) Menzel` ($\Delta = 11.4''$), and a 62-year precovery of `(11732) 1998 KX48` ($\Delta = 4.4''$). Primary bright round PSF-matched transients (Tier 2, strictly asteroid-subtracted) show **no bright blue-band Earth's-shadow deficit**: **$93$ in-shadow vs. $100$ sunlit** ($\mathrm{RR} = 0.930$, $95\%\text{ CI } [0.59, 1.46]$, $p_{\mathrm{def}} = 0.395$; binary plate presence $48/241$ vs. $49/241$, $\mathrm{RR} = 0.980$, $p = 0.498$; restricting to $|\Delta\mathrm{airmass}| \le 0.35$, $N = 232$, gives raw Tier 2 $89$ vs. $99$, $p = 0.340$). The null holds in our deepest subsets ($m_{\lim} \ge 16.0$, $N = 86$: $43$ vs. $47$, $p = 0.415$; $m_{\lim} \ge 16.5$ up to $18.2$, $N = 56$: $37$ vs. $39$, $\mathrm{RR} = 0.949$, $p = 0.471$). At $95\%$ confidence, pre-Sputnik sunlit excess at $m \lesssim 16.5$ is $\le 1.22\text{ glints deg}^{-2}\text{ hr}^{-1}$ (max deficit $\le 36.4\%$).
   - **1945–1956 Sunlit Nuclear-Test Windows ($\pm 1\text{ d}$, $N = 40$ pairs, $80$ exposures):** Matched stars balance ($959$ vs. $942$, $\mathrm{RR} = 1.018$), with no excess observed: Tier 0 ($113$ vs. $154$, $\mathrm{RR} = 0.734$, $p_{\mathrm{exc}} = 0.802$), Tier 2 ($12$ vs. $10$, $\mathrm{RR} = 1.200$, $95\%\text{ CI } [0.50, 8.00]$, $p_{\mathrm{exc}} = 0.441$), and non-defect Tier 2c ($5$ vs. $8$, $\mathrm{RR} = 0.625$, $p_{\mathrm{exc}} = 0.626$). Because the Tier 2 CI spans $[0.50, 8.00]$, Arm 3 alone is underpowered to exclude a $1.5\text{–}4\times$ effect.
   - **Forensic Discovery (The Emulsion-Batch False-Positive Trap):** Before enforcing unique-night and $|\Delta\mathrm{yr}| \le 3\text{ yr}$ matching, faint near-limit `SUSPECTED_DEFECT` (bit 25) specks produced a striking **$-41.4\%$ apparent 3D-shadow deficit** ($167$ vs. $285$, $z = -2.63$, $p = 0.0045$) that passed a parallax control—before collapsing completely under proper controls ($90$ vs. $104$, $p = 0.28$ in-sample; $315$ vs. $373$, $70/70$ pair wins, $p = 0.134$ out-of-sample across 241 pairs; deep binary presence $49/86$ shadow vs. $46/86$ sunlit, with $4$ single-plate emulsion batches generating $78\%$ of the raw sum difference).

3. **Archive 3 — Heidelberg Observatory HDAP Simultaneous Twin-Tube Survey (276 streamed plates $\to$ 228 clean plates across the 40 cm / 16-inch Bruce Double Astrograph, $42.8\text{ deg}^2\cdot\mathrm{hr}$, median $2.6\text{-hr}$ exposures at $1.02''/\mathrm{px}$):**
   - Because the Bruce Double Astrograph exposed **two separate glass plates simultaneously through twin 16-inch lenses** (audited median shutter overlap $99.9\%$ across all 138 planned pairs, median $|\Delta t_{\mathrm{start}}| = 0.2\text{ min}$, $0$ zero-overlap pairs after accounting for 7 midnight-rollover GAVO timestamps), real sky photons strike *both* plates at the same `(RA, Dec)` whereas single-plate photographic defects strike only one.
   - After local Gaia DR3 proper-motion-backpropagated WCS recalibration ($\sim 1''$ RMS) and automated multi-exposure QC (catching 5 historic Max Wolf double/triple-exposure asteroid-hunting plates), we obtain **50 matched simultaneous shadow/sunlit twin pairs (200 plates, 1920–1933, mean $|\Delta\mathrm{yr}| = 0.25\text{ yr}$, median Gaia $B_P\ m_{50} = 15.75$ vs. $15.75$)** plus **7 matched 1945–1957 nuclear-window twin pairs (28 plates, $m_{50} = 16.25\text{–}16.75$, low statistical power)**.
   - **Hardware Rejection of Film Flaws:** Across all 228 clean plates, twin-tube coincidence eliminated **99.7% of 13,132 single-plate non-Gaia dots** down to just **35** raw strict twin matches ($12$ in-shadow vs. $15$ sunlit, $p_{\mathrm{def}} = 0.431$, binary pair presence **$9$ vs. $9$**; nuclear windows $2$ vs. $6$, $p_{\mathrm{exc}} = 1.000$), consistent with our 4-way shifted-plate random background ($22.2$ expected by chance). Note an $11.6\%$ Gaia twin-star imbalance in the cross-field shadow arm ($2{,}787$ vs. $3{,}153$, $\mathrm{RR} = 0.884$, $p = 0.062$).
   - **Post-Hoc Filter Retention Proxy & Rate-Estimate Caveats:** Cross-matching all 35 Tier A twin candidates against IMCCE SkyBoT, SIMBAD, and Pan-STARRS DR2 confirmed **22** persistent astronomical stars/galaxies missing from Gaia ($0.27''\text{–}1.4''$). Applying the post-hoc PSF/lock/SNR cut ($\mathrm{FWHM} \ge 0.60\,\mathrm{FWHM}_{\mathrm{med}}$, $\le 2.5''$, SNR ratio $\le 2.5\times$) leaves **0** unexplained matches (one sunlit match, `B4447a_B4448b`, misses at $2.55''$) while retaining only **$6/22$ ($27.3\%$)** of verified persistent Pan-STARRS stars. Dividing the raw `v1.0.2` bound ($\le 0.148\text{ glints deg}^{-2}\text{ hr}^{-1}$) by this persistent-source retention proxy yields an **illustrative proxy-adjusted rate estimate of $\le 0.54\text{ glints deg}^{-2}\text{ hr}^{-1}$**; this shows how strongly the post-hoc cut attenuates real persistent sources, **not** a calibrated brief-glint completeness limit (which requires unarchived raw extractions, brief-glint injection/recovery, and common unmasked sky area).

Taken together, the independent Harvard and Heidelberg archives show no bright ($m \lesssim 16.0\text{–}17.7$), predominantly blue pre-Sputnik Earth's-shadow deficit and demonstrate how single-plate emulsion defects dominate historical transient catalogs, while our exploratory reanalysis of the full 107,875-object Palomar catalog shows no clear evidence of a shadow deficit or nuclear-window excess once plate/night clustering and observing covariates are modeled. Because Harvard and Heidelberg are predominantly blue-sensitive and $2\text{–}4\text{ mag}$ shallower than POSS-I red plates ($R \approx 20$), a strictly faint ($R = 18\text{–}20$) or red-only population—and modest effects within our confidence intervals—remain open for deeper independent archives.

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
For every exposure, we compute the 3D topocentric intersection of the observatory's line-of-sight ray $\mathbf{r}_{\mathrm{obs}}(t) + s\hat{\mathbf{u}}$ with the geosynchronous shell ($r_{\mathrm{GEO}} = 42{,}164\text{ km}$):
- **Harvard DASCH (`scripts/01_survey_54_patches.py`):** Conical umbra evaluated at 5 evenly spaced epochs across $[t_{\mathrm{start}}, t_{\mathrm{end}}]$, with `SUNLIT` requiring anti-solar separation $> 25^\circ$ (matching [`docs/PROTOCOL.md`](../docs/PROTOCOL.md)). Observatories modeled: Boyden Station, South Africa ($\phi = -29.039^\circ, \lambda = +26.405^\circ$) and Oak Ridge / Cambridge, MA ($\phi = +42.505^\circ, \lambda = -71.558^\circ$).
- **Heidelberg HDAP (`scripts/hdap/01_survey_hdap.py`):** Cylindrical umbra ($R_\oplus = 6{,}371\text{ km}$) evaluated at 3 epochs $[t_{\mathrm{start}}, t_{\mathrm{mid}}, t_{\mathrm{end}}]$ with `SUNLIT` requiring anti-solar separation $> 20^\circ$ from Landessternwarte Heidelberg-Königstuhl, MPC 024 ($\phi = +49.399^\circ, \lambda = +8.721^\circ$).
- **Palomar POSS-I (`scripts/palomar/02_audit_palomar_setR.py`, `04_reanalyze_vasco_full_catalog.py`):** Cylindrical umbra ($R_\oplus = 6{,}371\text{ km}$, with conical-umbra sensitivity explicitly reported) integrated across 9 epochs over calibrated exposure durations in the full-catalog v2 reanalysis from Palomar Observatory, MPC 675 ($\phi = +33.356^\circ, \lambda = -116.865^\circ$).

---

### 2.2 Archive 1: Harvard DASCH DR7 Pipeline (858 Clean Matched Exposures)
Initial core geometry and detection tiers were frozen in [`docs/PROTOCOL.md`](../docs/PROTOCOL.md) (24 patches, $K = 2$, $m_{\lim} \ge 13.0$); following an 18-patch pilot that exposed emulsion-batch clustering, the survey was hardened to:
- **Survey Grid:** 54 high-Galactic-latitude ($|b| \ge 18^\circ$) Ecliptic patches spaced every $5^\circ$ ($20' \times 20'$ each, $0.1111\text{ deg}^2$), drawing from **21,096 clean pre-Sputnik** (1935–1956) and **6,783 post-1965** (1970–1989) DASCH DR7 exposures.
- **Strict 1:1 Pairing (Unique Nights):** Greedy minimum-cost matching within the exact same `(patch, telescope series)`, at most 1 exposure per calendar night per arm, $|\Delta\mathrm{yr}| \le 3.0\text{ yr}$, $|\Delta m_{\lim}| \le 0.5\text{ mag}$ (no hard airmass filter is enforced in `scripts/01_survey_54_patches.py`; `scripts/audit_dasch_v2.py` confirms 9/241 Arm 1, 2/148 Arm 2, and 4/40 Arm 3 pairs have $|\Delta\mathrm{airmass}| > 0.35$, and excluding them leaves all conclusions unchanged):
  - **Arm 1 (Pre-Sputnik 3D Shadow, 1935–1953):** 241 clean pairs (482 exposures, $m_{\lim} = 15.0\text{–}18.2$, median $15.72$, mean $\Delta m_{\lim} = -0.006\text{ mag}$, mean $|\Delta\mathrm{yr}| = 0.62\text{ yr}$), plus deep subsets **Arm 1B** ($m_{\lim} \ge 16.0$, $N = 86$) and **Arm 1C** ($m_{\lim} \ge 16.5$ up to $18.2$, $N = 56$).
  - **Arm 2 (Post-1965 Damon Patrol Control, 1970–1989):** 148 clean pairs (296 exposures, shallow $m_{\lim} = 14.0\text{–}15.65$, median $14.53$).
  - **Arm 3 (1945–1956 Sunlit Atmospheric Nuclear-Test Windows, $\pm 1\text{ d}$):** 40 clean pairs (80 exposures, $|\Delta\mathrm{yr}| \le 2.5\text{ yr}$, matched against quiet sunlit plates $> 7\text{ d}$ from any detonation across 158 US/USSR/UK 1945–1957 atmospheric tests).
- **Automated QC & Detection Tiers:** Using exact `daschlab` bitmasks (`SUSPECTED_DEFECT = 1<<25`, `MULT_EXP_UNMATCHED = 1<<8`, `UNCERTAIN_DATE = 1<<9`, etc.), an **automated double-exposure vector-shift detector** (which caught and rejected unlogged double-exposure plate `mf22035`, `54/75` unmatched objects shifted by `(+10.9, -1.9) px`), and an outlier pair-drop filter (`T2_starlike > 10` on either plate in `scripts/03_hardened_analysis.py:295`, not in `docs/PROTOCOL.md`; exact share of dropped pairs cannot be re-audited without raw `cache/platephot`), we evaluate unmatched tiers from **Tier 0** (all unmatched) through **Tier 2 [PRIMARY]** (bright $\ge 0.5\text{ mag}$ above local limit, round $e \le 0.35$, stellar FWHM $0.50\text{–}2.00\times\mathrm{FWHM}_{\mathrm{med}}$, matching `docs/PROTOCOL.md`), **Tier 2 Binary** ($\ge 1$ per plate), **Tier 2c** (`bit25 = 0`), **Tier 2b** ($\ge 1\text{ mag}$, $e \le 0.25$), and **Forensic Faint `bit25` Sharp-Round specks**.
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

Across every Harvard shadow arm, depth cut, and declination split (equatorial $|\delta| \le 10^\circ$ binary presence $6/69$ vs. $9/69$, $p = 0.30$; off-equator $87$ vs. $86$), **no bright blue-band Earth's-shadow deficit is observed**, and the nuclear-window arm shows no excess though its wide Tier 2 CI ($[0.50, 8.00]$) is underpowered to exclude a $1.5\text{–}4\times$ effect on its own (**Figure 2**). The 95% one-sided upper bound on pre-Sputnik sunlit transient excess at $m \lesssim 16.5$ is **$\le 1.22\text{ glints deg}^{-2}\text{ hr}^{-1}$** (maximum plausible deficit $\le 36.4\%$, inconsistent with a $65\%$ POSS-I-amplitude deficit in this bright blue range). As expected physically, shallow post-1965 Damon patrol plates ($1.6''$ aperture, $m_{\lim} \approx 14.5$, tracked $35\text{ m}$ exposures where sub-second glints suffer $\sim 9\text{ mag}$ fluence dilution) are too shallow to detect typical GEO satellite glints.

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
1. **99.7% Hardware Rejection of Film Flaws:** Across all 228 clean plates, single plates carried **13,132** non-Gaia star-like defects (`11,917` shadow arm + `1,215` nuclear arm). Simultaneous twin-tube coincidence cut this immediately to **35** strict Tier A matches (`12` shadow, `15` sunlit, `2` in-nuclear, `6` quiet-nuclear)—showing no shadow drop (`p = 0.431`, binary `9 vs 9`) or nuclear excess (`p = 1.000`, low power at `N = 7` pairs).
2. **Real Sky Objects Confirmed, Zero Unexplained Flashes:** External cross-matching against **Pan-STARRS DR2** and **SIMBAD** showed that **22 of the 35** Tier A matches (`8` shadow, `7` sunlit, `2` in-nuclear, `5` quiet-nuclear) are genuine persistent astronomical stars, binaries, or galaxies missing from `gaia.dr3lite`, locked across Plate A and Plate B to **$0.27''\text{–}1.4''$** (e.g., `B4475a/b`, $m = 12.3$, $\Delta = 0.27''$; `B7662a/b` & `B7622a/b` repeated across two nights, $\Delta = 0.29''\text{–}0.96''$; **Figure 4A**).
3. **Visual Stamp Audit & Post-Hoc Filter Efficiency (`scripts/hdap/07_audit_hdap_v2.py`):** All 13 loose non-Pan-STARRS matches (`4` shadow, `8` sunlit, `1` quiet-nuclear) sit inside the empirical shifted-plate random background (`8.2` shadow, `12.2` sunlit, `1.8` quiet-nuclear)—with `4` of the `8` sunlit matches coming from a single defect-dense Orion pair (`B4447a/b`, `886` single-plate flaws, expected random overlap `5.25`) and the sole nuclear-arm match (`B7636a/b`) revealed by visual stamp inspection to be a corrupted binary scan patch on Plate B. Applying the post-hoc cut ($\mathrm{FWHM} \ge 0.60\,\mathrm{FWHM}_{\mathrm{med}}$ on both tubes, $\le 2.5''$, SNR ratio $\le 2.5\times$) leaves **`0`** unexplained matches (one sunlit candidate, `B4447a_B4448b`, misses at $2.55''$), **but also rejects $16/22$ ($72.7\%$) of verified persistent Pan-STARRS stars**, retaining only $6/22$ ($27.3\%$).
4. **Proxy-Adjusted Rate Estimate & Limits of the Post-Hoc Bound:** Preserving the raw `v1.0.2` efficiency-uncorrected bound ($\le 0.148\text{ glints deg}^{-2}\text{ hr}^{-1}$ across $20.29\text{ deg}^2\cdot\mathrm{hr}$) for baseline comparison, dividing by the $6/22$ ($27.3\%$) persistent Pan-STARRS star retention yields an **illustrative proxy-adjusted rate estimate of $\le 0.541\text{ glints deg}^{-2}\text{ hr}^{-1}$**. What this estimate **does** show is that the uncalibrated `v1.0.2` bound was overstated by at least $\sim 3.7\times$ due to the post-hoc cut's loss on real persistent sources. What it **does not** represent is a measured brief-glint completeness bound: persistent-source retention is only a proxy and does not measure recovery of brief sub-second glints, 2.6-hr exposure dilution ($\sim 1.4\text{ mag}$ relative to 45-min POSS-I plates), or exact unmasked common sky area, which cannot be re-derived without unarchived `cache/hdap/extracted` files (though our audit of all 138 planned pairs in `data/hdap/hdap_twin_plan.json` confirms median shutter overlap $99.9\%$, $|\Delta t_{\mathrm{start}}| = 0.2\text{ min}$, and `0` zero-overlap pairs once 7 midnight-rollover GAVO timestamps are parsed correctly). Also note that the HDAP shadow arm covers `1920–1933` (testing a century-scale rather than strictly 1950s population), has an $11.6\%$ Gaia twin-star imbalance ($p = 0.062$), and its nuclear arm ($N = 7$ pairs) is severely underpowered.

![Figure 4: v1.0.2 Baseline Heidelberg Simultaneous Twin-Tube Figure (see Section 3.2 for v2 proxy-adjusted bound caveats)](../figures/fig4_heidelberg_twins.png)

---

### 3.3 Palomar POSS-I: Full-Catalog v2 Reanalysis (`VASCO-ML v2.0.0`) & Audited `Set R` Side Audit

In `v1.0.2`, we audited Palomar POSS-I using STScI's official plate log (`possi_e_plates.csv`, 937 POSS-I `E` plates) and VASCO's publicly vetted vanishing-star subset **`Set R`** ($N = 5{,}399$). Because `Set R` was constructed for vanishing-star research, overlaps only $\sim 1/3$ of the $\sim 107{,}875$-object transient catalog, and leaves **93 of 645 northern POSS-I `E` plates empty** (concentrated at $\mathrm{RA}\ 210^\circ\text{–}300^\circ$, biasing all-plate shadow expectations low by $+16.8\%$), it is **not a direct replication** of the published 107,875-object Palomar papers (Villarroel et al., 2025; Bruehl & Villarroel, 2025; Doherty, 2026).

With the public release of **`VASCO-ML v2.0.0`** (`dca-doherty/VASCO-ML`, commit `da491087`, $N = 107{,}875$ candidates with plate IDs, corrected start times, ML scores, and `114,300` plate-aware controls across 635 plates) and asteroid-calibrated plate midpoints, exposure durations, completeness, FWHM, and U.S. shot timestamps (**`donalhill/poss-transients`**, commit `8f2fde1f`), we perform an **exploratory full-catalog reanalysis** (`scripts/palomar/04_reanalyze_vasco_full_catalog.py`, archived in `data/palomar/palomar_v2_full_catalog_results.json`) alongside the corrected `Set R` audit (`scripts/palomar/02_audit_palomar_setR.py`, `data/palomar/palomar_setR_audit_v2.json`).

**Table 3A. Full-Catalog Palomar POSS-I v2 Exploratory Reanalysis (`VASCO-ML v2.0.0`, $N = 107{,}875$, 635 Plates)**

| Analysis & Estimand | Support / Denominator | Raw / Obs. vs. Exp. | Ratio / Adj. $\mathrm{IRR}$ | 95% Cluster CI | Sensitivity / Notes |
|---|---|---:|---:|---:|---|
| **Shadow — Geocentric Corrected Start (`NEW_UT`) — Pooled** | 635 plates (7 nights) | 441.0 / 644.6 | **0.684** | [0.34, 1.87] | Night-bootstrap CI |
| **Shadow — Geocentric Corrected Start (`NEW_UT`) — Within-Plate** | 6 partly sh. plates (6 nights) | 276.0 / 227.9 | **1.211** | [0.78, 2.26] | Omit `XE415`: `1.163` |
| **Shadow — Topocentric Integrated (Cyl.) — Pooled** | 635 plates (7 nights) | 407.9 / 652.9 | **0.625** | [0.18, 1.36] | Omit `XE415`: `0.440`; `XE422`: `0.592`; Conical: `0.606` `[0.15, 1.25]` |
| **Shadow — Topocentric Integrated (Cyl.) — Within-Plate** | 5 partly sh. plates (5 nights) | 264.8 / 301.5 | **0.878** | [0.73, 10.63] | Excludes 100%-sh. `XE422`; Omit `XE415`: **`1.519`** |
| **Shadow — Tangent-Plane Density-Matched (Within-Plate)** | 5 partly sh. plates (5 nights) | 264.8 / 296.0 | **0.895** | [0.75, 11.07] | Omit `XE415`: `1.472`; Placebo-shadow CV median: **`0.897`** (IQR `[0.73, 1.10]`) |
| **Shadow — ML-Weighted (Topocentric Integrated)** | Pooled / Within-Plate | 140.8 / 241.3 \| 92.9 / 113.4 | **0.584 / 0.819** | `[0.16, 1.33]` \| `[0.71, 8.35]` | Within-plate omit `XE415`: `1.450` |
| **Shadow — Top-Decile ML (`prob >= 0.780`, $N = 10{,}788$)** | Pooled (7 n.) / Within-Plate (5 n.) | 29.0 / 65.3 \| 17.0 / 23.1 | **0.444 / 0.736** | `[0.035, 1.12]` \| `[0.70, 30.0]` | Pooled omit `XE415`: `0.241`; matched dominated by `XE415` |
| **Nuclear — U.S. Post-Test `[0, +1, +2]` UTC (Hill dates)** | 633 surveyed plates (60 in-win, 29 n.) | Raw `1.178×` | **1.010** | [0.75, 1.36] | $p = 0.947$, placebo $p = 0.345$; No-year: `1.090` ($p=0.37$); Sunlit: `1.012` |
| **Nuclear — U.S. Symmetric `[-1, 0, +1]` UTC** | 633 surveyed plates (42 in-win, 21 n.) | Raw `1.201×` | **1.100** | [0.89, 1.37] | $p = 0.390$, placebo $p = 0.138$; No-year: `1.076`; Sunlit: `1.103` |
| **Nuclear — U.S. Symmetric `[-1, 0, +1]` Local Palomar Date** | 633 surveyed plates (55 in-win, 28 n.) | Raw `1.072×` | **1.031** | [0.82, 1.30] | $p = 0.799$, placebo $p = 0.345$; No-year: `1.081`; Sunlit: `1.034` |
| **Nuclear — Worldwide Symmetric `[-1, 0, +1]` UTC** | 633 surveyed plates (79 in-win, 36 n.) | Raw `0.989×` | **0.889** | [0.73, 1.09] | $p = 0.248$, placebo $p = 0.586$; No-year: `0.929`; Sunlit: `0.889` |

**Table 3B. Audited `Set R` Side Audit & `v1.0.2` Baseline Preservation (Sample-Specific Audit, Not a Full-Catalog Replication)**

| Audit Test (`Set R`, $N = 5{,}398$ matched, 1949–1957) | `v1.0.2` Baseline (`--legacy-v1-clock`) | `v2` Corrected (`decimal_hour` / calibrated) | Interpretation |
|---|---:|---:|---|
| **A1. Naive 2,718-day Calendar Test (`Set R`, $\ge 1$ dot)** | $\mathrm{RR} = 1.492$ ($p = 0.0066$) | $\mathrm{RR} = 1.492$ ($p = 0.0066$) | Invalid denominator (~2,406 unobserved nights coded as 0) |
| **A2. Pure Northern Observing Schedule (0 transients)** | $\mathrm{RR} = 1.400$ ($p = 0.0198$, STScI dates) | **$\mathrm{RR} = 1.191$ ($p = 0.259$, Hill calibrated dates)** | Date calibration weakens pure-schedule RR (All-Dec: `1.262 -> 1.191`) |
| **A4. `Set R` Per-Plate Rate (643 northern plates)** | $\mathrm{IRR} = 0.880$ ($p = 0.824$) | $\mathrm{IRR} = 0.880$ ($p = 0.824$) | Null within `Set R` (see Table 3A for full 107k catalog) |
| **B1. `Set R` 3D Shadow (All 645 / Populated 552 / Omit `08L9`)** | 10 pl., 64 vs. 35.8 ($\mathrm{RR} = 1.790$, $p = 0.931$) | 9 pl., 63 vs. 32.0 / 37.4 (**Omit `08L9`: `1.063`**) | `+79%` headline withdrawn (single-plate `08L9` + spatial hole + clock bug) |

Four concrete conclusions emerge from the combined Palomar v2 analysis:
1. **Audited Timestamp Fix & Withdrawal of the `Set R` `+79%` Headline:** Direct inspection of `data/palomar/possi_e_plates.csv` confirms `360/937` POSS-I `E` `UTobservation` strings encode hundredths of an hour (`cc >= 60`, e.g., `08L9 = 1953-01-09T06:67:00` = `06:40:12 UTC`, not `07:07`). Fixing this bug in `scripts/palomar/02_audit_palomar_setR.py`, adjusting for `Set R`'s 93 empty plates ($+16.8\%$ shift), and checking leave-one-out sensitivity shows that omitting single burst plate `08L9` collapses `Set R` to $\mathrm{RR} = 1.063$ ($25$ vs. $23.5$). We retain `Set R`'s verified photographic-defect diagnostics ($12.5\times$ Poisson plate variance; $1.43\times$ outer-to-inner radial gradient; Jan 9–10, 1953 burst pair `08L9`/`08BW`) while withdrawing the `+79%` shadow-reversal headline.
2. **Full-Catalog Shadow — Pooled vs. Within-Plate Estimands:** Across the full 107,875-object catalog, the **pooled** topocentric exposure-integrated ratio remains below 1 ($0.625\times$), but because only **7 nights** carry shadow support, cluster-aware night-bootstrap uncertainty is wide ($[0.18, 1.36]$). The **within-plate** estimand ($0.878\times$, $0.895\times$ with tangent-plane density matching; $1.47\text{–}1.52\times$ omitting `XE415`) matches our placebo-shadow cross-validation median on unshadowed plates ($0.897\times$), though it excludes 100%-shadowed `XE422` and cannot test a uniform whole-plate deficit. Top-decile ML candidates show a steeper pooled point estimate ($0.444\times$, $[0.035, 1.12]$) and matched estimate ($0.736\times$, dominated by `XE415`), which we disclose transparently while noting that ML probabilities are classifier weights rather than physical ground truth and percentile bootstraps on 5–7 clusters are approximate. Overall, the full catalog provides **no clear evidence** of a shadow deficit—not proof of zero effect.
3. **Full-Catalog Nuclear Timing — No Clear Excess on Surveyed Plates:** While calibrated plate dates weaken the standalone pure-schedule ratio (`1.400 -> 1.191`), modeling the full 107,875-object catalog strictly on the **633 surveyed plates** with exposure offsets and observing covariates yields adjusted IRRs of **$0.89\text{–}1.10\times$** across all four date/window conventions, both with and without year dummies, and when restricted strictly to sunlit plates (`1.012×` post-test, `1.103×` symmetric). These intervals are incompatible with a $3.5\text{–}4.0\times$ sunlit excess while not excluding modest ($\sim 15\text{–}35\%$) effects.
4. **Red vs. Blue Visual Verification:** Direct STScI DSS FITS cutouts (**Figure 5C**, preserved from `v1.0.2`) confirm that `Set R` objects on shadowed `08L9` and on sunlit plates exhibit identical sharp, Red-only point-like morphologies absent from near-simultaneous POSS-I Blue (`O`) plates.

![Figure 5: v1.0.2 Baseline Palomar POSS-I Set R & STScI Schedule Figure (see Tables 3A–3B for corrected v2 numbers)](../figures/fig5_palomar_audit.png)

---

## 4. Discussion: Plate Differences Between Palomar, Harvard & Heidelberg — and Honest Scope Limits

Evaluating why POSS-I produced apparent signals that fail to appear across 1,086 Harvard and Heidelberg glass plates hinges on four concrete physical and photographic differences:

1. **Photometric Depth ($m \sim 15.0\text{–}18.2$ vs. POSS-I $R \approx 20.0$) — Primary Open Window:** Palomar's 48-inch Schmidt reached $R \approx 19.5\text{–}20.0$, roughly $2\text{–}4\text{ mag}$ ($6\times\text{–}40\times$ in flux) fainter than Harvard DASCH ($m_{\lim} = 15.0\text{–}18.2$, median $15.72$) and Heidelberg Bruce ($B_P\ m_{50} = 15.75\text{–}16.75$, detections to $\sim 17.5$). Because most cataloged VASCO POSS-I transients concentrate near $R \approx 17\text{–}20$ (though prominent multi-transient groups such as July 1952 lie near $m \approx 16$), our two independent archives **constrain against large bright ($m \lesssim 16.0\text{–}17.7$) predominantly blue pre-Sputnik shadow deficits** (while their nuclear arms remain low-power on their own), leaving a strictly faint ($R = 18\text{–}20$) or red-only population logically unexcluded.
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
# Archive 3: Palomar POSS-I Set R audit (corrected decimal-hour clock; add --legacy-v1-clock for v1.0.2 baseline)
python3 scripts/palomar/02_audit_palomar_setR.py --write-json data/palomar/palomar_setR_audit_v2.json

# Archive 3 (v2): Full-catalog exploratory reanalysis (requires numpy, pandas, scipy, statsmodels + public checkouts)
python3 scripts/palomar/04_reanalyze_vasco_full_catalog.py --vasco-dir /path/to/VASCO-ML --hill-dir /path/to/poss-transients

# Audited v2 HDAP & DASCH verification checks + regression tests
python3 scripts/hdap/07_audit_hdap_v2.py
python3 scripts/audit_dasch_v2.py
pytest -v tests/test_v2_audit.py
```

**Verification Limits:** Raw `cache/platephot` (DASCH) and `cache/hdap/extracted` (HDAP) are not archived in this repository, so DASCH/HDAP v2 audits verify the archived summary/candidate/exposure tables rather than re-running raw pixel extraction. The Zenodo PDF (`10.5281/zenodo.25451744`) was not fetched during this revision due to automated-traffic `403` blocks.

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
