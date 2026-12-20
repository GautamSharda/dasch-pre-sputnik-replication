# Pre-Registered Protocol: Independent Harvard DASCH DR7 Earth's-Shadow Transient Test

**Date Locked:** 2026-12-19 (Prior to downloading `platephot` transient detections)
**Archive:** Digital Access to a Sky Century @ Harvard (DASCH DR7, `api.starglass.cfa.harvard.edu/public/`) — 100% independent of Palomar POSS-I (series `"poss"` explicitly excluded).

## 1. Sky Patch Selection (Fixed *a priori*)
- 24 sky patches spaced every $15^\circ$ in ecliptic longitude ($\lambda = 0^\circ, 15^\circ, \dots, 345^\circ$).
- Ecliptic latitude $\beta = 0^\circ$ by default; for patches falling inside the Galactic plane ($|b| < 20^\circ$), shift $\beta$ to $\pm 22^\circ$? No — Earth's GEO shadow stays within $\pm 8.5^\circ$ of the ecliptic! Therefore, we simply **exclude patches with $|b| < 18^\circ$** from the primary high-latitude sample and keep all remaining ecliptic patches strictly at $\beta = 0^\circ$ (maximizing clean Earth-shadow intersections while avoiding crowded Galactic plane confusion).

## 2. Exposure Eligibility Criteria (Fixed *a priori*)
- **Pre-Sputnik Primary Sample:** `1935-01-01T00:00:00Z` to `1957-10-04T19:00:00Z` (strictly predating Sputnik 1 launch on 1957-10-04 19:28:34 UTC).
- **Post-GEO Positive Control Sample:** `1966-01-01T00:00:00Z` to `1990-01-01T00:00:00Z` (after operational GEO satellites Syncom 2/3 & Intelsat I).
- **Plate Quality Filters:**
  - Exclude `"poss"` (Palomar) and coarse meteor-camera series (`ad`, `ai`, `al`, `bi`, `darnor`, `darsou`, `fa`, `ka`, `kb`, `ke`, `kf`, `kg`, `kge`, `kh`, `meteor`, `pz`) in Primary Sample (narrow + patrol astrographs only: plate scale $< 900''$/mm).
  - Require solved ATLAS WCS (`resultIdAtlas != ''`, `solnum == 0`, `nSolutionsAtlas == 1`, `expnum == 0`).
  - Require `edgedist >= 1.5` deg (away from plate edge), `limMagAtlas >= 13.0`, valid `expdate`, and `exptime` between `5` and `240` minutes.

## 3. Earth's Shadow Classification
- Solar equatorial position $(\alpha_\odot, \delta_\odot)$ computed via Meeus astronomical algorithms (validated to $<0.01^\circ$) across the full exposure interval $[t_{\text{start}}, t_{\text{end}}]$ (5 time steps).
- **Primary Classification (Geocentric GEO Umbra, matching Villarroel et al. 2025 & Doherty 2026):**
  - Anti-solar point: $(\alpha_\odot + 180^\circ, -\delta_\odot)$, umbral half-angle $\theta_u = \arcsin((R_\oplus(1 - r_{\text{GEO}}/L_u))/r_{\text{GEO}}) = 8.50^\circ$ at $r_{\text{GEO}} = 42{,}164\text{ km}$.
  - **IN_SHADOW:** Patch center within $\theta < 8.0^\circ$ of anti-solar point across the *entire* exposure (guaranteeing the full 10-arcmin radius extract lies inside the $8.50^\circ$ umbra!).
  - **SUNLIT:** Patch center at $\theta > 25.0^\circ$ from anti-solar point across the *entire* exposure.
- **Secondary Verification:** Exact 3D topocentric ray–umbra cone intersection accounting for observatory geodetic latitude/longitude (Oak Ridge/Cambridge MA vs. Boyden South Africa vs. Arequipa Peru).

## 4. Matched Within-Stratum Sampling
- Group eligible exposures by `(patch_id, series)`.
- Keep strata containing at least 1 `IN_SHADOW` and at least 1 `SUNLIT` exposure.
- Pair every `IN_SHADOW` exposure with up to $K = 2$ `SUNLIT` control exposures from the **exact same `(patch_id, series)`** minimizing $|\Delta \text{limMagAtlas}| + 0.5|\ln(\text{exptime}_1/\text{exptime}_2)|$ (sampling without replacement so each sunlit exposure is unique).

## 5. Detection Quality Tiers (Fixed *a priori*)
All detections exclude `AFlags` bits: `BAD_PLATE_QUALITY` (`1<<7`), `MULT_EXP_UNMATCHED` (`1<<8`), `UNCERTAIN_DATE` (`1<<9`), `RADIAL_BIN_9` (`1<<14`), `PICKERING_WEDGE` (`1<<24`), and `BFlags.LARGE_JD_UNCERT` (`1<<29`).
- **Tier 0 (All Unmatched):** `ref_number == ''` (unmatched to ATLAS-refcat2).
- **Tier 1 (Non-Defect Unmatched):** Tier 0 AND composite object type `(aflags >> 16) & 7 != 5` (not flagged as defect) AND `reject_flag == 0`.
- **Tier 2 (Primary Test — Bright, Round, PSF-Matched Star-Like Transients):** Tier 1 AND `magcal_magdep <= limiting_mag_local - 0.5` AND `ellipticity <= 0.35` AND `fwhm_pix` within $[0.5\times, 2.0\times]$ the median `fwhm_pix` of matched ATLAS stars on that same exposure.
- **Tier 2b (Ultra-Strict — No `SUSPECTED_DEFECT` Bit OR Brightest $\ge 1.0$ mag above limit):** Sensitivity check on `magcal_magdep <= limiting_mag_local - 1.0` AND `ellipticity <= 0.25`, plus breakdown by `SUSPECTED_DEFECT` (`1<<25`).
- **Tier C (Negative Control — Matched Known Stars):** `ref_number != ''` AND `magcal_magdep <= limiting_mag_local - 0.5`. Must show **no shadow deficit** (Ratio $\approx 1.00$).

## 6. Primary Statistical Test
- Compute both **Pooled Rate Ratio** ($\text{RR} = \bar{r}_{\text{shadow}} / \bar{r}_{\text{sunlit}}$) and **Within-Stratum Mantel-Haenszel / Stratified Rate Ratio** (controlling for `(patch_id, series)` baseline rates) and **Ratio Normalized by Matched Known Stars** ($n_{\text{unmatched}} / n_{\text{matched}}$ per exposure).
- **Null Distribution:** 10,000-iteration **within-stratum exact permutation test** (randomly permuting `IN_SHADOW` vs `SUNLIT` labels strictly *within* each `(patch_id, series)` stratum, preserving exact stratum sizes and plate-to-plate overdispersion).
- **Decision Criterion:** Pre-registered one-sided deficit $p < 0.005$ (and matched-star control null $p > 0.05$) on Tier 2 pre-Sputnik transients constitutes a clean independent replication of the Earth's-shadow deficit.
