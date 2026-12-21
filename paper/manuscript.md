# A Three-Archive Pre-Sputnik Audit of the Earth's-Shadow Transient Deficit and Nuclear-Test Correlation Across Palomar (POSS-I), Harvard (DASCH DR7), and Heidelberg Simultaneous Twin-Tube (HDAP) Glass Plates

**Authors:** Gautam Sharda (`me@gautamsharda.com`) & Neon (Antigravity)  
**Zenodo Preprint DOI:** `10.5281/zenodo.25451744` (`https://doi.org/10.5281/zenodo.25451744`)  

> **Independent v2 proposal by Devin, pending author review.** The byline and DOI identify the original preprint. The [v1.0.2 snapshot](https://github.com/GautamSharda/dasch-pre-sputnik-replication/tree/7d8fc03f68e3ee4db6d73f7892426b7f286edf36) preserves the historical baseline.

## Abstract

We examine the association of candidate optical transients on Palomar red plates with nuclear-test dates and with the projected shadow of Earth. Reconstructing 2,718 historical dates gives a ratio of 1.447 for a candidate-positive day inside versus outside the published test windows. The probability of recording an eligible plate has ratio 1.430. Conditional on observing, the ratio is 1.012. Correcting the dates reduces the schedule ratio to 1.173. Across 633 represented plates, adjustment for exposure, pointing, year, season and image properties gives a count ratio of 1.009 (95% interval 0.748–1.360) for the US test date and following two UTC dates. Results vary with window and model.

For 107,875 candidates and 63,500 controls, the exposure-integrated shadow count is 0.580 times its pooled expectation (0.127–1.166). Two plates account for 90% of the shortfall. On six plates with appreciable control coverage on both sides of the shadow, the within-plate ratio is 0.817 (0.701–1.656). A different sample selected for disappearing sources gives a pooled excess dominated by one plate. In the Harvard archive 241 matched pairs give 93 versus 100 bright candidates. Across 57 matched Heidelberg comparisons, zero unexplained strict twin coincidences survive additional cuts. Detection efficiencies for short red flashes remain unknown. The evidence leaves the physical interpretation of the Palomar detections open.

## 1. Questions and scope

A date can lack transient candidates because the survey took no eligible plate. A plate can have few candidates because the search was less sensitive in that field. Both mechanisms affect proposed tests of transient populations. The first concerns the reported excess near nuclear-test dates. The second concerns a proposed deficit where Earth would block sunlight from reaching a reflector near geosynchronous distance. [Bruehl & Villarroel (2025), Table 1](https://www.nature.com/articles/s41598-025-21620-3) · [Villarroel et al. (2025), §8](https://doi.org/10.1088/1538-3873/ae0afe)

We reproduce the historical Palomar calendar counts, the Set R audit and selected score-based diagnostics. We then change the time source, denominator and controls explicitly. These are exploratory reanalyses. The published shadow simulation, including its quoted significance, has not been reproduced here. The Harvard and Heidelberg experiments test related predictions with different instruments, passbands and selection functions. We recount the released records without rerunning image extraction or external identifications.

## 2. Palomar data and methods

### 2.1 Catalogue choice and plate identity

The disappearing-source search that produced Set R applied extensive counterpart rejection. Only 1,874 of its 5,399 positions have a neighbour within 1 arcsecond in the 107,875-candidate VASCO-ML v2.0.0 release. The matched neighbours are distinct. The fractions within 18° of the Galactic plane are 2,081/5,399 (38.5%) and 15,928/107,875 (14.8%). These differences motivate using Set R to test sensitivity to selection. [Solano et al. (2022)](https://arxiv.org/abs/2206.00907) · [Villarroel et al. (2026)](https://arxiv.org/abs/2602.15171) · [VASCO release](https://github.com/dca-doherty/VASCO-ML/tree/da491087de97de4e024bb6ba4f7dbe850118e64a/data)

The STScI list contains 937 POSS-I E plates. For the historical assignment we approximate the 645 northern fields by 6.7° boxes and assign the closest eligible centre. Of 5,398 assigned positions, 2,255 fit more than one box. One position has no match. Among the 1,874 positional matches to the release, 90 assignments disagree with its plate identifier. The release supplies identities directly and provides 100 random controls on each of 635 fields. On their common footprint Set R contributes 5,388 assignments. [Catalogue audit](../data/v2/summary.json)

### 2.2 Clocks, dates and study populations

The archived POSS-I E log encodes hundredths of an hour. The last field equals or exceeds 60 on 360 rows. Interpreting that field as minutes turns 06:67 on plate 08L9 (XE422) into 07:07 UT. The correct conversion gives 06:40:12 UT, close to the release time of 06:40. Clock correction alone changes no calendar date here. [Timing reconstruction](https://github.com/donalhill/poss-transients/blob/8f2fde1fa7f5f69d32e1e3f348ae59f247ae9d48/dates/plate_times.py) · [VI/25](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=VI/25/nposs)

The release supplies ordinary ISO times for candidates and controls. Its documentation reports time corrections for 592 of 635 plates. Against the STScI log, **476 dates** differ. Of these, 471 move forward one day. Five differ by 62 to 829 days in absolute value. We use the release values as supplied and have not independently resolved those five discrepancies. We treat the release time as the exposure start. For integrated geometry we also use Hill's calibrated exposure midpoints, which agree on calendar date with the release. Durations span 40–70 minutes. [Release notes](https://github.com/dca-doherty/VASCO-ML/blob/da491087de97de4e024bb6ba4f7dbe850118e64a/data/README_v2.0.0.txt) · [Hill (2026)](https://doi.org/10.5281/zenodo.23549537) · [Plate crosswalk](../data/v2/plates.csv)

The nuclear analysis spans 19 November 1949 through 28 April 1957 inclusive. It includes 643 northern log plates. Ten lack catalogue rows. Including them with zero candidates tests a search-completeness assumption. They retain log dates in the corrected schedule. Restricting to 633 represented plates removes uncertainty about those ten yields but selects fields on catalogue presence. For shadow comparisons we show the entire release and a pre-Sputnik restriction. XE115 and XE198, with 13 candidates combined, date to 20 December 1957. They are the only represented plates after the launch.

### 2.3 Statistical units

The calendar-day endpoint records at least one candidate. Its inside/outside risk ratio factors exactly into the ratio for recording an eligible plate and the ratio for finding any candidate given such a plate. This follows because every positive date is an observing date. The plate log alone cannot distinguish weather, scheduling, other programmes or incomplete coverage on dates with no eligible plate. Counts per plate and per exposure minute measure intensity.

For shadow ratios, let a plate have candidate count *n*, summed candidate obscuration *o* and obscured control fraction *f*. The numerator sums *o*. The pooled denominator multiplies the total candidate count by the global obscured control fraction. Equal numbers of controls per plate give fields equal weight in that fraction. This comparison retains whole-plate effects and assumes exchangeable expected yields per unit of control coverage. The within-plate denominator sums *n f* over nonempty plates with 0 < *f* < 1. Its numerator uses the same plates. Conditioning on plate yield removes differences in whole-plate intensity, including any real whole-plate signal. It still requires representative spatial controls.

We use 10,000 block bootstrap draws and report exploratory 95% percentile intervals for finite ratios. Units are calendar months for the calendar and unadjusted count rates, UT dates for shadow contrasts and matched pairs for the independent archives. We recompute denominators in each draw. Tables count undefined draws. Model intervals use year-month clustered covariance. Exact paired sign flips test a shadow deficit or nuclear excess under within-pair exchangeability. Few informative dates, repeated fields and multiple specifications limit inference. No adjustment for multiplicity is applied. [Detailed specifications](../docs/V2.md)

## 3. Nuclear-test windows

### 3.1 Historical reconstruction and date sensitivity

The log-date join recovers every entry of the published daily count series. There are 107,862 candidates on **309 positive dates**. We use that tabulation in place of the 310 dates described in prose. The repository's ±1-day windows span 326 days and the published worldwide indicator spans 347, with 324 days in common.

| Sample, dates and ±1-day calendar | Positive per calendar day | Eligible plate per day | Positive per observing day | Count per plate |
| --- | ---: | ---: | ---: | ---: |
| Set R, log, repository | 1.492 | 1.400 | 1.065 | 0.880 |
| Set R, log, published | 1.528 | 1.430 | 1.068 | 0.917 |
| Full, log, published | 1.447 | 1.430 | 1.012 | 1.072 |
| Set R, corrected, repository | 1.203 | 1.164 | 1.034 | 0.830 |
| Full, corrected, published | 1.200 | 1.173 | 1.023 | 1.069 |

**Table 1.** Each cell is the in-window value divided by the out-of-window value. The full rows include the ten zero-filled log plates. The [calendar table](../data/v2/calendar.csv) supplies both fractions, uncertainty and alternative eligibility rules.

On the original published calendar, 54/54 eligible observing dates inside and 255/258 outside have candidates. Thus the binary endpoint is nearly saturated. Its historical calendar ratio has a month-bootstrap interval of 0.923–2.023, and the schedule ratio has interval 0.910–2.004. With corrected dates the corresponding conditional counts are 46/46 and 262/268. The corrected conditional interval (1.004–1.046) is sensitive to the unverified zeros. With only represented plates every observing day is positive by construction. The full-catalogue per-plate ratio then changes from 1.052 on log dates to 1.049 on corrected dates.

On the repository calendar the all-declination schedule ratio changes from 1.262 to 1.042. That expansion extends beyond the Set R footprint. Set R's historical 812/108 versus 4,572/535 candidates per plate give 0.880 (0.552–1.255). The original one-sided excess permutation gives p = 0.824. A large excess-tail probability provides no evidence for a reduction. Restricting to unique plate boxes gives 0.913 on log dates and 0.884 after correction. [Historical results](../data/palomar/palomar_audit_results.json)

### 3.2 Exposure and adjusted counts

On the 633 represented plates we compare US test dates from a public detonation chronology and the published worldwide indicator. The US day 0–2 window contains 12,591 candidates on 60 plates over 3,030 minutes. The comparison contains 95,271 candidates on 573 plates over 27,015 minutes. The count ratio is 1.262 (0.880–1.554) per plate and 1.178 (0.804–1.479) per minute. The score sum per plate has ratio 1.349 (0.859–1.868). [US times and sources](https://github.com/donalhill/poss-transients/blob/8f2fde1fa7f5f69d32e1e3f348ae59f247ae9d48/data/us_shot_times.csv) · [Rates](../data/v2/rates.csv)

We fit negative-binomial and Poisson log means with log exposure offset. The year-factor specification uses sky position, annual phase, year, completeness and stellar width. A second specification changes the sky terms, adds dust and uses a linear year trend. Three missing stellar widths take the sample median. Models cover 68 observing months. The covariates are proxies for search sensitivity and adjusting for them may remove part of an association of interest.

| Window | Plates in / out | Per minute | Negative binomial, year factors (95% interval) | Poisson, year factors (95% interval) |
| --- | ---: | ---: | ---: | ---: |
| US UTC days 0–2 | 60 / 573 | 1.178 | 1.009 (0.748–1.360) | 1.036 (0.772–1.390) |
| US elapsed 0 to <72 h | 52 / 581 | 1.077 | 0.957 (0.780–1.173) | 0.905 (0.716–1.145) |
| US UTC ±1 day | 42 / 591 | 1.201 | 1.137 (0.918–1.407) | 1.247 (1.003–1.551) |
| US fixed Pacific time, days 0–2 | 55 / 578 | 1.080 | 0.951 (0.758–1.194) | 0.950 (0.765–1.181) |
| US site dates, days 0–2 | 57 / 576 | 1.112 | 0.950 (0.763–1.184) | 0.937 (0.758–1.159) |
| Published worldwide ±1 day | 98 / 535 | 1.014 | 0.931 (0.784–1.105) | 0.980 (0.792–1.213) |

**Table 2.** Membership uses the exposure start. Calendar day 0 can include pre-detonation hours. Switching to elapsed time changes membership for 26 plates. The site-date comparison uses the listed local test date and Palomar civil date. [Adjusted estimates](../data/v2/models.csv)

Only nine months supply exposed plates for the symmetric US comparison. Its year-factor Poisson interval just excludes unity. Omitting March 1955 gives 1.328 (0.976–1.809). The alternative sky and dust Poisson specification gives 1.066 (0.888–1.280) on the full symmetric comparison. Removing each of eight US test periods in turn gives year-factor negative-binomial estimates of 0.889–1.192 for days 0–2 and 1.057–1.203 for ±1 day. The 1955 period alone removes 33 of 60 exposed plates for days 0–2. We find **no clear residual excess across these specifications**. The estimates allow consequential effects in either direction. [Period omissions](../data/v2/campaigns.csv)

### 3.3 Historical score diagnostics

The 370-date filter used in the older ML analysis retains 99,933 candidates on 276 positive log dates. The in-window and comparison groups contain 26 and 344 dates. Weighting by the distributed ZIP scores gives a daily mean ratio of 1.876714 and a one-sided permutation p = 0.02110. After one-to-one coordinate and date matching, substituting the release scores gives 1.841864 and p = 0.02490. This isolates a numerical consequence of score choice. The exact inputs used for earlier saved runs remain unverified. These permutations exchange dates freely and do not preserve campaigns.

The older decile code uses a geocentric 8.50° cone at 08 UT and fixed 0.692% expectation. We recover 22 versus 31 shadow candidates among the top 9,994 using the two respective score sets. The ML paper describes topocentric 8.96° geometry. The numerical agreement with selected diagnostics leaves that methodological difference unresolved. The scores measure resemblance to training labels. Their calibration for physical flashes is unknown. [Historical diagnostics](../data/v2/legacy_ml.csv) · [Decile code](https://github.com/dca-doherty/VASCO-ML/blob/da491087de97de4e024bb6ba4f7dbe850118e64a/MLscripts/shadow_deficit_deciles.py) · [ML paper](https://www.nature.com/articles/s41598-026-66148-2)

## 4. Palomar shadow

### 4.1 Historical Set R comparison

The original cylindrical shadow calculation places 64 of 5,398 assigned objects in shadow at the logged starts, against 35.76 expected from an 11 × 11 grid on each of 645 plates. The pooled ratio is 1.790 (exploratory night-bootstrap interval 0.805–3.290). The original p = 0.931 tests for a deficit. That simulation moves shadow fractions between plates and compares fractional expectations with an observed integer count. It assumes interchangeable plates and omits sampling variation within plates. Its tail probability provides no evidence for an excess. [Historical audit](../data/palomar/palomar_audit_results.json)

Plate 08L9 (XE422) supplies 38 of the 64. Removing its candidates and footprint yields a pooled ratio of 0.955. Correcting the clock alone gives 63/32.02 = 1.967 pooled, 1.026 within plates and 1.063 pooled without 08L9. With calibrated integration and the same grid on the 635 represented fields, Set R gives 56.86/28.44 = 1.999 pooled, 0.958 within and 0.950 pooled without 08L9. A single fully shadowed field thus accounts for much of the pooled excess across timing choices. We also withdraw the historical radial densities. Their denominators used one nominal plate area for counts from many plates. An edge comparison requires usable areas by radius across the survey. [Plate influence](../data/v2/influence.csv)

### 4.2 Common controls and exposure timing

At release starts the historical cylinder places 345 of 63,500 random positions in shadow. Against this fraction, Set R gives a pooled ratio of 1.913 (56/5,388 in shadow) and the full catalogue gives 0.551 (323/107,875). The signs relative to unity differ even with common times and geometry. The published plate-coverage analysis reported 349 shadow candidates and a 7.6σ deficit. The full catalogue recovers the direction of that result. Reproducing the significance would require the original controls and simulation. [Villarroel et al. (2025), §8](https://doi.org/10.1088/1538-3873/ae0afe)

For the revised geometry we follow the line of sight from Palomar to a spherical shell of geocentric radius 42,164 km. At the intersection we estimate the fraction of the solar disc obscured by Earth. We average over the centres of 21 equal time bins across each exposure. A value of 0.5 contributes half a unit to the observed or control sum. This assumes uniform time weighting. The moment of any individual flash and its distance are unknown. The geocentric comparison starts the ray at Earth's centre.

| Population and geometry | Pooled observed / expected | Pooled ratio | Within ratio | Partial plates used |
| --- | ---: | ---: | ---: | ---: |
| Full, geocentric release start | 373.05 / 632.34 | 0.590 | 0.921 | 9 |
| Full, Palomar release start | 284.74 / 529.30 | 0.538 | 0.747 | 4 |
| Full, release midpoint | 331.98 / 583.70 | 0.569 | 0.794 | 6 |
| Full, release end | 438.18 / 656.63 | 0.667 | 0.985 | 8 |
| Full, release integrated | 343.31 / 587.28 | 0.585 | 0.835 | 8 |
| Full, calibrated integrated | 339.01 / 584.05 | 0.580 | 0.828 | 7 |
| Pre-Sputnik only, calibrated integrated | 339.01 / 585.82 | 0.579 | 0.828 | 7 |
| Set R, calibrated integrated | 56.86 / 29.17 | 1.949 | 0.925 | 7 |

**Table 3.** All rows use continuous obscuration and the released random controls. Release midpoint and end use the release start plus half or all of the exposure duration. The pre-Sputnik restriction retains 107,862 candidates and 63,300 controls. The last row uses 5,388 Set R assignments. Restricting these to 3,143 single-box assignments gives 2.365 pooled and 1.093 within. [All contrasts, denominators and intervals](../data/v2/shadow.csv)

Eight nights contribute shadow information to the full calibrated pooled estimate of 0.580 (0.127–1.166, seven undefined draws). Against the global expectation XE472 contributes a shortfall of 141.88 and XE532 another 78.63, together 90% of the net 245.04. They contain only 13 and 12 candidates across their entire fields. Recomputing the pooled ratio gives 0.762 without XE472, 0.668 without XE532 and 0.928 (0.632–2.601) without both. These omissions measure influence. We have no independent criterion for rejecting either field.

### 4.3 Within-plate comparisons and spatial selection

XE422 has all 100 controls in shadow and supplies no internal comparison. Seven partial plates with 1,188 candidates give 217.01/262.12 = 0.828 (0.713–1.773). On XE475 the 100 controls sum to just 0.066 units of obscuration. Requiring the equivalent of at least one control on each side leaves six dates and 715 candidates, with 213.97/261.81 = 0.817 (0.701–1.656). Omitting XE415 from those six leaves a ratio of 1.121 (0.614–2.393).

Holding the six plates and a central 6° × 6° area fixed leaves 703 candidates and summed obscuration 210.97. The 587 cropped random controls give a within-plate ratio of 0.842. A dense uniform grid gives 0.913. Weighting that same grid by the smoothed average density on 562 fields far from the shadow gives 0.948 (0.858–1.786), or 1.053 without XE415. The step from uniform to weighted grid isolates the average spatial adjustment. Individual plate masks and completeness remain unknown.

Weighting by classifier scores on the seven partial fields gives 0.763 (0.692–1.535). The highest score decile has 10,788 candidates and gives a pooled ratio of 0.384 (0.003–0.940). Its within-plate ratio is 0.647 (0.050–2.943) on four nonempty partial plates. Applying the six-field restriction leaves 48 high-score candidates on three plates, with ratio 0.609 (0.022–0.669). The change in interval reflects how little independent information remains. Resampling three dates produces a discrete distribution and cannot establish a precise population effect.

![Nuclear count ratios and pooled and within-plate shadow estimates](../figures/v2/palomar_ratios.png)

**Figure 1.** Ratios on log axes with 95% intervals. Panel A uses raw rates and the negative-binomial year-factor models. Panel B uses calibrated midpoints. Its central comparisons hold plate support and crop fixed. The dashed line marks equal rates or equality with the control expectation.

![DSS red cutouts with their plate identifiers and modeled mean solar obscuration](../figures/v2/red_targets.png)

**Figure 2.** One target per distinct red plate among six archived DSS cutouts. The FITS header places the former sunlight example `SU_SetR_1` on 08RS/XE472. Its modeled mean obscuration is 98.6%. The 06DF and 06OE targets have zero modeled obscuration. The images illustrate appearance. Morphology alone cannot identify an emulsion defect or a reflector. [Target audit](../data/v2/cutouts.csv)

## 5. Independent photographic archives

### 5.1 Harvard DASCH DR7

The Harvard search sampled 54 fields along the ecliptic outside the Galactic plane, excluded Palomar and matched exposures within field and telescope series. The archived plan contains 333 early shadow, 215 later shadow and 59 nuclear comparisons. The retained samples contain 241, 148 and 40 pairs respectively. The 858 exposure records correspond to 852 distinct plate identifiers across arms. The early shadow sample spans 1935–1953 and the nuclear sample 1945–1956. The 296 later records date from 1970–1989. [Selection counts](../data/v2/summary.json)

The dated protocol specified 15° spacing, geocentric primary selection and up to two controls. The implementation used 5° spacing, a topocentric requirement and one control. It limited the difference in depth to 0.5 magnitude and the difference in year to three for shadow pairs and 2.5 for nuclear pairs. It also limited reuse of dates within each series and side. Nine early shadow pairs exceed the airmass difference of 0.35 described in v1. These changes preclude attributing differences between the pilot and final results to year matching alone. [Dated protocol](../docs/PROTOCOL.md) · [Implementation and deviations](../docs/V2.md#harvard-protocol-and-implementation)

Tier 2 counts unmatched detections passing quality filters at least 0.5 magnitude above the local limit, with ellipticity ≤0.35 and full width at half maximum (FWHM) between 0.50 and 2.00 times the median stellar width. The pipeline rejects pairs for systematic shifts in source positions, poor reference-star balance or more than ten Tier 2 detections on either plate. The last cut could remove real bursts. The archive lacks the rejected photometry needed to reverse that selection. All recounts condition on retained pairs.

One strict archived asteroid match reduces the early shadow counts from 94 versus 100 to 93 versus 100. Bright reference stars give 8,725 versus 8,901, ratio 0.980 (0.951–1.010). Asteroid recovery checks sensitivity to those moving sources. The response of predominantly blue plates to short red flashes remains uncalibrated.

| Retained selection | Pairs | First / comparison count | Ratio (95% interval) |
| --- | ---: | ---: | ---: |
| Pre-Sputnik shadow / sunlit | 241 | 93 / 100 | 0.930 (0.592–1.464) |
| Width 0.55–1.85 as described in v1 | 241 | 84 / 81 | 1.037 (0.643–1.685) |
| Shadow limiting magnitude ≥16.5 | 56 | 37 / 39 | 0.949 (0.469–1.825) |
| Both limiting magnitudes ≥16.5 | 53 | 33 / 38 | 0.868 (0.395–1.710) |
| Airmass difference ≤0.35 | 232 | 88 / 99 | 0.889 (0.558–1.413) |
| Geocentric maximum separation <8° | 238 | 92 / 96 | 0.958 (0.597–1.513) |
| Same geocentric cut and 15° grid | 75 | 36 / 27 | 1.333 (0.683–3.000) |
| Later shadow / sunlit | 148 | 13 / 3 | 4.333 (0.833–19.000) |
| Nuclear window / quiet | 40 | 12 / 10 | 1.200 (0.478–7.000) |
| Quiet more than ten days from tests, no rematch | 35 | 8 / 2 | 4.000 (0.667–11.000) |

**Table 4.** The first seven rows use early shadow pairs. Geocentric and grid restrictions cannot recover exposures omitted by the initial selection. The later comparison has few detections and 525 undefined resamples, limiting its use as a positive control. [Harvard comparisons](../data/v2/harvard.csv)

The exact paired deficit tail for the early shadow comparison is p = 0.395. The two deeper subsets have wider intervals. Excluding detections with bit 25 set gives 35 versus 43 (ratio 0.814, interval 0.414–1.806). The separate faint, flagged sample gives 315 versus 373 (0.845, 0.630–1.121). Neither the flag nor clustering by plate identifies a specific emulsion batch as the cause.

The nuclear comparison uses sunlit exposures within one day of a listed test versus quiet controls more than seven days away. The exact excess tail is p = 0.438. Five controls fall eight to ten days from tests and account for eight of ten control detections, including seven on one plate. Dropping these pairs to implement the manuscript's ten-day rule gives p = 0.125. The nuclear intervals omit 131 and 1,325 undefined draws respectively. A constrained search among retained early sunlit exposures found no eligible replacements for the five controls. A full rematch requires the original eligible pool. These sparse counts permit several-fold increases.

### 5.2 Heidelberg Bruce twin tubes

Two tubes recording the same field allow a coincidence requirement. The plan contains 60 shadow comparisons and nine nuclear comparisons. After the original availability, astrometric, reference-star and multiple-exposure filters, 50 and seven comparisons remain. Each compares two observations with two glass plates apiece, or 228 plate records. The archived single-plate statistic of 13,132 sums unmatched detections with signal-to-noise ≥4.5, subtracting twice the Tier A count per observation with a floor at zero. It cannot serve as a denominator for a measured defect rejection efficiency. [Original counts](../data/hdap/hdap_results_raw.json) · [Counting code](../scripts/hdap/05_analyze_hdap_twins.py)

Tier A requires signal-to-noise ≥4.2 per tube, quadrature sum ≥6.5 and separation <4.2 arcseconds. Of 35 such coincidences, 13 lack a catalogue explanation. The additional cuts described in v1 require separation ≤2.5 arcseconds, width at least 0.60 times the median stellar width on each tube and a ratio of the two signal-to-noise values no greater than 2.5 in either direction. Six catalogue-associated coincidences survive, along with zero unexplained Tier A coincidences. Tier B lowers the thresholds to 3.6 and 5.6. One additional unexplained candidate on B5984a/B5985b passes the extra cuts. Its origin remains open. [Candidate recount](../data/v2/twins.csv)

| Stage | Shadow / sunlit, 50 pairs | In-window / quiet, 7 pairs |
| --- | ---: | ---: |
| Tier A coincidences | 12 / 15 | 2 / 6 |
| Tier A unexplained | 4 / 8 | 0 / 1 |
| Tier A unexplained after extra cuts | 0 / 0 | 0 / 0 |
| Inclusive Tier B unexplained after extra cuts | 1 / 0 | 0 / 0 |

**Table 5.** Before the additional cuts the unexplained Tier A shadow ratio is 0.500 (0.083–2.667, 46 undefined draws). With zero counts on both sides the ratio is undefined. In the sparse nuclear comparison even a finite-only bootstrap interval can collapse to a single point. [Paired counts and uncertainty](../data/v2/coincidences.csv)

Seven planned nuclear-arm observations have end times earlier than starts on the same recorded date. Interpreting these as midnight crossings restores positive shutter overlap in all seven and shifts the implied midpoints by 12 hours relative to the archived modified Julian dates. Rechecking the planned geometry and nuclear windows changes no classification. A retained quiet observation, B7662a/B7663b, overlaps for only 27 min 50 s despite listed durations of 60 and 46.5 minutes. In the separate sunlit side of the shadow comparison B4447a/B4448b spans 140 minutes per tube against 120 minutes listed. [Shutter audit](../data/v2/shutters.csv)

The candidate list identifies 26 retained shadow comparisons and five nuclear comparisons. The other retained pairs contribute zero coincidences, but their identities are unavailable. Depending on which pairs survived, the timestamp-based sunlit overlap in the shadow comparison could total 123.35–132.41 hours. This range precedes accounting for shutter interruptions, common usable area, masks and recovery efficiency. The historical limit of 0.148 events per square degree-hour assumed 20.29 effective square degree-hours. Tube A durations and a nominal 13.5 arcmin radius cannot establish that exposure. We withdraw this limit and the factor-of-eight comparison with Harvard. The Harvard calculation addressed the difference in detection rates between matched samples, while the Heidelberg calculation addressed the rate of selected coincidences. [Overlap bounds](../data/v2/overlaps.csv) · [Historical Harvard estimates](../data/skybot_and_upper_bounds.json)

## 6. Interpretation and reproducibility

Observing opportunity accounts for most of the historical association between nuclear-test windows and days with any candidates. Date corrections weaken the schedule association itself. The near-saturation of candidate presence on observing dates makes the binary endpoint insensitive to changes in intensity. Count estimates depend on exposure, model, window and test campaign. The borderline symmetric Poisson result warrants reporting alongside the other specifications. We find no consistent residual excess and cannot exclude a physical contribution.

The full Palomar catalogue shows a pooled shadow deficit concentrated on two low-yield fields. Within-plate estimates move closer to unity with spatial weighting, have little precision and cannot detect a signal confined to whole plates. Set R samples a different population, and its pooled excess depends heavily on one field. It cannot rebut the full-catalogue deficit. Attribution requires independent plate footprints, local sensitivity measurements and more independent shadow crossings.

Harvard constrains the bright candidates that survived its pair selection. Heidelberg constrains sources that both tubes could record during common shutter time. Applying either result to short, faint red events requires recovery tests over fluence, colour, duration and position through the full detection and matching pipelines. The data establish neither an orbital origin nor a specific photographic mechanism for the Palomar candidates.

The [reproduction guide](../README.md#reproduce-v2), [public inputs and methods](../docs/V2.md), [analysis code](../scripts/v2/) and [machine-readable tables](../data/v2/) distinguish historical checks from the exploratory v2 calculations. The original protocol records an earlier Harvard design. No prospective registration is claimed for these reanalyses.

---

## Acknowledgments

- Palomar survey logs and DSS cutouts come from STScI. SVO CAB and VASCO-ML provide candidate and control catalogues. Calibrated times, plate properties and US shot times derive from Hill's public tables under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [source notes](../docs/V2.md#public-inputs) document transformations and versions.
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
- Hill, D. (2026). *POSS-I transients re-examined.* [Zenodo](https://doi.org/10.5281/zenodo.23549537).
- Lang, D., Hogg, D. W., Mierle, K., Blanton, M., & Roweis, S. (2010). *Astrometry.net: Blind astrometric calibration of arbitrary astronomical images.* AJ, 139, 1782.
- Sinkkonen, J. (2025). *Independent Bayesian re-analysis of POSS-I transient counts and nuclear-test covariates.* Public replication repository.
- Solano, E., Villarroel, B., & Rodrigo, C. (2022). *Discovering vanishing objects in POSS-I red images using the Virtual Observatory.* MNRAS, 515, 1380.
- Tang, S., Grindlay, J., Los, E., & Servillat, M. (2013). *Improved photometry for the DASCH pipeline.* PASP, 125, 857.
- Villarroel, B., Soodla, J., Comerón, S., et al. (2020). *The Vanishing and Appearing Sources during a Century of Observations Project. I.* AJ, 159, 8.
- Villarroel, B., Marcy, G. W., Geier, S., et al. (2021). *Exploring nine simultaneously vanishing stars on a 1950 POSS-I plate.* Scientific Reports, 11, 12794.
- Villarroel, B., Solano, E., Guirado, H., et al. (2025). *Aligned, Multiple-transient Events in the First Palomar Sky Survey.* Publications of the Astronomical Society of the Pacific (PASP).
- Watters, W. A., Dominé, L., Little, S., Pratt, C., Knuth, K. H., & Szenher, M. (2026). *Critical Evaluation of Studies Alleging Evidence for Technosignatures in the POSS1-E Photographic Plates.* `arXiv:2601.21946`.
