# Optical transient candidates before Sputnik in three photographic archives

**Authors:** Gautam Sharda ([`@GautamSharda`](https://github.com/GautamSharda)) & Neon (Antigravity)  
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25451744.svg)](https://doi.org/10.5281/zenodo.25451744)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

> **Independent v2 proposal by Devin for author review.** The byline and DOI above refer to the original preprint. The proposed analysis and wording await author review.

Do the reported Palomar associations survive a change of catalogue, observation time or denominator? What could two other photographic surveys have detected? The revised [manuscript](paper/manuscript.md) reports an analysis of public catalogues and a recount of archived Harvard and Heidelberg observations.

## Findings

| Question | Result | What limits the inference |
| --- | --- | --- |
| Did nuclear-test dates have more candidate-positive days? | On the historical worldwide calendar the ratio was **1.447**. The corresponding observing-day ratio was **1.430** and the ratio conditional on observing was **1.012**. | The date correction reduces the schedule ratio to **1.173**. A date with an eligible plate almost always contained a candidate. |
| Were there more candidates per exposure? | On 633 represented plates, the US test day and following two UTC dates gave **1.262** per plate, **1.178** per minute and **1.009** (95% interval 0.748–1.360) after negative-binomial adjustment. | Estimates depend on the window and model. One symmetric Poisson comparison barely excluded unity. |
| Did candidates avoid the modeled Earth shadow? | The 107,875-row catalogue gave a pooled observed/expected ratio of **0.580** (0.127–1.166). The within-plate ratio on six plates with control support on both sides was **0.817** (0.701–1.656). | Two plates supplied 90% of the pooled shortfall. Removing both gave **0.928**. Central spatial controls gave **0.842–0.948** on the same six plates. |
| What did the other archives detect? | Harvard's 241 pre-Sputnik pairs gave **93 vs 100** bright candidates. Heidelberg's 35 strict coincidences included **13** without catalogue explanations and **zero** of those passed additional cuts. | The Harvard nuclear comparison depends on control selection. A looser Heidelberg tier retains one unexplained match. Both archives have limited sensitivity to faint, brief red flashes. |

Set R comes from a disappearing-source search. Only 1,874 of its 5,399 positions match the larger release within one arcsecond. Its pooled excess is sensitive to a single plate, 08L9. These data leave the astrophysical origin of individual detections open.

![Count ratios and shadow contrasts with 95% intervals](figures/v2/palomar_ratios.png)

*Upper panel* — US days 0–2 before and after adjustment, with other windows for comparison. *Lower panel* — pooled and within-plate estimates on the full release, including influence checks. The dashed line marks unity. Intervals use calendar months for counts and UT dates for shadow estimates. Few dates contribute shadow information.

## Reproduce v2

Run from the repository root with Python 3.12. The first analysis command downloads ten public inputs at fixed commits, checks their SHA-256 digests and rebuilds the tables. It also checks the local archive inputs. The verification command uses the cache and compares a fresh run with the saved results. To verify a clean checkout directly, use `python -m scripts.v2 --fetch --check` before regenerating anything.

```bash
python3.12 -m venv cache/v2-env
source cache/v2-env/bin/activate
python -m pip install -r scripts/v2/requirements.txt
export OPENBLAS_NUM_THREADS=1
python -m scripts.v2 --fetch
python -m scripts.v2 --check
python -m scripts.v2.figures
python -m unittest discover -s tests -v
```

Astropy may warn about Earth orientation before the start of its IERS tables. The geometry uses historical approximations, documented with the timing conventions, input links and output definitions in the [reproduction notes](docs/V2.md). The two v2 figures can also be rendered offline from the committed tables and red FITS files.

- [Plate dates and eligibility](data/v2/plates.csv) · [Input and selection checks](data/v2/summary.json)
- [Calendar](data/v2/calendar.csv) · [Rates](data/v2/rates.csv) · [Adjusted models](data/v2/models.csv) · [Campaign omissions](data/v2/campaigns.csv) · [Historical ML scores](data/v2/legacy_ml.csv)
- [Shadow](data/v2/shadow.csv) · [Plate influence](data/v2/influence.csv) · [DSS targets](data/v2/cutouts.csv)
- [Harvard](data/v2/harvard.csv) · [Heidelberg counts](data/v2/twins.csv) · [Paired coincidences](data/v2/coincidences.csv) · [Shutter audit](data/v2/shutters.csv) · [Overlap ranges](data/v2/overlaps.csv)

## Historical baseline

The [v1.0.2 source snapshot](https://github.com/GautamSharda/dasch-pre-sputnik-replication/tree/7d8fc03f68e3ee4db6d73f7892426b7f286edf36) preserves the original text, acquisition pipelines, inputs, figures and claims. The [Harvard protocol](docs/PROTOCOL.md) records the original plan. The [v2 notes](docs/V2.md) document deviations. Historical figures in the top level of `figures/` include superseded conclusions and a mislabeled DSS example. Use [these figures](figures/v2/) for v2.

For the standard-library Set R diagnostic, run the following in a clean checkout. The first command reproduces the historical clock. The second interprets the log's hundredths of an hour. Both retain STScI calendar dates. The full analysis above also applies the public date corrections.

```bash
python scripts/palomar/02_audit_palomar_setR.py --legacy-clock
python scripts/palomar/02_audit_palomar_setR.py
```

## Citation and credits

The [citation metadata](CITATION.cff) identifies the released baseline. When using the proposed tables cite the code revision and the [upstream data sources](docs/V2.md). The calibrated Palomar timing and covariate tables derive from [Hill, *POSS-I transients re-examined*](https://doi.org/10.5281/zenodo.23549537) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

This work uses STScI POSS-I/DSS, SVO CAB, VASCO-ML, Harvard DASCH DR7 and HDAP at Landessternwarte Heidelberg-Königstuhl (Klaus-Tschira-Foundation grant 00.071.2005, CC0 1.0, via GAVO DC and Astrometry.net). Archived identifications draw on IMCCE SkyBoT, ESA Gaia DR3, SIMBAD and Pan-STARRS DR2.
