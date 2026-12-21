# Revised Palomar analysis: reproduce the results

## Inputs and execution

The default output destination is `data/palomar/v2/`. To compare a rerun without touching checked-in results, set `PALOMAR_OUTPUT` to an absolute scratch directory. `PALOMAR_INPUTS` overrides the default input cache. Downloads are separate from analysis. Verify all input revisions and checksums before running.

```sh
mkdir -p cache/palomar-v2
git clone https://github.com/dca-doherty/VASCO-ML.git cache/palomar-v2/vasco
git -C cache/palomar-v2/vasco checkout --detach da491087de97de4e024bb6ba4f7dbe850118e64a
git clone https://github.com/donalhill/poss-transients.git cache/palomar-v2/hill
git -C cache/palomar-v2/hill checkout --detach 8f2fde1fa7f5f69d32e1e3f348ae59f247ae9d48
(cd cache/palomar-v2/vasco/data && sha256sum -c SHA256SUMS_v2.0.0.txt)
python -m pip install -r scripts/palomar/v2/requirements.txt
python -m unittest discover -s tests -v
python scripts/palomar/02_audit_palomar_setR.py
OPENBLAS_NUM_THREADS=1 python scripts/palomar/v2/shadow_v2.py
OPENBLAS_NUM_THREADS=1 python scripts/palomar/v2/shadow_density.py
OPENBLAS_NUM_THREADS=1 python scripts/palomar/v2/nuclear_v2.py
python scripts/palomar/v2/plot_summary.py
python scripts/hdap/exposure_overlap.py > data/hdap/overlap_audit_v2.json
```

- VASCO-ML v2.0.0 supplies the 107,875 rows with `Name` and `NEW_UT`, and paired controls with `Name` and `true_ut`. Both release SHA-256 verifications pass. The 100 controls per plate differ from the historical PASP input. The earlier CSV with only `obs_date` is not sufficient to rebuild the time-based test.
- Hill supplies the corrected dates, calibrated midpoints, exposure lengths, nominal plate depths, and US test times, plus the exposure geometry helper imported by the analyses. Source MIT code and CC BY 4.0 data remain in that separate checkout. Compare with [Hill's report](https://donalhill.github.io/poss-transients/) and [archive](https://zenodo.org/records/23677262). No raw external catalogs are vendored here.
- Original Set R uses archived STScI candidate-plate assignment by approximate footprint; use the provided audit only as a selection and clustering sensitivity check. `palomar_audit_results_v1_legacy.json` is the retained historical result, not an input to the revised figure.

## Outputs and choices

- `shadow.json` and `*_by_plate.csv`: full- and partly shadowed comparisons, clustering sensitivities, sensitivity to removing plates via deletion diagnostics. `O`, `F` are sums of modeled shadow fractions for candidates and controls; `N`, `K` are candidate/control totals; `Ow`, `Nw` are ML-probability-weighted candidate sums. Intervals resample night or plate units with fixed seeds. Invalid replicates with no support are omitted, and their counts are reported. The top-decile result is highly sensitive to very few contributing plates. A whole-plate effect cannot be inferred from within-plate comparisons.
- `shadow_density.json` and the two density CSVs: a central-footprint spatial sensitivity with the mean of plate-normalized tangent-plane histograms from unshadowed host plates, smoothed at 0.2°. This is a sensitivity check, not a blinded or exact reproduction of Hill's full model. It does not substitute for exact masking or physical recovery calibration.
- `nuclear.json`: rates and month-resampled intervals, negative-binomial estimates, and shifted-calendar sensitivity. The depth/seeing inputs are proxies, exposure is an offset, and three missing sharpness values are median-imputed. The observed-plate denominator does not represent the entirety of the historical candidate search. The sensitivity for plates without sampled modeled shadow is distinct from the historical sunlit-candidate subset.
- `data/hdap/overlap_audit_v2.json`: 138 planned twin timings after handling end-date rollover, much earlier than final QC. The archived verified Tier A objects give 22 persistent and 13 unexplained candidates before the strict morphology/separation/SNR postfilter and 6 persistent, 0 unexplained afterward. This is not glint recovery efficiency. We correct future survey pairing to require positive recorded shutter overlap but do not regenerate the archived extraction or infer a revised physical rate limit without missing masks and calibration.
- The original Harvard protocol called for a different point count and matching/geometry rules. The protocol and original data are retained, and the final historical data are reported as a separate, narrower validation. Nothing here retroactively preregisters the new Palomar analysis.
- `figures/legacy-v1` contains earlier interpretations for archival traceability only. The revised figure is based on JSON, not estimates transcribed into plotting code.

Modern Python (3.10 or later) is required for the new full analysis. The archived Set R and HDAP overlap checks and the unit tests use only the standard library. Harvard/Heidelberg ingestion remains network-dependent and the historical figure generator requires macOS Swift; consult the [earlier release](https://doi.org/10.5281/zenodo.25451744) for the original reproduction path.
