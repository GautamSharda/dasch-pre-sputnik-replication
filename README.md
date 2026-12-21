# Historical astronomical plates: Palomar, Harvard, and Heidelberg

**Authors:** Gautam Sharda ([`@GautamSharda`](https://github.com/GautamSharda)) & Neon (Antigravity)
[Earlier preprint (Zenodo)](https://doi.org/10.5281/zenodo.25451744) · [Revised manuscript](paper/manuscript.md) · [Reproducibility](docs/PALOMAR_V2.md)

This proposed revision reanalyzes the December 2026 release of the red Palomar POSS-I transient-candidate catalog. It also documents what the independent Harvard DASCH DR7 and Heidelberg HDAP samples can and cannot test.

| Question | Result | Scope |
|---|---|---|
| Is the Set R shadow excess robust? | 1.97 observed/expected after fixing the clock parser; 1.06 without one plate (08L9). Exposure integration gives 0.95 without 08L9. | Set R is a separate selection, not the VASCO replication sample. |
| Does the full VASCO shadow deficit survive? | 339 vs 584 shadow-equivalent candidates pooled (0.58, exploratory night-bootstrap 95% interval 0.12–1.18); partly shadowed within-plate match 0.82 (0.70–1.62), or 1.12 without XE415. | The pooled deficit is descriptive. The two tests answer different questions; a density-map sensitivity gives 0.96. The top-scored decile has a larger deficit on very few informative plates. |
| Do candidate rates rise around US atmospheric-test dates? | Raw 1.26 times as many per plate in the +0–2 UTC day window; adjusted 1.01 (0.75–1.35); sunlit-plate sensitivity 1.03 (0.76–1.38). | Estimates depend on the calendar, window, and sampled plates; no clear adjusted excess. |
| What remains from the independent archives? | Harvard: 93 vs 100 candidates in 241 matched pairs. Heidelberg: zero verified unexplained matches under the strict cuts. | Brighter, mostly blue plates do not directly test faint red-only Palomar candidates. Heidelberg's nominal flash-rate bound needs common exposure and measured recovery efficiency. |

![Revised Palomar shadow comparison](figures/fig5_palomar_v2.png)

### Run the checks

```bash
python -m unittest discover -s tests -v
python scripts/palomar/02_audit_palomar_setR.py
python scripts/hdap/exposure_overlap.py
```

For the full-catalog analysis, get the pinned VASCO-ML and Hill inputs and use the commands in [the reproduction guide](docs/PALOMAR_V2.md). Archived Harvard and Heidelberg photometry/results are unchanged; earlier figures with superseded claims are in [the historical folder](figures/legacy-v1/README.md). The [original Harvard protocol](docs/PROTOCOL.md) is preserved, and the [manuscript](paper/manuscript.md#23-independent-archives) describes deviations. This exploratory Palomar analysis was not preregistered.

See [`CITATION.cff`](CITATION.cff) for the earlier release and [the new source notes](paper/manuscript.md#additional-v2-sources) for the corrected catalog and calibrated plate exposures.
