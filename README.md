# Three-Archive Pre-Sputnik Optical Transient Audit (Palomar + Harvard + Heidelberg) — Version 2

**Authors:** Gautam Sharda ([`@GautamSharda`](https://github.com/GautamSharda), `me@gautamsharda.com`) & Neon (Antigravity, Google DeepMind)  
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25451744.svg)](https://doi.org/10.5281/zenodo.25451744)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.9+ Stdlib Only](https://img.shields.io/badge/Python-3.9%2B%20stdlib%20only-green.svg)](scripts/)

An independent, zero-dependency three-archive audit of the reported pre-Sputnik **Earth's-shadow optical transient deficit** (Villarroel et al., 2025) and **atmospheric nuclear-test correlation** (Bruehl & Villarroel, 2025; Doherty, 2026) across **Palomar POSS-I (`VASCO-ML v2.0.0`, 107,875 candidates)**, **Harvard Observatory DASCH DR7 (858 matched glass plates)**, and **Heidelberg Observatory HDAP simultaneous twin-tube plates (228 clean plates)**.

- **Full Technical Manuscript (`v2`):** [`paper/manuscript.md`](paper/manuscript.md)
- **`v1.0.2 -> v2` Errata, Withdrawals & Methodology:** [`docs/V2.md`](docs/V2.md)
- **Original Pre-Registered Harvard Protocol (Frozen):** [`docs/PROTOCOL.md`](docs/PROTOCOL.md)

---

## What Changed in `v2`

Following Dr. Beatriz Villarroel's feedback pointing out that our `v1.0.2` Palomar audit used SVO's multi-wavelength `Set R` (`5,399` rows, `93/645` empty northern plates) instead of the full `107,875`-source POSS-I catalog—plus a complete forensic audit of all three archives—`v2` **formally withdraws**:
1. Our `v1.0.2` Palomar `Set R` headline claims (`+79%` shadow reversal, un-area-normalized radial density, and a mislabeled `08RS/XE472` cutout), replacing them with a SHA-256-pinned full-catalog reanalysis (`107,875` candidates, `63,500` controls, Hill `v1.4` calibrated plate times/depth/FWHM/dust/US shots, exact IAU 1976 J2000 21-bin solar-disc geometry, and month-clustered NB2/Poisson regressions); and
2. Our uncalibrated `v1.0.2` Heidelberg upper bound (`0.148 deg⁻² hr⁻¹`, `8.2×` tighter), replacing it with exact unmasked shutter overlap (`20.181 deg²·hr`), visual + Legacy Survey DR10 resolution of Tier B survivor `B5984a/b` (unmasked `BP=12.86` star halo), and **2,400-source real FITS synthetic flash injection/recovery curves**.

We also added a **live `>10 d` Harvard nuclear-window rematch** (`12` fresh DASCH DR7 `platephot` JSONs) and audited **J2000 precession** across all three archives.

---

## Headline Results Across All Three Archives (`v2`)

| Archive & Test | Clean Data | Observed / Exposed | Control / Expected | Ratio (RR / IRR) | 95% CI | Verdict |
|---|---:|---:|---:|---:|---:|---|
| **Palomar — Full Catalog Shadow (Pooled, J2000 21-bin)** | 635 pl (8 sh.) | 338.61 | 583.61 | `0.580` | `[0.120, 1.217]` | Driven by 2 Taurus plates (`XE472/532`, nbr median `N=18`) |
| **Palomar — Pooled Shadow, Omit `XE472` + `XE532`** | 633 pl (6 sh.) | 328.92 | 354.58 | **`0.928`** | `[0.636, 2.721]` | **Disappears when regional Taurus sparsity removed** |
| **Palomar — Within-Plate Shadow (6 Resolved Plates)** | 6 partial pl | 213.63 | 261.50 | `0.817` | `[0.704, 1.633]` | Reverses to `1.122` without `XE415` |
| **Palomar — Central $6^\circ \times 6^\circ$ Empirical Density ($\sigma=2$)** | 6 partial pl | 210.63 | 221.85 | **`0.949`** | **`[0.859, 1.710]`** | **Inside 1,000-draw placebo CV IQR (`[0.923, 1.062]`)** |
| **Palomar — Nuclear `US 0–2 d` NB2 (`year_factors`)** | 633 pl (68 mo) | 60 pl | 573 pl | **`1.009`** | **`[0.748, 1.360]`** | **Null** (`placebo p = 0.81`; sunlit-only: **`1.026`**) |
| **Palomar — Nuclear `US 0–72 h` / `US ±1 d` / `World ±1 d` NB2** | 633 pl (68 mo) | 52 / 42 / 98 | 581 / 591 / 535 | `0.957` / `1.137` / `0.931` | All span `1.0` | **All NB2 windows span unity** (`placebo p = 0.31–0.92`) |
| **Harvard — Pre-Sputnik 3D Shadow (As-Run / J2000 Strict)** | 241 / 223 pairs | `93` / `82` | `100` / `98` | `0.930` / **`0.837`** | `[0.588, 1.470]` / `[0.516, 1.340]` | **No bright blue shadow deficit** ($p = 0.395$ / `0.245`) |
| **Harvard — Nuclear `±1 d` (Live-Rematched `>10 d`)** | 39 pairs | 12 | 10 | **`1.200`** | `[0.222, 10.00]` | **No nuclear spike** ($p_{\mathrm{exc}} = 0.467$; single-plate fragile) |
| **Heidelberg Twin-Tube — Strict Tier A Coincidences** | 228 pl (50+7 pr) | 12 Sh / 2 Nk | 15 Su / 6 Out | `0.800` / `0.333` | $p = 0.428$ / `1.000` | **`99.7%` of `13,132` single-plate flaws eliminated** |
| **Heidelberg Twin-Tube — Verified Flashes + Injection** | `20.181 deg²·hr` | `0` strict Tier A | `0` sunlit / `0` nk | `89–92%` (`1.0×`) / `0%` (`0.45×`) | `<= 0.16–0.19` (`1.0× SNR>=10`) | `B5984a/b` = halo; `0.45×` brief glints rejected by `FWHM>=0.60×` |

### Scope Limitations
Both independent archives (Harvard DASCH, $m_{\lim} = 15.0\text{–}18.2$; Heidelberg Bruce, $B_P\ m_{50} = 15.75\text{–}16.75$) are predominantly blue-sensitive and `2–4 mag` shallower than Palomar POSS-I red plates ($R \approx 20$). Our independent nulls rule out bright blue pre-Sputnik shadow deficits and nuclear spikes, while leaving strictly faint ($R = 18\text{–}20$) or red-only phenomena on **original Caltech POSS-I negatives** open to microscopic and deeper multi-plate follow-up.

---

## Publication Figures (`v2`)

### Figure 1 — Real Harvard DASCH DR7 FITS Scans (Recovered 1936–1949 Asteroids & Caught Artifacts)
![Figure 1](figures/fig1_fits_cutouts.png)

### Figure 2 — Harvard DASCH DR7 Replication, J2000 & Live `>10 d` Nuclear Rematch (`v2`)
![Figure 2](figures/fig2_harvard_v2.png)

### Figure 3 — Anatomy of the Emulsion-Batch False-Positive Trap
![Figure 3](figures/fig3_emulsion_trap.png)

### Figure 4 — Heidelberg Twin-Tube Hardware, Resolved `B5984a/b` Halo & 2,400-Source Flash Injection (`v2`)
![Figure 4](figures/fig4_heidelberg_v2.png)

### Figure 5 — Palomar POSS-I Full-Catalog (`107,875`) Nuclear & Shadow Forest Plot (`v2`)
![Figure 5](figures/fig5_palomar_v2_ratios.png)

### Figure 6 — Header-Verified Archived DSS POSS-I Red vs. Blue Cutouts (Correcting `08RS/XE472`)
![Figure 6](figures/fig6_palomar_red_cutouts_v2.png)

*(Superseded `v1.0.2` figures are preserved in [`figures/legacy-v1/`](figures/legacy-v1/) with [`figures/legacy-v1/README.md`](figures/legacy-v1/README.md).)*

---

## Reproducing Everything (Zero External Python Packages!)

Requires only **Python 3.9+ standard library** and **`clang`/`gcc`** (`0` `pip` installs needed):

```bash
# 1. Verify all unit tests & archived v2 data invariants offline
python3 -m unittest discover -s tests -v

# 2. Re-run full Palomar v2 audit (downloads & SHA-256-verifies all 10 external inputs)
python3 scripts/palomar/04_palomar_v2_full_audit.py --fetch

# 3. Re-run unified Harvard + Heidelberg v2 archive audit (offline from archived JSONs)
python3 scripts/audit_archives_v2.py

# 4. Re-generate all 4 updated v2 publication figures (macOS Swift CoreGraphics, offline)
python3 scripts/06_generate_v2_figures.py
```

---

## Citation & Acknowledgments

See [`CITATION.cff`](CITATION.cff). Uses public data from **STScI POSS-I / DSS**, **VASCO-ML (`v2.0.0`)**, **Hill (`poss-transients v1.4`)**, **SVO CAB (`vanish-possi`)**, **Harvard DASCH DR7**, **Landessternwarte Heidelberg-Königstuhl HDAP** (Klaus-Tschira-Foundation grant No. 00.071.2005, CC0 1.0, via GAVO DC, calibrated with Astrometry.net), **IMCCE SkyBoT**, **ESA Gaia DR3**, **SIMBAD**, **Pan-STARRS DR2**, and **DESI Legacy Imaging Surveys DR10**.
