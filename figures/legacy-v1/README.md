# Archived `v1.0.2` Figures (Superseded by `v2` Audit)

These three figures from release `v1.0.2` (`main` commit `7d8fc03`) are preserved here strictly for archival traceability. They contain claims that were corrected or withdrawn in `v2`:

- **`fig2_forest_plot.png`:** Superseded by `../fig2_harvard_v2.png`, which adds the J2000-precessed strict `N = 223` subset, the airmass/FWHM/depth protocol-sensitivity rows, and the live-rematched `>10 d` nuclear control arm (`N = 39`).
- **`fig4_heidelberg_twins.png`:** Superseded by `../fig4_heidelberg_v2.png`. Panel C of `v1.0.2` reported an uncalibrated `0.148 deg^-2 hr^-1` (`8.2x` tighter) upper bound that omitted post-hoc cut completeness (`6/22 = 27.3%` on persistent stars; `0.0%` on brief `0.45x` glints in real FITS synthetic injection) and used listed minimum exposures rather than exact common shutter overlap (`20.181 deg^2 hr` unmasked). The `v2` figure adds the resolved `B5984a/B5985b` Tier B halo shoulder and real 2,400-source synthetic flash injection/recovery curves.
- **`fig5_palomar_audit.png`:** Superseded by `../fig5_palomar_v2_ratios.png` and `../fig6_palomar_red_cutouts_v2.png`. The `v1.0.2` Palomar audit evaluated only the 5,399-source multi-wavelength `Set R` subset (which carries a 93-plate sky hole and reverses sign relative to the full 107,875-source catalog), used an un-fixed STScI decimal-hour clock parser, computed an un-area-normalized radial density, and mislabeled a cutout on `08RS/XE472` (`98.6%` shadowed) as a sunlit control (`SU_SetR_1`).

`fig1_fits_cutouts.png` and `fig3_emulsion_trap.png` remain valid and active in `../`.
