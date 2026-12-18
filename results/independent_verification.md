# Independent Verification Report — Challenge 2.9

- **Status:** `ALL_PASS` (8/8 checks passed)
- **Timestamp (UTC):** 2026-12-18T01:43:52Z
- **Methodology:** Every physical quantity (2D elliptical Gaussian overlap, 2x2 Abeles coherent TMM, single-mode `R(tau)` thresholds, 77 K CW EELS vibronic inversion, and a 1D radial finite-volume transient heat PDE) was re-implemented from scratch in `src/experiment/independent_checks.py` without importing `src/laser_tem/` solver internals, then quantitatively audited against `data/raw/starter/`, `theory/`, and `results/`.

## Summary Matrix

| # | Check ID | Status | Key Quantitative Result |
|---:|---|---|---|
| 1 | `1_optics_gaussian_hole_partition` | PASS | Verified Wu et al. (2018) 1/e^2 radii (3.7, 5.2) um without tilt double-counting; exact 2D overlap matches both theory and results/ to machine precision. |
| 2 | `2_optics_coherent_tmm_absorptance` | PASS | Independent 2x2 Abeles TMM reproduces theory Table 2 to <=0.00002 and confirms 200 nm SiNx half-wave absentee-layer resonance. |
| 3 | `3_single_mode_thresholds_and_nonuniqueness` | PASS | All 8 R(tau) thresholds verified to <0.001 us; all 42 CW-matched non-uniqueness rows in results/nonuniqueness_models.csv match exact multi-mode formula to <1e-12. |
| 4 | `4_cw_77K_eels_slope_and_calibration` | PASS | Vibronic O'Donnell-Chen/Tongay inversion matches results/cw_77k_comparison.json identically (17.875 K/mW OLS, 16.650 K/mW origin-constrained vs ~17 K/mW published); independent FVM CW slope agrees within 2%. |
| 5 | `5_independent_fvm_vs_calculation_cases` | PASS | Independent radial FVM agrees with src/laser_tem to <0.7% on all 3 cases and <0.006 on R(300us/10ms); checks radiative cooling sign consistency. |
| 6 | `6_timeseries_csv_integrity_and_monotonicity` | PASS | Verified all 3 case CSVs start at 298.0 K, peak at t_pulse, cool monotonically, satisfy T_center >= T_mean >= T_rim and T_cw_low <= T_nom <= T_cw_high (both mean & center), plus regime_map_data.csv & experiment_design_sweep.csv integrity. |
| 7 | `7_dimensional_and_sensitivity_invariance_audit` | PASS | All 43 parameters pass SI dimensional & bounds checks; sensitivity sweep confirms exact algebraic invariance of R(300us/10ms) to eta_deliv (<1e-12). |
| 8 | `8_public_api_and_movie_map_crosscheck` | PASS | Public API checks on src/laser_tem/ (optics, lumped) agree to machine precision; movie frame-to-power map verified against decoded videos. |

## Independent Radial FVM vs. `src/laser_tem` Pulsed Case Cross-Check

| Case / Metric | Independent FVM (`@experiment`) | `src/laser_tem` (`@calculation`) | Relative / Abs Difference |
|---|---:|---:|---:|
| Zero-power check (`P = 0`) | `298.0000 K` | `298.0000 K` (max err `0.0e+00 K`) | Exact (`0.0 K`) |
| Case 1 (Gr, 10 ms) `T_hole_mean` | `397.93 K` | `398.11 K` | `0.04%` |
| Case 1 (Gr, 10 ms) `dT_center_to_rim` | `5.25 K` | `5.46 K` | `0.21 K` |
| Case 2 (MoSe2, 10 ms) `T_hole_mean` | `545.12 K` | `541.84 K` | `0.60%` |
| Case 2 (MoSe2, 10 ms) `T_center` | `625.38 K` | `621.96 K` | `3.42 K` |
| Case 3 (MoSe2, 300 us) `T_hole_mean` | `488.16 K` | `485.01 K` | `0.65%` |
| Case 3 (MoSe2, 300 us) `T_center` | `568.42 K` | `565.13 K` | `3.29 K` |
| Case 3 (MoSe2, 300 us) `dT_center_to_rim` | `153.72 K` | `158.06 K` | `2.82%` |
| Ratio `R_hole_mean = dT(300us)/dT(10ms)` | `0.7695` | `0.7669` | `0.0026` |
| Ratio `R_center = dT(300us)/dT(10ms)` | `0.8260` | `0.8246` | `0.0014` |

## Key Independent Audit Benchmarks

- **2D Elliptical Gaussian Overlap:** `f_hole = 0.14926497` (abs diff vs. `results/` = `8.33e-17`), `f_web = 0.745669`, `f_neighbors = 0.105066`.
- **Coherent 2x2 Abeles TMM (785 nm, 40 deg, unpolarized):** suspended `WSex/Gr = 0.07273` (on 200 nm SiNx `0.07268`), suspended `WSex/MoSe2 = 0.10605` (on 200 nm SiNx `0.10650`); max diff vs. `theory/parameters_table.json` = `2.00e-05`.
- **77 K CW MoSe2 EELS Calibration:** independent vibronic inversion reproduces OLS slope `17.8752 K/mW` and origin-constrained slope `16.6498 K/mW` (vs. published `~17 K/mW`); independent unfitted FVM CW slope `65.638 K/mW` agrees within `1.93%` (`eta_deliv = 0.2590` vs. `0.2641`).

## Final Verdict

All 8 independent verification checks passed (`ALL_PASS`, 8/8) with zero unresolved discrepancies across optics, coherent TMM absorptance, analytical single-mode/multi-mode thresholds, CW 77 K EELS vibronic calibration, radial FVM transient PDE benchmarks, time-series and sweep CSV integrity, SI dimensional audit, and experimental movie frame-map alignment.
