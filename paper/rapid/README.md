# Replication scripts: RAPID (EPJ Data Science, revision 1)

Scripts for the revision of *RAPID: Risk of Attribute Prediction-Induced Disclosure* (Templ, Thees,
Müller): the motivating example (Section 1.6), the main results for UCI Adult (Section 5, Table 2,
Figure 4), the attack scenarios and the risk contribution of each quasi-identifier (Section 5.1,
Table 3, Figure 5), anonymization schemes, held-out records and Anonymeter (Section 5.2, Table 4,
Figure 6),
the simulation study (Sections 6.1 to 6.3, Figures 7 and 8), the permutation-null and
threshold-selection checks, and the baseline-normalized measure for continuous attributes
(Sections 2.3, 5.2 and 6.4, Table 5, Figures 3 and 9).

Run all scripts from the root of this repository. The UCI Adult data are downloaded on first use
into `paper/rapid/data/` (not version-controlled).

| Step | Script | Output |
|---|---|---|
| Section 1.6, economic status in the motivating example | `Q_eusilc_example.R` | `results/Q_eusilc_example.csv` |
| Section 1.6, income in the motivating example | `J_band_examples.R eusilc` | `results/J_eusilc.csv` |
| Table 2, Figure 4, attacker comparison and RAPID by class (Section 5) | `M_adult_main.R` | `results/M_table2.csv`, `results/M_summary.csv`, `results/M_adult_main.rds`, `results/plot_rapid_curve_quantile_1000.pdf` |
| Table 3 | `B_threat_models.R` | `results/B_summary.csv` |
| Table 4, step 1 | `A1_prepare.R` | train/held-out split, CART releases |
| Table 4, step 2 | `A2_mst_anonymeter.py mst`, then `A2_mst_anonymeter.py anonymeter` (to reproduce the paper, unpack `results/A_mst_releases.tar.gz` in place of step `mst`, see Reproducibility) | MST releases, `results/A_anonymeter.csv` |
| Table 4, step 3 | `A3_evaluate.R` | `results/A_summary.csv` |
| Figure 5 | `G_qi_contribution.R`, then `G_plot.R` | `results/G_qi_contribution_summary.csv`, `results/plot_adult_qi_contribution.pdf` |
| Null columns of Tables 3 and 4 | `E_nulls.R` (release 1), `E3_nulls_scenarios.R` (all releases of Table 3), `E2_nulls_releases.R` (all releases of Table 4, columns null and excess) | `results/E_nulls.rds`, `results/E3_nulls_scenarios.csv`, `results/E2_nulls_releases.csv` |
| Repeated estimate of Delta (Section 5.2) | `H_delta_cv.R 20 - base`, then `H_delta_cv.R 20 - mst1000` and likewise `mst10`, `mst1`, `mst0.1` (calls `H_mst_fold.py`) | `results/H_delta_cv_r20.csv`, `results/H_delta_cv_r20_mst<epsilon>.csv` |
| Difference in mean confidence for a single release, adjusted for a conditional baseline (Section 5.2) | `T_covariate_delta.R releases` (after Table 4, steps 1 and 2), `T_covariate_delta.R splits 1 10`, then `T_covariate_delta.R summary` | `results/T_releases.csv`, `results/T_splits.csv` |
| Figure 6 (design of the comparisons in Section 5.2, schematic, no data) | `U_design_figure.R` | `results/plot_delta_design.pdf` |
| Checks for Section 5.2 (lookup attacker, area under the ROC curve, Delta by class) | `N_adult_checks.R` (after Table 4, steps 1 and 2, and `H_delta_cv.R 20 - base`) | `results/N_adult_checks.csv` |
| Section 5.2, continuous attribute (age), and Section 7.3 (capital gain) | `J_band_examples.R adult` (after Table 4, steps 1 and 2), then `J_CV_SCALE=normal J_band_examples.R cv` | `results/J_adult_summary.csv`, `results/J_cv_age_normal_r10.csv` |
| Figure 7 and the curves of Sections 6.1 and 6.2 (dependency strength, threshold) | `R_sim_figure6.R` | `results/R_dependency.csv`, `results/R_threshold.csv`, `results/plot_sim1_and_sim2_combined.pdf` |
| Section 6.1, attacker knowledge | `C_simulation.R` | `results/C_simulation.rds` |
| Sections 6.1 and 6.3, permutation null by dependence and flagged records | `O_sim_checks.R` | `results/O_null_by_kappa.csv`, `results/O_flag_share.csv`, `results/O_sim_checks.rds` |
| Figure 8 | `P_flag_share.R` (after `O_sim_checks.R`) | `results/plot_sim3_flag_share.pdf` |
| Table 5 and Section 6.4 (continuous attributes, band scales) | `I_band_sim.R 20` (needs `band_types.R`) | `results/I_band_sim_r20.csv` |
| Same design with n = 200 (not reported in the paper) | `I_band_sim.R 20 - - - 200` | `results/I_band_sim_r20_n200.csv` |
| Section 6.4, width curve and permutation tests | `J_band_examples.R extras - - 199` | `results/J_extras.rds` |
| Ideal attacker (Sections 6.4 and 7.3) | `K_band_ideal.R` | `results/K_band_ideal.csv`, `results/K_band_ideal_part2.csv` |
| Figure 3 (band rule, schematic) and Figure 9 (band scales, Appendix C) | `L_band_figures.R` (needs `band_types.R`) | `results/plot_band_anatomy.pdf`, `results/plot_band_scales.pdf`, `results/L_band_scales.csv` |
| Numerical checks of the propositions, theorems and the corollary (Section 3, Appendix A) | `S_theory_checks.R` | `results/S_theorem34.csv`, `results/S_exact.csv` |
| tau* (Section 7.4) | `F_threshold_select.R` | `results/F_threshold_select.rds` |
| By-class diagnostic | `D_null_check.R` | `results/D_null_check.rds` |

## Software

R: `riskutility` (>= 0.2.0; `G_qi_contribution.R` uses the paper's own loop, the same procedure is
`rapid_qi_contribution()` in the development version; `H_delta_cv.R` needs >= 0.3.0, the
development version, for `rapid_synthesizer_cv(paired = TRUE)`, and so do `I_band_sim.R`,
`J_band_examples.R` and `K_band_ideal.R` for the band rule and `M_adult_main.R` for gradient
boosting), `synthpop`, `ranger`, `xgboost`, `ggplot2`, and `laeken` for the `eusilc` data. RAPID as
defined in the paper uses `cat_eval_method = "RCS_marginal"` (see `common.R`).

Python 3.11 for step 2 of Table 4 and for `H_mst_fold.py`:
`pip install smartnoise-synth anonymeter pandas scikit-learn`, then e.g.
`python -I paper/rapid/A2_mst_anonymeter.py mst`.

Versions behind the result files: R 4.5.2 on macOS 26 (arm64), `ranger` 0.18.0, `synthpop` 1.9-2,
`laeken` 0.5.3, `xgboost` 3.2.1.1, `riskutility` 0.2.0 (CRAN) and 0.3.0 (this repository).
Python 3.11.9, `smartnoise-synth` 1.0.8 with `mbi` 1.1.0 and `opendp` 0.14.2, `anonymeter` 1.1.0.

## Reproducibility

The files in `results/` were computed in the environment above: experiments B, C, F and G in
November 2026, the others between 13 and 25 December 2026. Where we repeated a run in this
environment (A3, J, M, O, Q, R), it reproduced the result file exactly. Two things limit this.

**MST.** `smartnoise-synth` draws the privacy noise of MST with the secure generator of OpenDP,
which cannot be seeded. The 20 MST releases behind Table 4 are therefore archived in
`results/A_mst_releases.tar.gz`. Unpack the archive into `paper/rapid/data/A/` in place of
`A2_mst_anonymeter.py mst`. `H_delta_cv.R` fits MST anew in every fold, so its MST results
(`results/H_delta_cv_r20_mst*.csv`) agree between runs only up to random variation.
`smartnoise-synth` 1.0.8 samples from the fitted model with a default (`method="round"` of `mbi`)
that couples variables through the record order. The scripts draw the records independently
(see the header of `A2_mst_anonymeter.py`).

**Platform.** Random forests of `ranger` with the same seed differ between platforms. A run of
experiments I to K on Linux (R 4.3.3, `ranger` 0.18.0, `synthpop` 1.9-3) in December 2026 gave
values that differ from the files in `results/` in the third decimal: by up to 0.007 in the RAPID
entries of Table 5 (0.013 in its spread columns) and by 0.002 in the age example of Section 5.2
(training RAPID of the raw data 0.2465 instead of 0.2489). The conclusions are the same.
`results/J_cv_age_r10.csv` (value band, not reported in the paper) stems from that run.
