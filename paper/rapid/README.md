# Replication scripts: RAPID (EPJ Data Science, revision 1)

Scripts for the analyses added in the revision of *RAPID: Risk of Attribute Prediction-Induced
Disclosure* (Templ, Thees, Müller): Sections 5.1 (alternative attack scenarios, Table 3, and
risk contribution of each quasi-identifier, Figure 5),
5.2 (anonymization schemes, held-out records and Anonymeter, Table 4), the attacker-knowledge run in
Section 6.1, the permutation-null and threshold-selection checks, and the baseline-normalized
measure for continuous attributes (Sections 2.3, 5.2 and 6.4, Table 5).

Run all scripts from the root of this repository. The UCI Adult data are downloaded on first use
into `paper/rapid/data/` (not version-controlled).

| Step | Script | Output |
|---|---|---|
| Table 3 | `B_threat_models.R` | `results/B_summary.csv` |
| Table 4, step 1 | `A1_prepare.R` | train/held-out split, CART releases |
| Table 4, step 2 | `A2_mst_anonymeter.py mst`, then `A2_mst_anonymeter.py anonymeter` | MST releases, `results/A_anonymeter.csv` |
| Table 4, step 3 | `A3_evaluate.R` | `results/A_summary.csv` |
| Figure 5 | `G_qi_contribution.R`, then `G_plot.R` | `results/G_qi_contribution_summary.csv`, `results/plot_adult_qi_contribution.pdf` |
| Null columns of Tables 3 and 4 | `E_nulls.R` | `results/E_nulls.rds` |
| Section 6.1 | `C_simulation.R` | `results/C_simulation.rds` |
| tau* (Section 7.3) | `F_threshold_select.R` | `results/F_threshold_select.rds` |
| By-class diagnostic | `D_null_check.R` | `results/D_null_check.rds` |
| Repeated estimate of Delta (Section 5.2) | `H_delta_cv.R 20 - base`, then `H_delta_cv.R 10 - mst` (calls `H_mst_fold.py`) | `results/H_delta_cv_r20.csv`, `results/H_delta_cv_r10_mst.csv` |
| Table 5 and Section 6.4 (continuous attributes, band scales) | `I_band_sim.R 20` (needs `band_types.R`) | `results/I_band_sim_r20.csv` |
| Section 6.4, width curve and permutation tests | `J_band_examples.R extras - - 199` | `results/J_extras.rds` |
| Section 5.2, continuous attribute (age) | `J_band_examples.R adult` (after Table 4, steps 1 and 2), then `J_CV_SCALE=normal J_band_examples.R cv` | `results/J_adult_summary.csv`, `results/J_cv_age_normal_r10.csv` |
| Section 1.6, income in the motivating example | `J_band_examples.R eusilc` | `results/J_eusilc.csv` |
| Ideal attacker (Sections 6.4 and 7.3) | `K_band_ideal.R` | `results/K_band_ideal.csv`, `results/K_band_ideal_part2.csv` |
| Figure 3 (band rule, schematic) and Figure 8 (band scales, Appendix C) | `L_band_figures.R` (needs `band_types.R`) | `results/plot_band_anatomy.pdf`, `results/plot_band_scales.pdf`, `results/L_band_scales.csv` |

R: `riskutility` (>= 0.2.0; `G_qi_contribution.R` uses the paper's own loop, the same procedure is
`rapid_qi_contribution()` in the development version; `H_delta_cv.R` needs >= 0.3.0, the
development version, for `rapid_synthesizer_cv(paired = TRUE)`, and so do `I_band_sim.R`,
`J_band_examples.R` and `K_band_ideal.R` for the band rule), `synthpop`, `ranger`, `ggplot2`, and
`laeken` for the `eusilc` data. RAPID as defined in the paper uses
`cat_eval_method = "RCS_marginal"` (see `common.R`).

Python 3.11 for step 2:
`pip install smartnoise-synth anonymeter pandas scikit-learn`, then e.g.
`python -I paper/rapid/A2_mst_anonymeter.py mst`.
