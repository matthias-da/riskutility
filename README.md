<!--
SPDX-FileCopyrightText: 2024-2026 Matthias Templ and riskutility contributors
SPDX-License-Identifier: GPL-3.0-only
-->

# riskutility

Risk and utility measurement for anonymized and synthetic data.

## Installation

```r
# Released version from CRAN
install.packages("riskutility")

# Development version from GitHub
devtools::install_github("matthias-da/riskutility")
```

A seeded demo on simulated data runs with one command, see
[Reproduce the health-twin demo](#reproduce-the-health-twin-demo).

## Overview

The `riskutility` package provides comprehensive methods to measure disclosure risk and data utility for anonymized and synthetic data. It is designed to work standalone or integrated with the `simPop` package's S4 class structure.

## Disclosure Risk Metrics

### Attribution-Based Measures (CAP Family)

These metrics measure the probability that an adversary can correctly infer a sensitive target
variable (`target_var`) from quasi-identifiers (`key_vars`).

| Function | Description |
|----------|-------------|
| `dcap()` | Correct Attribution Probability; reports the raw mean CAP and the differential CAP (mean CAP minus baseline) |
| `tcap()` | Targeted CAP - per-record attribution probability with risk categories |
| `weap()` | Within Equivalence Class Attribution Probability - identifies risky synthetic records |
| `disco()` | Disclosive in Synthetic Correct Original - counts records leaking original information |

```r
# Example: Compute DCAP
result <- dcap(original_data, synthetic_data,
               key_vars = c("age", "gender", "region"),
               target_var = "income")
print(result)
summary(result)
plot(result)
```

### Distance-Based Measures (Holdout Method)

These metrics detect memorization by comparing distances to training vs. holdout data.

| Function | Description |
|----------|-------------|
| `dcr()` | Distance to Closest Record - detects if synthetic is too close to training |
| `nndr()` | Nearest Neighbor Distance Ratio - detects suspicious proximity patterns |
| `ims()` | Identical Match Share - percentage of exact copies |
| `repu()` | Replicated Uniques - copies of unique (singleton) training records |

```r
# Example: Compute DCR with holdout
result <- dcr(training_data, synthetic_data,
              holdout = holdout_data)
print(result)
# Or with automatic holdout split:
result <- dcr(original_data, synthetic_data,
              holdout_fraction = 0.5, seed = 42)
```

### ML-Based Measure (RAPID)

`rapid()` fits an attacker model on the synthetic data (random forest by default; also `lm`,
`cart`, `gbm`, `logit`, `lookup` or a user-defined learner) and applies it to the original
records. A record is at risk when the attacker gains clearly over the marginal baseline of its
target. Every result reports the chance level and the excess over it.

```r
r <- rapid(original_data, synthetic_data,
           key_vars = c("age", "gender", "region"),
           target_var = "income", seed = 1)
r                                         # RAPID, chance level, excess
confint(r)                                # interval for RAPID
head(as.data.frame(r, at_risk_only = TRUE))   # the records at risk
rapid_test(r, seed = 1)                   # permutation test against chance
```

Companions are `rapid_test()` (permutation test), `rapid_threshold_select()`,
`rapid_qi_contribution()`, `rapid_synthesizer_cv()` and `rapid_suite()` (worst case over several
attackers). See `vignette("rapid", package = "riskutility")`.

### Classical SDC Privacy Models

| Function | Description |
|----------|-------------|
| `kanonymity()` | k-anonymity assessment |
| `ldiversity()` | l-diversity (distinct / entropy / recursive) |
| `tcloseness()` | t-closeness (EMD) |
| `suda()` | Special Uniques Detection Algorithm |
| `individual_risk()` | Individual re-identification risk |
| `population_uniqueness()` | Population uniqueness (Pitman / Zayatz / SNB) |
| `epsilon_identifiability()` | Epsilon-identifiability (distance-entropy) |
| `delta_presence()` | delta-presence (membership bounds) |
| `hitting_rate()` | Hitting rate |
| `singling_out()`, `linkability()` | GDPR / WP216 anonymization criteria |
| `attacker_risk()` | Prosecutor / journalist / marketer models |
| `drisk()` | Distance-based record-linkage risk (dRisk / dRiskRMD) |

### Record Linkage Risk

`recordLinkage()` estimates re-identification risk via record linkage with eight
methods (deterministic, probabilistic / Fellegi-Sunter, PRAM, predictive, random
forest, RBRL, robust Mahalanobis, autoencoder embedding) and three matching modes
(independent, bijective / GDBRL, optimal transport).

### Membership Inference

| Function | Description |
|----------|-------------|
| `domias()` | DOMIAS density-ratio membership inference |
| `nnaa()` | Nearest-neighbour adversarial accuracy |
| `mia_classifier()` | Classifier-based membership inference |

### Comprehensive Report

`disclosure_report()` runs a configurable battery of the above measures and
returns a single triaged risk report.

### Information-Theoretic Measures

| Function | Description |
|----------|-------------|
| `mutualInformation()` | Mutual information between variables |
| `max_info_leakage()` | Maximum information leakage measure |
| `information_surprisal()` | Information surprisal metric |
| `positive_information_disclosure()` | Positive information disclosure |
| `privacy_score()` | Overall privacy score |
| `systemAnonymityLevel()` | System anonymity level |

### Entropy Measures

| Function | Description |
|----------|-------------|
| `KLDiv()` / `KLDiv_bayes()` | Kullback-Leibler divergence |
| `JSDiv()` / `JSDiv_bayes()` | Jensen-Shannon divergence |
| `MaxEntropy()` | Maximum entropy |
| `MinEntropy()` | Minimum entropy |
| `RenyiEntropy()` | Renyi entropy |
| `ConditionalEntropy()` | Conditional entropy |
| `CumulativeEntropy()` | Cumulative entropy |
| `NormalizedEntropy()` | Normalized entropy |

## Utility Metrics

### Distribution Comparison

| Function | Description |
|----------|-------------|
| `compare_distributions_cont()` | Compare continuous distributions |
| `compare_histograms()` | Visual histogram comparison |
| `compare_boxplots()` | Boxplot comparison |
| `compare_ks_test()` | Kolmogorov-Smirnov test |
| `compare_wasserstein()` | Wasserstein distance |
| `compare_chisq_gof()` | Chi-squared goodness of fit |
| `compare_means_frequencies()` | Compare means and frequencies |

### Multivariate Comparison

| Function | Description |
|----------|-------------|
| `compare_multivariate_distribution()` | Multivariate distribution comparison |
| `compare_multivariate_summary_statistics()` | Summary statistics comparison |
| `compare_correlation_matrices()` | Correlation matrix comparison |
| `compare_pca()` | PCA-based comparison |
| `compare_embedding()` | Embedding-based comparison (t-SNE, UMAP) |

### Model-Based Utility

| Function | Description |
|----------|-------------|
| `propscore()` | Propensity score utility measure |
| `compare_model_performance()` | Compare predictive model performance |
| `compare_feature_importance()` | Compare feature importance |

### Distance, Fidelity & Downstream Measures

| Function | Description |
|----------|-------------|
| `pMSE()`, `specks()` | Propensity-score utility (pMSE, SPECKS) |
| `hellinger()`, `energy_distance()`, `mmd()` | Distributional distances |
| `copula_fidelity()`, `tail_fidelity()`, `contingency_fidelity()` | Dependence & tail fidelity |
| `tstr()` | Train on synthetic, test on real (downstream ML) |
| `regression_fidelity()` | Regression-coefficient fidelity |
| `subgroup_utility()` | Stratified utility across subgroups |
| `ci_proximity()` | Confidence-interval proximity |

### Multivariate Risk-Utility Map

`rumap()` combines any set of risk and utility measures into a normalized
multivariate Risk-Utility map with Pareto-frontier identification and seven
visualizations (scatter, heatmap, dot plot, parallel coordinates, radial, PCA
biplot, blockwise PCA).

### Other Utility Functions

| Function | Description |
|----------|-------------|
| `compare_missing_values()` | Compare missing value patterns |
| `compare_outliers()` | Compare outlier patterns |
| `ci_overlap()` | Confidence interval overlap |
| `gower()` | Gower distance computation |
| `mqs()` | Multivariate quality score |
| `densitydiff_1d_num()` | 1D density difference (numerical) |
| `densitydiff_kl_num()` | KL-based density difference |
| `densitydiff_pca()` | PCA-based density difference |

### Evaluation Statistics

| Function | Description |
|----------|-------------|
| `mae()` | Mean Absolute Error |
| `mse()` | Mean Squared Error |
| `rmse()` | Root Mean Squared Error |
| `mape()` | Mean Absolute Percentage Error |
| `ait()` | Average Information Transfer |

## Quick Start Example

```r
library(riskutility)

# Load or create your data
data(eusilc13puf, package = "simPop")
d <- eusilc13puf[, c("age", "rb090", "db040", "pb220a", "hgrossIncome")]
d$age <- as.numeric(as.character(d$age))
original <- d[complete.cases(d), ][1:500, ]

# Create synthetic data (example: shuffle the sensitive variable)
set.seed(1)
synthetic <- original
synthetic$pb220a <- sample(synthetic$pb220a)

# Define quasi-identifiers and target
key_vars <- c("age", "rb090", "db040")
target_var <- "pb220a"

# === Disclosure Risk Assessment ===

# 1. Attribution probability
dcap_result <- dcap(original, synthetic, key_vars, target_var)
print(dcap_result)

# 2. Attribute inference by a model, with its chance level
rapid_result <- rapid(original, synthetic, key_vars, target_var, seed = 1)
print(rapid_result)

# 3. Distance-based privacy check
dcr_result <- dcr(original, synthetic, holdout_fraction = 0.5, seed = 123)
print(dcr_result)

# 4. Check for exact copies
ims_result <- ims(original, synthetic)
print(ims_result)

# === Utility Assessment ===

# 5. Propensity score
ps_result <- propscore(original, synthetic, na = "remove")
print(ps_result)

# 6. Distribution comparison
compare_histograms(original, synthetic, num_var = "hgrossIncome", cat_vars = "rb090")
```

## Interpretation Guide

### DCAP/TCAP
- **DCAP close to baseline**: Low risk - synthetic doesn't leak target info
- **DCAP >> baseline**: Elevated risk - better-than-random inference possible
- **Risk ratio > 1.5**: Generally considered elevated risk

### DCR (Distance to Closest Record)
- **DCR ratio ~ 1.0**: Good privacy - synthetic equally distant from train/holdout
- **DCR ratio < 0.9**: Privacy concern - synthetic too close to training
- **DCR share ~ 50%**: Ideal - half closer to train, half to holdout

### NNDR (Nearest Neighbor Distance Ratio)
- **NNDR ~ 1**: Good - nearest neighbors similarly distant
- **NNDR ~ 0**: Suspicious - one neighbor much closer (potential copy)
- **Many NNDR < 0.1**: Privacy concern

### IMS (Identical Match Share)
- **IMS = 0%**: Ideal - no exact copies
- **IMS < 1%**: Acceptable - likely coincidental
- **IMS > 5%**: Serious concern - significant copying

## References

- Taub, J., Elliot, M., Pampaka, M., & Smith, D. (2018). Differential Correct Attribution Probability for Synthetic Data: An Exploration. *Privacy in Statistical Databases*, 122-137.
- Templ, M. (2017). Statistical Disclosure Control for Microdata: Methods and Applications in R. *Springer International Publishing*.
- MOSTLY AI (2024). Synthetic Data Quality Metrics (docs.mostly.ai).

## Status

The package is on CRAN (<https://CRAN.R-project.org/package=riskutility>). It covers attribution
(CAP/TCAP/WEAP/DiSCO), ML-based (RAPID), distance-based (DCR/NNDR/IMS),
membership inference (DOMIAS/NNAA/MIA), classical SDC privacy models, record
linkage, a comprehensive `disclosure_report()`, a broad set of utility measures,
and the `rumap()` multivariate Risk-Utility map. See `NEWS.md` for the full
inventory and the package vignettes for worked examples.

Possible future directions include dedicated inferential-disclosure attacks and
longitudinal-data metrics.

## Reproduce the health-twin demo

`reproduce/` contains a small, seeded demo on simulated data only. It
simulates a synthetic health population (age, sex, BMI, activity level,
HbA1c, diabetes diagnosis) and picks one person. Three recipients each
receive a synthpop release of a sample that contains this person. The
script then runs `rapid()` on every release, with the diagnosis as the
sensitive variable, and builds a per-person ledger of that person's
record-level RAPID result across the releases. One command, run from the
repository root, restores the pinned dependencies (`reproduce/renv.lock`,
from a dated CRAN snapshot of the Posit Public Package Manager, no paid
licence), builds and installs riskutility from the
checkout, and runs the demo:

```sh
Rscript reproduce/run.R
```

It prints the ledger and writes `reproduce/output/ledger.csv`. The committed
copy of that file is the reference output. The run takes about one minute
once the packages are in the renv cache.

The demo shows what the package computes today: the record-level RAPID
result of one person in each release. An account that sums per-release
log-odds gains over the yearly releases of one data holder is planned work
and not part of this demo.

## License

GPL-3.0-only. Licence information follows the REUSE specification: SPDX
header comments in the files, `REUSE.toml` for files that cannot carry a
comment, licence texts in `LICENSES/`.

## Author

Matthias Templ
