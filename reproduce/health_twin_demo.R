# SPDX-FileCopyrightText: 2026 Matthias Templ and riskutility contributors
# SPDX-License-Identifier: GPL-3.0-only

# Health-twin demo: one person, three synthetic releases, one RAPID ledger.
#
# A synthetic health population is simulated. One person (the "data subject")
# is picked. Three recipients each draw a sample that contains this person,
# synthesise it with synthpop, and receive only the synthetic release. For each
# release, riskutility::rapid() asks: trained on the synthetic release, how
# well does a model infer the person's diagnosis from age, sex, BMI and
# activity level? The record-level result for the data subject is collected
# in a per-person ledger.
#
# Run via `Rscript reproduce/run.R` from the repository root (pinned
# dependencies), or directly with `Rscript health_twin_demo.R` from inside
# reproduce/ if riskutility and synthpop are installed.
# Everything is simulated: no personal data is used.

suppressPackageStartupMessages({
  library(riskutility)
  library(synthpop)
})

out_dir <- "output"
dir.create(out_dir, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# (a) Synthetic health population
# ---------------------------------------------------------------------------
set.seed(20261215)
N <- 5000
age <- sample(18:90, N, replace = TRUE)
sex <- factor(sample(c("female", "male"), N, replace = TRUE))
bmi <- round(pmin(pmax(rnorm(N, 25 + 0.05 * (age - 50) +
                               0.8 * (sex == "male"), 4.5), 16), 50), 1)
p_low <- plogis(-1.2 + 0.03 * (age - 50) + 0.08 * (bmi - 25))
u <- runif(N)
activity <- factor(ifelse(u < p_low, "low",
                          ifelse(u < p_low + (1 - p_low) * 0.6,
                                 "moderate", "high")),
                   levels = c("low", "moderate", "high"))
# HbA1c in mmol/mol
hba1c <- round(36 + 0.12 * (age - 50) + 0.9 * (bmi - 25) +
                 4 * (activity == "low") - 2 * (activity == "high") +
                 rnorm(N, 0, 5))
diabetes <- factor(ifelse(runif(N) < plogis(-2.2 + 0.25 * (hba1c - 48)),
                          "yes", "no"), levels = c("no", "yes"))
population <- data.frame(person_id = seq_len(N), age, sex, bmi, activity,
                         hba1c, diabetes)

cat("Synthetic population:", N, "persons; diabetes prevalence",
    sprintf("%.1f%%\n", 100 * mean(population$diabetes == "yes")))

# ---------------------------------------------------------------------------
# (b) The data subject
# ---------------------------------------------------------------------------
candidates <- with(population, which(diabetes == "yes" & activity == "low" &
                                       age >= 55 & age <= 70))
target_id <- population$person_id[candidates[1]]
target <- population[target_id, ]
cat("\nData subject (person_id ", target_id, "):\n", sep = "")
print(target, row.names = FALSE)

# ---------------------------------------------------------------------------
# (c) + (d) Three recipients, three synthetic releases, three RAPID runs
# ---------------------------------------------------------------------------
recipients <- c("insurer", "research_lab", "fitness_app")
n_sample <- 800
key_vars <- c("age", "sex", "bmi", "activity")
target_var <- "diabetes"
release_vars <- c("age", "sex", "bmi", "activity", "hba1c", "diabetes")

ledger <- vector("list", length(recipients))
for (r in seq_along(recipients)) {
  others <- sample(setdiff(population$person_id, target_id), n_sample - 1)
  # The data subject is always row 1 of the recipient's original sample
  original <- population[c(target_id, others), release_vars]
  rownames(original) <- NULL

  syn_obj <- synthpop::syn(original, seed = 1000 + r, print.flag = FALSE)
  pair <- from_synthpop(syn_obj, original,
                        key_vars = key_vars, target_var = target_var)

  res <- rapid(pair, model_type = "rf", cat_eval_method = "RCS_conditional",
               cat_tau = 1, seed = 2000 + r)

  rec <- res$records[1, ]
  ledger[[r]] <- data.frame(
    release = r,
    recipient = recipients[r],
    n_released = nrow(syn_obj$syn),
    release_rapid = round(res$rapid, 3),
    true_diagnosis = as.character(rec[[target_var]]),
    predicted = rec$predicted_class,
    prob_true_class = round(rec$true_prob, 3),
    class_baseline = round(rec$baseline, 3),
    relative_score = round(rec$relative_score, 3),
    at_risk = rec$at_risk
  )
}
ledger <- do.call(rbind, ledger)
ledger$at_risk_so_far <- cumsum(ledger$at_risk) > 0
ledger$max_score_so_far <- cummax(ledger$relative_score)

# ---------------------------------------------------------------------------
# (e) The per-person ledger
# ---------------------------------------------------------------------------
cat("\nPer-person RAPID ledger for person_id ", target_id,
    " (sensitive variable: diabetes; RCS_conditional, tau = 1):\n", sep = "")
print(ledger, row.names = FALSE)

utils::write.csv(ledger, file.path(out_dir, "ledger.csv"), row.names = FALSE)
cat("\nLedger written to", file.path(normalizePath(out_dir), "ledger.csv"), "\n")
