## Permutation-null means (fixed model, Algorithm 2, B = 199) of held-out RAPID for every release
## of Table 4. E_nulls.R covers release 1 of each scheme only. The excess column of Table 4 is the
## mean over releases of held-out RAPID minus its null, so it needs the null of every release.
source("paper/rapid/common.R")
train <- read.csv(here("data", "A", "train.csv"), stringsAsFactors = TRUE)
hold  <- read.csv(here("data", "A", "holdout.csv"), stringsAsFactors = TRUE)
align <- function(s) { for (v in names(train)) if (is.factor(train[[v]]))
  s[[v]] <- factor(as.character(s[[v]]), levels = levels(train[[v]])); s[names(train)] }
qi <- setdiff(names(train), "income")

files <- list.files(here("data", "A"), pattern = "^syn_.*\\.csv$", full.names = TRUE)
res <- do.call(rbind, lapply(files, function(f) {
  rel <- sub("^syn_(.*)\\.csv$", "\\1", basename(f)); cat(rel, "\n")
  s <- align(read.csv(f, stringsAsFactors = TRUE))
  t <- rapid_test(original_data = hold, synthetic_data = s, quasi_identifiers = qi,
                  sensitive_attribute = "income", model_type = "rf", cat_tau = 0.3,
                  cat_eval_method = "RCS_marginal", n_permutations = 199, seed = 1)
  obs <- if (!is.null(t$statistic)) t$statistic else t$rapid
  data.frame(release = rel, scheme = sub("_[0-9]+$", "", rel), rapid_hold = obs,
             null = mean(t$null_distribution), p = t$p_value)
}))
res$excess <- res$rapid_hold - res$null
saveRDS(res, here("results", "E2_nulls_releases.rds"))
write.csv(res, here("results", "E2_nulls_releases.csv"), row.names = FALSE)
summ <- aggregate(cbind(rapid_hold, null, excess) ~ scheme, data = res, FUN = mean)
rng  <- aggregate(excess ~ scheme, data = res, FUN = range)
print(res, digits = 3); print(summ, digits = 3); print(rng, digits = 3)
cat("riskutility", as.character(packageVersion("riskutility")), "\n")
