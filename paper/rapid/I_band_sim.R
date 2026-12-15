## Experiment I: continuous sensitive attribute, band types compared (riskutility >= 0.3.0)
## DGP of Section 6 / Appendix (n = 1000, CART release, rf attacker). Targets income, log income
## (same data, target logged before release and attack: invariance check) and health_score;
## all other variables known to the attacker. A second sample of the same DGP (seed 9025 + sim),
## not used for the release, gives the held-out RAPID and Delta = RAPID - held-out RAPID.
## Band types and their calibration: band_types.R.
## Usage (from repo root):
##   Rscript paper/rapid/I_band_sim.R [reps] [cores] [pkg_path|-] [kappas] [n]
args <- commandArgs(trailingOnly = TRUE)
reps  <- if (length(args) >= 1) as.integer(args[1]) else 2L
cores <- if (length(args) >= 2) as.integer(args[2]) else 1L
pkg   <- if (length(args) >= 3 && nzchar(args[3]) && args[3] != "-") args[3] else NA
kappas <- if (length(args) >= 4 && args[4] != "-") as.numeric(strsplit(args[4], ",")[[1]]) else
  c(0, 1, 2, 5, 10, 20, 50, 100)
n <- if (length(args) >= 5) as.integer(args[5]) else 1000L
if (!is.na(pkg)) {
  suppressPackageStartupMessages({library(synthpop); devtools::load_all(pkg, quiet = TRUE)})
} else suppressPackageStartupMessages({library(riskutility); library(synthpop)})
stopifnot(utils::packageVersion("riskutility") >= "0.3.0")
here <- function(...) file.path("paper/rapid", ...)
source(here("simulate_microdata.R")); source(here("band_types.R"))

targets <- c("income", "logincome", "health_score")

one <- function(job) {
  k <- job$kappa; sim <- job$sim
  o <- simulate_microdata(n = n, dep = k, seed = 2025 + sim)
  h <- simulate_microdata(n = n, dep = k, seed = 9025 + sim)
  s <- syn(o, method = "cart", print.flag = FALSE, seed = 2025 + sim + 1000)$syn
  out <- list()
  for (tv in targets) {
    oo <- o; ss <- s; hh <- h; col <- tv
    if (tv == "logincome") {
      col <- "income"; oo$income <- log(o$income); ss$income <- log(s$income)
      hh$income <- log(h$income)
    }
    qi <- setdiff(names(o), col)
    rules <- band_rules(oo[[col]])
    for (rn in names(rules)) {
      r <- suppressWarnings(do.call(rapid, c(list(X = oo, Y = ss, key_vars = qi,
                                                   target_var = col, model_type = "rf",
                                                   seed = sim, holdout = hh), rules[[rn]])))
      rec <- r$records
      out[[length(out) + 1]] <- data.frame(
        kappa = k, sim = sim, n = n, target = tv, rule = rn,
        eps = if (is.null(rules[[rn]]$num_epsilon)) NA else rules[[rn]]$num_epsilon,
        rapid = r$rapid, chance = r$chance, excess = r$excess,
        rapid_hold = r$holdout$rapid, chance_hold = r$holdout$chance,
        delta = r$release_specific, mean_b = mean(rec$b, na.rm = TRUE),
        cor = cor(rec$original_value, rec$predicted_value, use = "complete.obs"),
        flags_by_position(rec$original_value, rec$at_risk))
    }
  }
  do.call(rbind, out)
}

jobs <- expand.grid(sim = seq_len(reps), kappa = kappas)
jobs <- lapply(seq_len(nrow(jobs)), function(i) as.list(jobs[i, ]))
t0 <- Sys.time()
res <- parallel::mclapply(jobs, function(j) tryCatch(one(j), error = function(e) {
  message("kappa ", j$kappa, " sim ", j$sim, ": ", conditionMessage(e)); NULL }),
  mc.cores = cores, mc.preschedule = FALSE)
res <- do.call(rbind, res)
cat("minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n")
tag <- sprintf("I_band_sim_r%d%s", reps, if (n != 1000) paste0("_n", n) else "")
saveRDS(res, here("results", paste0(tag, ".rds")))
summ <- aggregate(cbind(rapid, chance, excess, rapid_hold, chance_hold, delta, mean_b, pos1, pos2,
                        pos3, pos4, pos5) ~ target + rule + kappa, data = res, FUN = mean)
summ <- summ[order(summ$rule, summ$target, summ$kappa), ]
write.csv(summ, here("results", paste0(tag, ".csv")), row.names = FALSE)
print(summ[, 1:9], digits = 3, row.names = FALSE)
