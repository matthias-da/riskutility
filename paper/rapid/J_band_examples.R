## Experiment J: band rule for continuous targets on real data (riskutility >= 0.3.0)
## part adult : UCI Adult, targets age, hours.per.week (ties) and capital.gain (point mass at 0),
##              all band types of band_types.R, all other variables known (incl.
##              income), training/held-out split and releases of Experiment A (raw = training
##              data, CART 1-5, MST at epsilon 10, 1, 0.1). Rules point / value band / normal band.
## part cv    : repeated paired estimate of Delta (as Experiment H) for target age; value band
##              (10 %) or, with J_CV_SCALE=normal, the normal-score band.
## part eusilc: motivating example, eusilc (laeken), employee cash income py010n > 0,
##              synthpop CART release, rf attacker.
## part extras: width curve (normal scale), permutation test and invariance under log for the
##              simulation design of Section 6 (kappa = 0 and 10, target income).
## Usage (from repo root):
##   Rscript paper/rapid/J_band_examples.R part [cores] [pkg_path|-] [repeats]
args <- commandArgs(trailingOnly = TRUE)
part  <- if (length(args) >= 1) args[1] else "extras"
cores <- if (length(args) >= 2) as.integer(args[2]) else 1L
pkg   <- if (length(args) >= 3 && nzchar(args[3]) && args[3] != "-") args[3] else NA
repeats <- if (length(args) >= 4) as.integer(args[4]) else 10L  # also permutations of part extras
n_test <- if (part == "extras" && length(args) >= 4) repeats else 199L
if (!is.na(pkg)) {
  suppressPackageStartupMessages({library(synthpop); devtools::load_all(pkg, quiet = TRUE)})
} else suppressPackageStartupMessages({library(riskutility); library(synthpop)})
stopifnot(utils::packageVersion("riskutility") >= "0.3.0")
here <- function(...) file.path("paper/rapid", ...)

source(here("band_types.R"))
row_of <- function(r, ...) data.frame(..., rapid = r$rapid, chance = r$chance, excess = r$excess,
  rapid_hold = if (is.null(r$holdout)) NA else r$holdout$rapid,
  chance_hold = if (is.null(r$holdout)) NA else r$holdout$chance,
  delta = if (is.null(r$release_specific)) NA else r$release_specific,
  mean_b = mean(r$records$b, na.rm = TRUE))
fit <- function(X, Y, qi, tv, rule, seed = 1, ...)
  suppressWarnings(do.call(rapid, c(list(X = X, Y = Y, key_vars = qi, target_var = tv,
                                         model_type = "rf", seed = seed, ...), rule)))

if (part == "adult") {
  train <- read.csv(here("data", "A", "train.csv"), stringsAsFactors = TRUE)
  hold  <- read.csv(here("data", "A", "holdout.csv"), stringsAsFactors = TRUE)
  # held-out records with a level that the training data do not contain cannot be scored
  ok <- Reduce(`&`, lapply(names(train), function(v) if (is.factor(train[[v]]))
    as.character(hold[[v]]) %in% levels(train[[v]]) else rep(TRUE, nrow(hold))))
  cat("held-out records dropped (unseen level):", sum(!ok), "\n")
  hold <- droplevels(hold[ok, ])
  align <- function(s) { for (v in names(train)) if (is.factor(train[[v]]))
    s[[v]] <- factor(as.character(s[[v]]), levels = levels(train[[v]])); s[names(train)] }
  files <- list.files(here("data", "A"), pattern = "^syn_.*\\.csv$", full.names = TRUE)
  nsub <- as.integer(Sys.getenv("J_NSUB", "0"))  # test runs only
  if (nsub > 0) { train <- train[seq_len(nsub), ]; hold <- hold[seq_len(nsub), ]; files <- files[c(1, 6)] }
  rel <- c(list(raw = train), setNames(lapply(files, function(f)
    align(read.csv(f, stringsAsFactors = TRUE))), sub("^syn_(.*)\\.csv$", "\\1", basename(files))))
  tgts <- c("age", "hours.per.week", "capital.gain")
  rl <- setNames(lapply(tgts, function(t) band_rules(train[[t]])), tgts)
  jobs <- do.call(rbind, lapply(tgts, function(t) expand.grid(release = names(rel), target = t,
                      rule = names(rl[[t]]), stringsAsFactors = FALSE)))
  res <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
    j <- jobs[i, ]; qi <- setdiff(names(train), j$target)
    r <- fit(train, rel[[j$release]], qi, j$target, rl[[j$target]][[j$rule]], holdout = hold)
    cbind(row_of(r, release = j$release, scheme = sub("_[0-9]+$", "", j$release),
                 target = j$target, rule = j$rule),
          flags_by_position(r$records$original_value, r$records$at_risk))
  }, mc.cores = cores, mc.preschedule = FALSE)
  res <- do.call(rbind, res[vapply(res, is.data.frame, logical(1))])
  saveRDS(res, here("results", "J_adult.rds"))
  summ <- aggregate(cbind(rapid, chance, excess, rapid_hold, delta, mean_b) ~
                      target + rule + scheme, data = res, FUN = mean)
  write.csv(summ, here("results", "J_adult_summary.csv"), row.names = FALSE)
  print(summ[order(summ$target, summ$rule, summ$scheme), ], digits = 3, row.names = FALSE)
}

if (part == "cv") {
  adult <- read.csv(here("data", "adult.csv"), stringsAsFactors = TRUE)
  synths <- list(raw = function(d) d,
                 cart = function(d, seed) synthpop::syn(d, method = "cart", m = 1, seed = seed,
                                                        print.flag = FALSE)$syn)
  cv_scale <- Sys.getenv("J_CV_SCALE", "value")  # "value" (10 %, default) or "normal"
  res <- parallel::mclapply(names(synths), function(nm) {
    cv <- rapid_synthesizer_cv(adult, synthesizer = synths[[nm]],
                               key_vars = setdiff(names(adult), "age"), target_var = "age",
                               k = 2, paired = TRUE, repeats = repeats, seed = 2026,
                               model_type = "rf", num_eval_method = "band",
                               num_band_scale = cv_scale, num_tau = 0.3)
    d <- cv$repetitions$release_specific
    data.frame(release = nm, repeats = repeats, rapid_in = cv$rapid_in, rapid_out = cv$rapid_out,
               delta = cv$release_specific, p_perm = as.numeric(cv$release_specific_p_perm),
               rep_min = min(d), rep_max = max(d))
  }, mc.cores = min(cores, 2), mc.preschedule = FALSE)
  res <- do.call(rbind, res)
  write.csv(res, here("results", sprintf("J_cv_age%s_r%d.csv",
            if (cv_scale == "value") "" else paste0("_", cv_scale), repeats)), row.names = FALSE)
  print(res, digits = 3)
}

if (part == "eusilc") {
  data(eusilc, package = "laeken")
  d <- subset(eusilc, !is.na(py010n) & py010n > 0,
              select = c(age, rb090, db040, hsize, pl030, pb220a, py010n))
  d <- droplevels(na.omit(d))
  s <- syn(d, method = "cart", m = 1, seed = 2026, print.flag = FALSE)$syn
  qi <- setdiff(names(d), "py010n")
  rl <- band_rules(d$py010n)
  res <- do.call(rbind, lapply(names(rl), function(rn) {
    r <- fit(d, s, qi, "py010n", rl[[rn]])
    cbind(row_of(r, n = nrow(d), rule = rn),
          flags_by_position(r$records$original_value, r$records$at_risk))
  }))
  write.csv(res, here("results", "J_eusilc.csv"), row.names = FALSE)
  print(res, digits = 3)
}

if (part == "extras") {
  source(here("simulate_microdata.R"))
  out <- list()
  for (k in c(0, 10)) {
    o <- simulate_microdata(n = 1000, dep = k, seed = 2026)
    rules <- band_rules(o$income)
    s <- syn(o, method = "cart", print.flag = FALSE, seed = 3026)$syn
    qi <- setdiff(names(o), "income")
    rn <- fit(o, s, qi, "income", rules$normal)
    wc <- as.data.frame(rapid_width_curve(rn))
    wc$kappa <- k; out[[paste0("width_k", k)]] <- wc
    rv <- fit(o, s, qi, "income", rules$pct10)
    wv <- as.data.frame(rapid_width_curve(rv))
    wv$kappa <- k; out[[paste0("width_value_k", k)]] <- wv
    for (rule in names(rules)) {
      tst <- suppressWarnings(do.call(rapid_test, c(list(X = o, Y = s, key_vars = qi,
        target_var = "income", model_type = "rf", n_permutations = n_test, seed = 1),
        rules[[rule]])))
      out[[paste0("test_", rule, "_k", k)]] <- data.frame(kappa = k, rule = rule,
        rapid = tst$rapid, chance = tst$chance, p = tst$p_value)
    }
    # invariance: normal band on income and on log income (same seed, same forest)
    ol <- o; sl <- s; ol$income <- log(o$income); sl$income <- log(s$income)
    out[[paste0("inv_k", k)]] <- data.frame(kappa = k,
      rapid_income = rn$rapid, rapid_logincome = fit(ol, sl, qi, "income", rules$normal)$rapid)
  }
  saveRDS(out, here("results", "J_extras.rds"))
  print(out, digits = 3)
}
