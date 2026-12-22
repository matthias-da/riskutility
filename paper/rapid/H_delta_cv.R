## Experiment H: release-specific component Delta by repeated paired K-fold estimation
## (riskutility >= 0.3.0, rapid_synthesizer_cv(paired = TRUE)). Same attacker and RAPID
## definition as Table 4 (rf, RCS_marginal, tau = 0.3, full scenario, income). k = 2 gives
## training and held-out halves as in Table 4; every record is scored once as training and
## once as held-out record per repetition.
## Usage (from repo root): Rscript paper/rapid/H_delta_cv.R [repeats] [pkg_path] [set]
## set = base (raw, CART; default), mst (MST at epsilon 1000, 10, 1, 0.1 via H_mst_fold.py) or
## mst<epsilon>, e.g. mst10, for one level (to run the levels in parallel)
args <- commandArgs(trailingOnly = TRUE)
repeats <- if (length(args) >= 1) as.integer(args[1]) else 2L
pkg <- if (length(args) >= 2 && nzchar(args[2]) && args[2] != "-") args[2] else NA
set <- if (length(args) >= 3) args[3] else "base"
if (!is.na(pkg)) {
  suppressPackageStartupMessages({library(synthpop); devtools::load_all(pkg, quiet = TRUE)})
  here <- function(...) file.path("paper/rapid", ...)
  src <- readLines(here("common.R")); src <- src[!grepl("^suppressPackageStartupMessages", src)]
  eval(parse(text = src))
} else source("paper/rapid/common.R")
stopifnot(utils::packageVersion("riskutility") >= "0.3.0")

adult <- load_adult()
qi <- setdiff(names(adult), "income")
mst <- function(eps) function(d, seed) {
  fi <- tempfile(fileext = ".csv"); fo <- tempfile(fileext = ".csv")
  on.exit(unlink(c(fi, fo)))
  write.csv(d, fi, row.names = FALSE)
  st <- system2(path.expand("~/.venvs/rapid-epjds/bin/python"),
                c("-I", here("H_mst_fold.py"), fi, fo, eps, seed %% 2147483647))
  if (st != 0) stop("MST failed")
  s <- read.csv(fo, stringsAsFactors = FALSE)
  for (v in names(d)) if (is.factor(d[[v]]))
    s[[v]] <- factor(as.character(s[[v]]), levels = levels(d[[v]]))
  s[names(d)]
}
synths <- switch(set,
  base = list(
    raw  = function(d) d,
    cart = function(d, seed) synthpop::syn(d, method = "cart", m = 1, seed = seed,
                                           print.flag = FALSE)$syn),
  mst = list(mst1000 = mst(1000), mst10 = mst(10), mst1 = mst(1), mst0.1 = mst(0.1)),
  setNames(list(mst(as.numeric(sub("^mst", "", set)))), set))
th <- Sys.getenv("R_RANGER_NUM_THREADS", ""); if (nzchar(th)) options(ranger.num.threads = as.integer(th))

res <- lapply(names(synths), function(nm) {
  t0 <- Sys.time()
  cv <- rapid_synthesizer_cv(adult, synthesizer = synths[[nm]], key_vars = qi,
                             target_var = "income", k = 2, paired = TRUE,
                             repeats = repeats, seed = 2026,
                             model_type = "rf", cat_eval_method = "RCS_marginal",
                             cat_tau = 0.3)
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("%s: in %.3f out %.3f Delta %.4f se %.4f ci [%.4f, %.4f] p_wald %.4g p_perm %.4g (%.1f min)\n",
              nm, cv$rapid_in, cv$rapid_out, cv$release_specific, cv$release_specific_se,
              cv$release_specific_ci[1], cv$release_specific_ci[2], cv$release_specific_p,
              cv$release_specific_p_perm, mins))
  rep_tab <- cv$repetitions
  if (!is.null(rep_tab) && "release_specific" %in% names(rep_tab)) {
    d <- rep_tab$release_specific
    cat(sprintf("  per repetition: mean %.4f sd %.4f min %.4f max %.4f (n = %d)\n",
                mean(d), stats::sd(d), min(d), max(d), length(d)))
  }
  list(release = nm, cv = cv, minutes = mins)
})
out <- do.call(rbind, lapply(res, function(r) with(r$cv, data.frame(
  release = r$release, repeats = repeats, k = 2, rapid_in, rapid_out,
  delta = release_specific, se = release_specific_se,
  ci_lo = release_specific_ci[1], ci_hi = release_specific_ci[2],
  p_wald = release_specific_p, p_perm = as.numeric(release_specific_p_perm),
  delta_normalized = release_specific_normalized, minutes = r$minutes))))
print(out, digits = 3)
tag <- if (set == "base") "" else paste0("_", set)
saveRDS(res, here("results", sprintf("H_delta_cv_r%d%s.rds", repeats, tag)))
write.csv(out, here("results", sprintf("H_delta_cv_r%d%s.csv", repeats, tag)), row.names = FALSE)
