## Experiment T: participation-dependent component of a single release, with a conditional baseline
## as covariate. g = attacker's probability of the true class (random forest fitted to the release),
## b = the same probability from a random forest fitted to the original training half without the
## record (10-fold cross-validation; each held-out record is scored by one of the fold models).
## Estimate: mean(g - theta * b) on training records minus the same mean on held-out records, theta =
## pooled within-group regression slope. Standard error for the given release and fitted models.
## Usage (from repo root):
##   Rscript paper/rapid/T_covariate_delta.R releases          releases of Table 4
##   Rscript paper/rapid/T_covariate_delta.R splits <from> <to> repeated splits, raw and CART
##   Rscript paper/rapid/T_covariate_delta.R summary           combine and print
suppressPackageStartupMessages(library(ranger))
here <- function(...) file.path("paper/rapid", ...)
a <- commandArgs(TRUE); th <- as.integer(Sys.getenv("R_RANGER_NUM_THREADS", "2")); K <- 10
fit <- function(d, seed) ranger(income ~ ., d, probability = TRUE, num.trees = 500, seed = seed, num.threads = th)
ptrue <- function(m, d) { p <- predict(m, d, num.threads = th)$predictions; p[cbind(seq_len(nrow(d)), match(as.character(d$income), colnames(p)))] }
baseline <- function(o, h, seed) { set.seed(seed); fo <- sample(rep_len(1:K, nrow(o))); fh <- sample(rep_len(1:K, nrow(h))); bo <- numeric(nrow(o)); bh <- numeric(nrow(h))
  for (q in 1:K) { m <- fit(o[fo != q, ], seed + q); bo[fo == q] <- ptrue(m, o[fo == q, ]); bh[fh == q] <- ptrue(m, h[fh == q, ]) }; list(o = bo, h = bh) }
est <- function(s, o, h, b, seed) { m <- fit(s, seed); g <- ptrue(m, o); gh <- ptrue(m, h); cg <- c(g - mean(g), gh - mean(gh)); cb <- c(b$o - mean(b$o), b$h - mean(b$h)); theta <- sum(cg * cb) / sum(cb^2)
  one <- function(t) { d <- g - t * b$o; e <- gh - t * b$h; c(mean(d) - mean(e), sqrt(var(d) / length(d) + var(e) / length(e))) }
  p <- one(0); q <- one(theta); data.frame(diff = p[1], diff_se = p[2], adj = q[1], adj_se = q[2], theta = theta) }
if (a[1] == "releases") {
  o <- read.csv(here("data", "A", "train.csv"), stringsAsFactors = TRUE); al <- function(s) { for (v in names(o)) if (is.factor(o[[v]])) s[[v]] <- factor(as.character(s[[v]]), levels(o[[v]])); s[names(o)] }
  h <- al(read.csv(here("data", "A", "holdout.csv"), stringsAsFactors = TRUE)); b <- baseline(o, h, 100)
  rel <- sub("^syn_(.*)\\.csv$", "\\1", list.files(here("data", "A"), "^syn_.*\\.csv$"))
  r <- do.call(rbind, lapply(rel, function(z) data.frame(release = z, scheme = sub("_[0-9]+$", "", z), est(al(read.csv(here("data", "A", paste0("syn_", z, ".csv")), stringsAsFactors = TRUE)), o, h, b, 1))))
  write.csv(r, here("results", "T_releases.csv"), row.names = FALSE)
}
if (a[1] == "splits") {
  ad <- read.csv(here("data", "adult.csv"), stringsAsFactors = TRUE); n <- nrow(ad) %/% 2
  for (i in as.integer(a[2]):as.integer(a[3])) { set.seed(3000 + i); id <- sample(nrow(ad)); o <- ad[id[1:n], ]; h <- ad[id[n + 1:n], ]; rownames(o) <- rownames(h) <- NULL
    s <- synthpop::syn(o, method = "cart", m = 1, seed = 4000 + i, print.flag = FALSE)$syn; b <- baseline(o, h, 5000 + 100 * i)
    r <- rbind(data.frame(split = i, scheme = "original", est(o, o, h, b, i)), data.frame(split = i, scheme = "cart", est(s, o, h, b, i)))
    write.csv(r, here("results", sprintf("T_split_%02d.csv", i)), row.names = FALSE); cat("split", i, format(Sys.time(), "%H:%M:%S"), "\n") }
}
if (a[1] == "summary") {
  r <- read.csv(here("results", "T_releases.csv")); print(aggregate(cbind(diff, diff_se, adj, adj_se, theta) ~ scheme, r, mean), digits = 3)
  cat("largest |adj| / se among MST releases:", with(r[grepl("^mst", r$scheme), ], max(abs(adj / adj_se))), "\n")
  f <- list.files(here("results"), "^T_split_[0-9]+\\.csv$", full.names = TRUE)
  if (length(f)) { s <- do.call(rbind, lapply(f, read.csv)); write.csv(s, here("results", "T_splits.csv"), row.names = FALSE); unlink(f) } else s <- read.csv(here("results", "T_splits.csv"))
  for (z in unique(s$scheme)) { d <- s[s$scheme == z, ]; cat(sprintf("%s, %d splits: difference mean %.4f sd %.4f (mean se %.4f); adjusted mean %.4f sd %.4f (mean se %.4f), range %.4f to %.4f\n", z, nrow(d), mean(d$diff), sd(d$diff), mean(d$diff_se), mean(d$adj), sd(d$adj), mean(d$adj_se), min(d$adj), max(d$adj))) }
}
