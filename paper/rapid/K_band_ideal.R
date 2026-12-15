## Experiment K: band types under an ideal attacker (port and extension of a script by
## Oscar Thees, 2026-12-07). No release and no fitted model: the attacker
## knows the true model, so only the band is tested.
## Latent s = rho * xt + sqrt(1 - rho^2) * k_i * e, e ~ N(0, 1); the target is a strictly
## increasing function of s, so every band maps exactly to the s scale. Attacker's predictive
## distribution for s: N(rho * xt, (1 - rho^2) k_i^2). Targets: age = 50 + 10 s (normal),
## income gamma (Gamma(2, 12000) through the ranks of s), income lognormal (exp(10 + 0.8 s)).
## Noise: heterogeneous (k_i ~ U(0.3, 1.7), normed to mean variance 1, as Oscar) or homogeneous
## (k_i = 1). Widths calibrated so that the mean baseline b is 0.10 for every type and target.
## Output: RAPID, chance (each record scored against a permuted true value), flags by position.
## Usage (from repo root): Rscript paper/rapid/K_band_ideal.R
here <- function(...) file.path("paper/rapid", ...)
tau <- 0.3; b_target <- 0.10; n <- 50000
types <- c("abs", "pct", "rank", "normal")
targets <- list(
  age        = list(y = function(s) 50 + 10 * s, s = function(y) (y - 50) / 10),
  inc_gamma  = list(y = function(s) qgamma(pnorm(s), shape = 2, scale = 12000),
                    s = function(y) qnorm(pgamma(pmax(y, 0), shape = 2, scale = 12000))),
  inc_lnorm  = list(y = function(s) exp(10 + 0.8 * s), s = function(y) (log(pmax(y, 1e-300)) - 10) / 0.8))

## band bounds on the s scale; pct is the band of the symmetric relative error (delta = 0)
bounds <- function(type, s, w, m) {
  y <- m$y(s)
  switch(type,
    abs    = cbind(m$s(y - w), m$s(y + w)),
    pct    = cbind(m$s(y * (2 - w) / (2 + w)), m$s(y * (2 + w) / (2 - w))),
    rank   = { u <- pnorm(s); cbind(qnorm(pmax(u - w, 0)), qnorm(pmin(u + w, 1))) },
    normal = cbind(s - w, s + w))
}
fix_lo <- function(lo) ifelse(is.nan(lo), -Inf, lo)
b_of <- function(type, s, w, m) { g <- bounds(type, s, w, m); pnorm(g[, 2]) - pnorm(fix_lo(g[, 1])) }
calibrate <- function(type, m, s) {
  up <- switch(type, abs = 10 * diff(range(m$y(s))), pct = 1.99, rank = 0.5, normal = 3)
  uniroot(function(w) mean(b_of(type, s, w, m)) - b_target, c(1e-8, up), tol = 1e-10)$root
}
flags <- function(type, s, mu, sdr, w, m) {
  g_ <- bounds(type, s, w, m); lo <- fix_lo(g_[, 1]); hi <- g_[, 2]
  g <- pnorm((hi - mu) / sdr) - pnorm((lo - mu) / sdr)
  b <- pnorm(hi) - pnorm(lo)
  (g - b) / (1 - b) > tau
}

set.seed(1)
s_cal <- rnorm(n)
w_tab <- expand.grid(type = types, target = names(targets), stringsAsFactors = FALSE)
w_tab$w <- mapply(function(t, tg) calibrate(t, targets[[tg]], s_cal), w_tab$type, w_tab$target)
print(w_tab)

pos_labels <- c("bottom5", "p5_25", "p25_75", "p75_95", "top5")
sim <- function(rho, noise) {
  set.seed(2)
  xt <- rnorm(n)
  k <- if (noise == "hetero") { k <- runif(n, 0.3, 1.7); k / sqrt(mean(k^2)) } else rep(1, n)
  sdr <- pmax(sqrt(1 - rho^2) * k, 1e-8)
  s <- rho * xt + sdr * rnorm(n); mu <- rho * xt; s_perm <- sample(s)
  pos <- cut(pnorm(s), c(0, .05, .25, .75, .95, 1), labels = pos_labels)
  do.call(rbind, lapply(seq_len(nrow(w_tab)), function(i) {
    m <- targets[[w_tab$target[i]]]; t <- w_tab$type[i]; w <- w_tab$w[i]
    f <- flags(t, s, mu, sdr, w, m)
    data.frame(noise = noise, rho = rho, type = t, target = w_tab$target[i], w = w,
               rapid = mean(f), chance = mean(flags(t, s_perm, mu, sdr, w, m)),
               t(tapply(f, pos, mean)))
  }))
}
grid <- expand.grid(rho = c(seq(0, 0.96, by = 0.04), 0.98), noise = c("hetero", "homo"),
                    stringsAsFactors = FALSE)
res <- do.call(rbind, Map(sim, grid$rho, grid$noise))
rownames(res) <- NULL
saveRDS(list(widths = w_tab, results = res), here("results", "K_band_ideal.rds"))
write.csv(res, here("results", "K_band_ideal.csv"), row.names = FALSE)

## Summaries: spread across targets at equal rho, and spread across positions
sel <- subset(res, rho %in% c(0.6, 0.8, 0.88, 0.96))
spread_t <- aggregate(rapid ~ noise + rho + type, data = sel,
                      FUN = function(x) c(min = min(x), max = max(x)))
print(spread_t, digits = 2)
sel$pos_range <- apply(sel[, pos_labels], 1, function(x) max(x) - min(x))
print(aggregate(pos_range ~ noise + rho + type, data = sel, FUN = mean), digits = 2)

## ---- Part 2: noise that is homogeneous on another scale --------------------------------------
## Part 1 puts the attacker's uncertainty on the normal-score scale, which favours the normal
## band by construction. Here the ideal attacker's predictive distribution is N(mu_i, sigma^2) on
## the scale of the noise, with the package's own band bounds and baselines (empirical F):
##   additive       y = 20000 * exp(0.6 x) + sigma e        (noise in units: favours abs)
##   multiplicative y = 20000 * exp(0.6 x + sigma e), x ~ Gamma-shaped (noise in %: favours pct)
## sigma is set so that rho^2 is the share of variance explained on the noise scale.
args <- commandArgs(trailingOnly = TRUE)
pkg <- if (length(args) >= 1 && args[1] != "-") args[1] else NA
if (!is.na(pkg)) suppressPackageStartupMessages(devtools::load_all(pkg, quiet = TRUE)) else
  suppressPackageStartupMessages(library(riskutility))
source(here("band_types.R"))
bb_value <- riskutility:::.rapid_band_bounds
bb_scale <- riskutility:::.rapid_band_bounds_scale
n2 <- 20000
design <- function(name, rho) {
  set.seed(3)
  if (name == "additive") {
    x <- rnorm(n2); mu <- 20000 * exp(0.6 * x)
    sig <- sd(mu) * sqrt(1 - rho^2) / max(rho, 1e-3)
    y <- mu + sig * rnorm(n2); fw <- identity; inv <- identity
  } else {
    x <- (rgamma(n2, shape = 2) - 2) / sqrt(2); mu <- log(20000) + 0.6 * x
    sig <- sd(mu) * sqrt(1 - rho^2) / max(rho, 1e-3)
    y <- exp(mu + sig * rnorm(n2)); fw <- log; inv <- exp
  }
  list(y = y, mu = mu, sig = sig, fw = fw)
}
g_of <- function(lo, hi, d) {
  tr <- function(v) if (identical(d$fw, log)) ifelse(v <= 0, -Inf, log(v)) else v
  pnorm((tr(hi) - d$mu) / d$sig) - pnorm((tr(lo) - d$mu) / d$sig)
}
bands <- function(type, y, ref, w) switch(type,
  abs = bb_value(y, "absolute", w, 0), pct = bb_value(y, "symmetric", w, 0.01),
  rank = bb_scale(y, ref, "rank", w), normal = bb_scale(y, ref, "normal", w))
sim2 <- function(name, rho) {
  d <- design(name, rho); y <- d$y
  w <- c(abs = calibrate_eps(y, "absolute"), pct = calibrate_eps(y, "symmetric"),
         rank = 0.05, normal = sqrt(2) * qnorm(0.55))
  set.seed(4); perm <- sample(length(y))
  pos <- cut(rank(y) / length(y), c(0, .05, .25, .75, .95, 1), labels = pos_labels)
  do.call(rbind, lapply(types, function(t) {
    B <- bands(t, y, y, w[[t]]); b <- share_in(B$lo, B$hi, y)
    f <- (g_of(B$lo, B$hi, d) - b) / (1 - b) > tau
    Bp <- B[perm, ]; bp <- b[perm]                     # record i scored against value perm[i]
    fp <- (g_of(Bp$lo, Bp$hi, d) - bp) / (1 - bp) > tau
    data.frame(design = name, rho = rho, type = t, w = w[[t]], mean_b = mean(b),
               rapid = mean(f), chance = mean(fp), t(tapply(f, pos, mean)))
  }))
}
grid2 <- expand.grid(rho = c(0.3, 0.6, 0.8, 0.88, 0.92, 0.96), design = c("additive", "multiplicative"),
                     stringsAsFactors = FALSE)
res2 <- do.call(rbind, Map(sim2, grid2$design, grid2$rho)); rownames(res2) <- NULL
write.csv(res2, here("results", "K_band_ideal_part2.csv"), row.names = FALSE)
res2$pos_range <- apply(res2[, pos_labels], 1, function(x) max(x) - min(x))
print(res2[res2$rho %in% c(0.6, 0.88, 0.96), c("design", "rho", "type", "mean_b", "rapid", "chance",
                                            pos_labels, "pos_range")], digits = 2, row.names = FALSE)
