## Experiment S: numerical checks of Propositions 3.1 to 3.3, Theorems 3.4 and 3.5 and Corollary A.1,
## inside the assumptions and at their edge. Base R only.
suppressPackageStartupMessages(library(parallel)); out <- "paper/rapid/results"
cores <- as.integer(Sys.getenv("CORES", "3")); RNGkind("L'Ecuyer-CMRG"); set.seed(2026)
gain <- function(g, b) ifelse(b < 1, (g - b) / (1 - b), 0)

## Theorem 3.5 and Corollary A.1: exact sums over random finite distributions, no simulation error
ex <- t(replicate(5000, { K <- sample(2:6, 1); M <- sample(2:12, 1); a <- 10^runif(1, -2, 1)
  px <- rgamma(M, 1); px <- px / sum(px); q <- matrix(rgamma(M * K, a), M) + 1e-12; q <- q / rowSums(q)
  p <- colSums(px * q); w <- px * q; r <- sweep(sweep(q, 2, p), 2, 1 - p, "/")
  v <- sum((colSums(px * q^2) - p^2) / (1 - p)); tau <- runif(5, 0.01, 0.99)
  c(diff = abs(sum(w * r) - v) * min(1 - p),   # scaled, because rounding errors grow with 1 / (1 - p)
    slack = min((v + sum(w * pmax(-r, 0))) / tau - sapply(tau, function(t) sum(w[r > t])))) }))
cat("Theorem 3.5, largest scaled |E(r) - formula|:", max(ex[, "diff"]), "\nCorollary A.1, smallest bound - RAPID*:", min(ex[, "slack"]), "\n")

## Propositions 3.1 to 3.3 (band limits chosen so that no pair of rounded values lies exactly on them)
taus <- seq(0.01, 0.99, by = 0.01)
band <- function(y, t, h) { ty <- t(y); lapply(ty, function(c0) which(abs(ty - c0) < h)) }
Fm <- function(y) function(v) sapply(v, function(z) (sum(y < z) + sum(y <= z)) / (2 * length(y)))
p3 <- replicate(200, { n <- 60; y <- if (runif(1) < .5) rlnorm(n) else round(rlnorm(n), 1) + 0.1    # with and without ties
  x <- log(y) + rnorm(n); W <- exp(-outer(x, x, "-")^2); W <- W / rowSums(W)                        # weights of a predictive distribution on the y_j
  f <- function(y, ty, h) { B <- lapply(ty, function(c0) abs(ty - c0) < h); gain(sapply(seq_len(n), function(i) sum(W[i, B[[i]]])), sapply(B, mean)) }
  psi <- list(log, function(v) v^3, function(v) v + 5 * (v > 1))[[sample(3, 1)]]; cc <- 10^runif(1, -3, 3)
  s <- function(y) qnorm(Fm(y)(y)); rel <- function(y, d = 0) { gain(sapply(seq_len(n), function(i) sum(W[i, 2 * abs(y - y[i]) / (abs(y) + abs(y[i]) + 2 * d) < 0.1003])),
                                                                     sapply(seq_len(n), function(i) mean(2 * abs(y - y[i]) / (abs(y) + abs(y[i]) + 2 * d) < 0.1003))) }
  r <- f(y, s(y), 0.1777); R <- sapply(taus, function(t) mean(r > t))
  c(normal = max(abs(r - f(psi(y), s(psi(y)), 0.1777))), rank = max(abs(f(y, Fm(y)(y), 0.05) - f(psi(y), Fm(psi(y))(psi(y)), 0.05))),
    relative = max(abs(rel(y) - rel(cc * y))), bounded = all(R >= 0 & R <= 1), monotone = all(diff(R) <= 0)) })
print(rbind(max = apply(p3, 1, max), min = apply(p3, 1, min)))

## Theorem 3.4: attacker = logistic regression on m records released by a logistic synthesizer fitted to ns records
a0 <- -0.8; b0 <- 1.2; tau <- 0.3; p1 <- integrate(function(x) plogis(a0 + b0 * x) * dnorm(x), -Inf, Inf)$value; pv <- c(1 - p1, p1)
risk <- function(a, b) {  # Pr(gain > tau) for a logistic attacker with b > 0, exact
  c1 <- (qlogis(p1 + tau * (1 - p1)) - a) / b; c0 <- (qlogis(1 - (pv[1] + tau * p1)) - a) / b
  integrate(function(x) plogis(a0 + b0 * x) * dnorm(x), c1, Inf)$value + integrate(function(x) plogis(-a0 - b0 * x) * dnorm(x), -Inf, c0)$value }
Rs <- risk(a0, b0); fit <- function(x, y) unname(glm.fit(cbind(1, x), y, family = binomial())$coefficients)
draw <- function(n, co = c(a0, b0)) { x <- rnorm(n); cbind(x, runif(n) < plogis(co[1] + co[2] * x)) }
one <- function(n, k, held = TRUE, est = FALSE, fitted = FALSE) { ns <- k * n; o <- draw(ns); syn <- draw(k * n, fit(o[, 1], o[, 2])); co <- fit(syn[, 1], syn[, 2])
  e <- if (held) draw(n) else o[seq_len(n), ]; q <- plogis(co[1] + co[2] * e[, 1]); g <- ifelse(e[, 2] == 1, q, 1 - q)
  p <- if (est) mean(e[, 2]) else p1; v <- mean(gain(g, ifelse(e[, 2] == 1, p, 1 - p)) > tau)
  if (fitted) cbind(v, risk(co[1], co[2])) else v }
## finite support: gains take four values; tau away from them (allowed) or equal to one of them (excluded by Assumption 3)
disc <- function(n, k, atom) { q <- c(0.2, 0.7); p <- mean(q); t0 <- if (atom) (0.7 - p) / (1 - p) else 0.3
  x <- rbinom(k * n, 1, .5) + 1; y <- runif(k * n) < q[x]; qh <- c(mean(y[x == 1]), mean(y[x == 2]))
  z <- rbinom(n, 1, .5) + 1; w <- runif(n) < q[z]; g <- ifelse(w, qh[z], 1 - qh[z]); mean(gain(g, ifelse(w, p, 1 - p)) > t0) }
Rd <- function(atom) { q <- c(0.2, 0.7); p <- mean(q); t0 <- if (atom) (0.7 - p) / (1 - p) else 0.3
  sum(.5 * c(1 - q, q) * (gain(c(1 - q, q), rep(c(1 - p, p), each = 2)) > t0 + 1e-12)) }
B <- 2000; sm <- function(lab, n, R, f) { v <- do.call(rbind, mclapply(seq_len(B), function(i) f(), mc.cores = cores)); if (ncol(v) == 2) R <- v[, 2]; v <- v[, 1]
  z <- sqrt(n) * (v - R) / sqrt(R * (1 - R)); se <- sqrt(v * (1 - v) / n)
  data.frame(case = lab, n = n, target = mean(R), mean = mean(v), bias_z = mean(z), var_ratio = var(z), wald95 = mean(abs(v - R) <= 1.96 * se), q025 = quantile(z, .025), q975 = quantile(z, .975)) }
## Assumption 4 needs m / n and ns / n to diverge, so the ratio grows along the first rows
t4 <- rbind(
  sm("m = ns = n (edge of Assumption 4)", 250, Rs, function() one(250, 1)),
  sm("m = ns = 5 n", 250, Rs, function() one(250, 5)), sm("m = ns = 20 n", 250, Rs, function() one(250, 20)),
  sm("m = ns = 100 n", 250, Rs, function() one(250, 100)),
  sm("m = ns = n, target: risk under the fitted model", 250, NA, function() one(250, 1, fitted = TRUE)),
  sm("finite support, tau off the atoms, m = 20 n", 1000, Rd(FALSE), function() disc(1000, 20, FALSE)),
  sm("atom at tau (excluded by Assumption 3)", 1000, Rd(TRUE), function() disc(1000, 20, TRUE)),
  sm("baseline estimated, m = ns = 100 n", 250, Rs, function() one(250, 100, est = TRUE)),
  sm("records used for synthesis, m = ns = n", 250, Rs, function() one(250, 1, held = FALSE)))
row.names(t4) <- NULL; options(width = 170); print(t4, digits = 3)
write.csv(t4, file.path(out, "S_theorem34.csv"), row.names = FALSE)
write.csv(data.frame(check = c("Theorem 3.5 max scaled |difference|", "Corollary A.1 min slack", paste("Proposition 3.3 max change,", c("normal score", "rank", "relative")), "Proposition 3.1 share", "Proposition 3.2 share"),
  value = c(max(ex[, 1]), min(ex[, 2]), apply(p3[1:3, ], 1, max), mean(p3[4, ]), mean(p3[5, ]))), file.path(out, "S_exact.csv"), row.names = FALSE)
