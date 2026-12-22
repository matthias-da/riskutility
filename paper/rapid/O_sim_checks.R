## Experiment O: permutation null of the dependency simulation (Section 6.1) and the flagged records
## at kappa = 10 (Section 6.3). Design, seeds and attacker as in C_simulation.R.
source("paper/rapid/common.R")
source("paper/rapid/simulate_microdata.R")
suppressPackageStartupMessages({library(ranger); library(parallel); library(ggplot2)})
out <- here("results"); cores <- as.integer(Sys.getenv("CORES", "3"))
qi_all <- c("gender", "age", "education", "income", "health_score"); y <- "disease_status"

probs <- function(train, qi, new, seed) {
  f <- ranger(reformulate(qi, y), train[, c(qi, y)], num.trees = 500, probability = TRUE, seed = seed, num.threads = 1)
  predict(f, new, num.threads = 1)$predictions
}
## RAPID and the exact mean of the fixed-model permutation null
rap <- function(p, d, tau = 0.3) {
  b <- prop.table(table(d[[y]])); P <- matrix(0, nrow(p), length(b), dimnames = list(NULL, names(b)))
  P[, colnames(p)] <- p; fl <- sweep(sweep(P, 2, b), 2, 1 - b, "/") > tau
  at <- fl[cbind(seq_len(nrow(p)), match(as.character(d[[y]]), names(b)))]
  list(flag = at, rapid = mean(at), null = sum(colMeans(fl) * b), acc = mean(colnames(p)[max.col(p)] == as.character(d[[y]])))
}
gen <- function(k, sim) { o <- simulate_microdata(n = 1000, dep = k, seed = 2025 + sim)
  list(o = o, s = syn(o, method = "cart", print.flag = FALSE, seed = 2025 + sim + 1000)$syn) }

## part 1: RAPID and null by kappa, all quasi-identifiers and gender/age only; at kappa = 100 also an
## attacker trained on fresh original data, without a synthesizer
g1 <- expand.grid(kappa = c(0, 2, 5, 10, 20, 50, 100), sim = 1:10)
p1 <- do.call(rbind, mclapply(seq_len(nrow(g1)), function(j) { k <- g1$kappa[j]; s <- g1$sim[j]; z <- gen(k, s)
  a <- rap(probs(z$s, qi_all, z$o, s), z$o); d <- rap(probs(z$s, c("gender", "age"), z$o, s), z$o)
  f <- rap(probs(simulate_microdata(n = 1000, dep = k, seed = 70000 + s), qi_all, z$o, s), z$o)
  data.frame(kappa = k, sim = s, rapid = a$rapid, null = a$null, acc = a$acc, demo = d$rapid, demo_null = d$null, no_synthesizer = f$rapid)
}, mc.cores = cores))
s1 <- aggregate(. ~ kappa, p1[-2], mean); s1$excess <- s1$rapid - s1$null; s1$demo_excess <- s1$demo - s1$demo_null

## part 2: who is flagged at kappa = 10 (50 runs), and drop-one contributions
cut_age <- function(a) cut(a, c(17, 30, 40, 50, 60, 70, 91), labels = c("18-30", "31-40", "41-50", "51-60", "61-70", "over 70"))
p2 <- mclapply(1:50, function(s) { z <- gen(10, s); o <- z$o; f <- rap(probs(z$s, qi_all, o, s), o)
  sh <- aggregate(list(flag = f$flag), list(age = cut_age(o$age), education = o$education), mean); sh$sim <- s
  n <- as.data.frame(table(age = cut_age(o$age), education = o$education)); sh <- merge(sh, n)
  dr <- sapply(qi_all, function(v) { w <- rap(probs(z$s, setdiff(qi_all, v), o, s), o); (f$rapid - f$null) - (w$rapid - w$null) })
  list(share = sh, drop = data.frame(sim = s, t(dr)), ov = data.frame(sim = s, age = cut_age(o$age), flag = f$flag, d = as.character(o[[y]])))
}, mc.cores = cores)
sh <- do.call(rbind, lapply(p2, `[[`, "share")); dr <- do.call(rbind, lapply(p2, `[[`, "drop")); ov <- do.call(rbind, lapply(p2, `[[`, "ov"))
s2 <- aggregate(cbind(flag, Freq) ~ age + education, sh, mean); s2$sd <- aggregate(flag ~ age + education, sh, sd)$flag
saveRDS(list(kappa = p1, share = sh, drop = dr), file.path(out, "O_sim_checks.rds"))
write.csv(s1, file.path(out, "O_null_by_kappa.csv"), row.names = FALSE); write.csv(s2, file.path(out, "O_flag_share.csv"), row.names = FALSE)
options(width = 150); print(s1, digits = 3); print(s2, digits = 2); print(round(rbind(mean = colMeans(dr[-1]), sd = apply(dr[-1], 2, sd)), 3))
print(round(tapply(ov$flag, ov$age, mean), 3)); print(round(prop.table(table(ov$age, ov$d), 1), 2)); print(round(tapply(ov$flag, ov$d, mean), 3))
