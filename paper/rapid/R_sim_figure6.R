## Experiment R: dependency strength and threshold sensitivity (Sections 6.1 and 6.2, Figure 7).
## Design and seeds of the simulation scripts of the first submission (O. Thees): 101 values of kappa
## and 5 x 19 combinations of kappa and tau, 10 replications each, n = 1000, CART, random forest.
source("paper/rapid/common.R")
source("paper/rapid/simulate_microdata.R")
suppressPackageStartupMessages({library(ranger); library(parallel); library(ggplot2); library(patchwork)})
out <- here("results"); cores <- as.integer(Sys.getenv("CORES", "3"))
qi_all <- c("gender", "age", "education", "income", "health_score"); y <- "disease_status"

## normalized gain of the true class and accuracy of the attacker for one data set
run <- function(kappa, s_data, s_syn, s_attack) {
  o <- simulate_microdata(n = 1000, dep = kappa, seed = s_data)
  z <- syn(o, method = "cart", print.flag = FALSE, seed = s_syn)$syn
  set.seed(s_attack)
  p <- predict(ranger(reformulate(qi_all, y), z, probability = TRUE, num.threads = 1), o, num.threads = 1)$predictions
  a <- as.character(o[[y]]); b <- prop.table(table(a))[a]
  g <- ifelse(a %in% colnames(p), p[cbind(seq_along(a), match(a, colnames(p)))], 0)
  list(gain = as.numeric((g - b) / (1 - b)), acc = mean(colnames(p)[max.col(p, "first")] == a))
}

## simulation 1: kappa = 0, ..., 100 at tau = 0.3
g1 <- expand.grid(sim = 1:10, kappa = 0:100)
s1 <- do.call(rbind, mclapply(seq_len(nrow(g1)), function(j) { k <- g1$kappa[j]; s <- g1$sim[j]
  r <- run(k, 2025 + s, 3025 + s, 4025 + s)
  data.frame(kappa = k, sim = s, rapid = mean(r$gain > 0.3), acc = r$acc) }, mc.cores = cores))
## simulation 2: the seeds do not depend on tau, so each data set is scored at all thresholds
taus <- seq(0.05, 0.95, by = 0.05)
g2 <- expand.grid(sim = 1:10, kappa = c(0, 5, 10, 20, 50))
s2 <- do.call(rbind, mclapply(seq_len(nrow(g2)), function(j) { k <- g2$kappa[j]; s <- 3025 + k * 1000 + g2$sim[j]
  r <- run(k, s, s + 10000, s + 20000)
  data.frame(kappa = k, sim = g2$sim[j], tau = taus, rapid = sapply(taus, function(t) mean(r$gain > t))) }, mc.cores = cores))
stopifnot(nrow(s1) == 1010, nrow(s2) == 950, !anyNA(s1), !anyNA(s2))

ms <- function(x) c(mean = mean(x), sd = sd(x))
m1 <- do.call(data.frame, aggregate(cbind(rapid, acc) ~ kappa, s1, ms))
m2 <- do.call(data.frame, aggregate(rapid ~ tau + kappa, s2, ms))
write.csv(m1, file.path(out, "R_dependency.csv"), row.names = FALSE)
write.csv(m2, file.path(out, "R_threshold.csv"), row.names = FALSE)

d1 <- rbind(data.frame(kappa = m1$kappa, m = m1$rapid.mean, s = m1$rapid.sd, what = "RAPID"),
            data.frame(kappa = m1$kappa, m = m1$acc.mean, s = m1$acc.sd, what = "Attacker accuracy"))
d1$what <- factor(d1$what, c("RAPID", "Attacker accuracy")); cols <- c("steelblue", "firebrick")
yax <- scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.1))
th <- theme_minimal(base_size = 11) + theme(legend.position = "bottom")
a <- ggplot(d1, aes(kappa, m, colour = what, fill = what)) +
  geom_ribbon(aes(ymin = m - s, ymax = pmin(m + s, 1)), alpha = 0.2, colour = NA) + geom_line(linewidth = 1.2) +
  scale_colour_manual(values = cols) + scale_fill_manual(values = cols) + yax +
  scale_x_continuous(breaks = seq(0, 100, 10)) +
  labs(x = expression("Dependency strength " * kappa), y = "Proportion of records", colour = NULL, fill = NULL) + th
b <- ggplot(m2, aes(tau, rapid.mean, colour = factor(kappa))) + geom_line(linewidth = 1.2) + geom_point(size = 2) +
  scale_colour_manual(values = c("gray50", "steelblue", "dodgerblue", "firebrick", "darkred")) + yax +
  scale_x_continuous(breaks = seq(0, 1, 0.1)) +
  labs(x = expression("Normalized gain threshold " * tau), y = "RAPID", colour = expression("Dependency strength " * kappa)) + th
ggsave(file.path(out, "plot_sim1_and_sim2_combined.pdf"), a + b + plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")"),
       width = 10, height = 6)
print(m1[m1$kappa %in% c(0, 5, 10, 25, 50, 75, 100), ], digits = 3); print(max(m1$rapid.sd, m2$rapid.sd))
