## Experiment M: main results of Section 5 (Table 2, Figure 4, inference paragraph), attacker
## comparison and RAPID by true class. UCI Adult, complete cases (n = 30,162), the five CART releases
## of B_threat_models.R (seed 2025 + i, attacker seed i). Gradient boosting needs riskutility >= 0.3.0.
## Usage (from repo root): RAPID_PKG=<path to riskutility source> CORES=3 Rscript paper/rapid/M_adult_main.R
## (RAPID_PKG only if the installed riskutility is older than 0.3.0)
pkg <- Sys.getenv("RAPID_PKG", NA)
if (!is.na(pkg)) suppressPackageStartupMessages(devtools::load_all(pkg, quiet = TRUE))
source("paper/rapid/common.R")
suppressPackageStartupMessages({library(ggplot2); library(parallel)})
stopifnot(utils::packageVersion("riskutility") >= "0.3.0")
out <- here("results")
adult <- load_adult(); n <- nrow(adult); M <- 5
b <- prop.table(table(adult$income)); y <- as.character(adult$income); by <- as.numeric(b[y])
taus <- seq(0, 1, by = 0.05); R <- 1000

q_demo <- c("age", "sex", "race", "native.country")
q_ext  <- c(q_demo, "education.num", "workclass", "occupation", "hours.per.week")
scen <- list(demographic = q_demo, extended = q_ext, full = setdiff(names(adult), "income"),
             profile = c("age", "education.num", "marital.status", "hours.per.week"))

## probability of the true class for every record
gains <- function(syn, qi, model, seed) {
  a <- adult
  if (model == "logit") for (v in names(Filter(is.factor, a))) {   # level missing in the release
    k <- !a[[v]] %in% syn[[v]]; if (any(k)) a[[v]][k] <- names(which.max(table(syn[[v]])))
    lv <- intersect(levels(a[[v]]), unique(as.character(syn[[v]])))
    a[[v]] <- factor(a[[v]], lv); syn[[v]] <- factor(as.character(syn[[v]]), lv)
  }
  r <- rapid(X = a, Y = syn, key_vars = qi, target_var = "income", model_type = model,
             cat_eval_method = "RCS_marginal", cat_tau = 0.3, seed = seed)
  ri <- r$records$r
  list(r = ri, g = by + ri * (1 - by), acc = r$model_metrics$accuracy)
}
## exact mean of the fixed-model permutation null (two classes)
null_mean <- function(g, tau) {
  p1 <- ifelse(y == names(b)[1], g, 1 - g)
  b[[1]] * mean((p1 - b[[1]]) / (1 - b[[1]]) > tau) + b[[2]] * mean((1 - p1 - b[[2]]) / (1 - b[[2]]) > tau)
}
one <- function(i) {
  syn <- syn(adult, method = "cart", m = 1, seed = 2025 + i, print.flag = FALSE)$syn
  res <- list(); cur <- NULL; boot <- NULL
  for (nm in names(scen)) for (m in if (nm == "full") c("rf", "gbm", "logit") else "rf") {
    f <- gains(syn, scen[[nm]], m, i)
    for (t in c(0.3, 0.5, 0.7, 0.95))
      res[[length(res) + 1]] <- data.frame(rep = i, scenario = nm, model = m, tau = t,
        rapid = mean(f$r > t), null = null_mean(f$g, t), low = mean(f$r[y == "<=50K"] > t),
        high = mean(f$r[y == ">50K"] > t), acc = f$acc)
    if (nm == "full" && m == "rf") {
      cur <- data.frame(rep = i, tau = taus, rapid = sapply(taus, function(t) mean(f$r > t)))
      set.seed(100 + i)                      # bootstrap: records resampled, fitted model fixed
      bt <- replicate(R, { k <- sample.int(n, n, TRUE); bk <- prop.table(table(y[k]))
        mean((f$g[k] - as.numeric(bk[y[k]])) / (1 - as.numeric(bk[y[k]])) > 0.3) })
      w <- prop.test(sum(f$r > 0.3), n, correct = FALSE)$conf.int
      boot <- data.frame(rep = i, rapid = mean(f$r > 0.3), b_lo = quantile(bt, .025), b_hi = quantile(bt, .975),
                         w_lo = w[1], w_hi = w[2], n_risk = sum(f$r > 0.3), row.names = NULL)
    }
  }
  perm <- if (i == 1) { t <- rapid_test(original_data = adult, synthetic_data = syn, quasi_identifiers = scen$full,
      sensitive_attribute = "income", model_type = "rf", cat_tau = 0.3, cat_eval_method = "RCS_marginal",
      n_permutations = 999, seed = 1)
    s <- rapid_threshold_select(original_data = adult, synthetic_data = syn, quasi_identifiers = scen$full,
      sensitive_attribute = "income", model_type = "rf", cat_eval_method = "RCS_marginal",
      n_permutations = 999, alpha = 0.05, seed = 1)
    c(obs = mean(gains(syn, scen$full, "rf", 1)$r > 0.3), null = mean(t$null_distribution), sd = sd(t$null_distribution), p = t$p_value,
      tau_star = s$threshold_star, all_significant = all(s$results$significant)) }
  list(res = do.call(rbind, res), cur = cur, boot = boot, perm = perm)
}
z <- mclapply(1:M, one, mc.cores = as.integer(Sys.getenv("CORES", "3")), mc.preschedule = FALSE)
bad <- vapply(z, inherits, NA, "try-error"); if (any(bad)) stop(z[bad][[1]])
pick <- function(k) do.call(rbind, lapply(z, `[[`, k))
tab2 <- pick("boot"); att <- pick("res"); cur <- pick("cur"); perm <- z[[1]]$perm
saveRDS(list(table2 = tab2, attackers = att, curve = cur, perm = perm), file.path(out, "M_adult_main.rds"))
write.csv(tab2, file.path(out, "M_table2.csv"), row.names = FALSE)
att$excess <- att$rapid - att$null
s <- aggregate(cbind(rapid, null, excess, low, high, acc) ~ model + scenario + tau, att, mean)
write.csv(s, file.path(out, "M_summary.csv"), row.names = FALSE)
options(width = 160); print(tab2, digits = 5); print(perm, digits = 4); print(s[order(s$tau, s$scenario, s$model), ], digits = 3)
cv <- aggregate(rapid ~ tau, cur, function(v) c(m = mean(v), lo = min(v), hi = max(v))); cv <- data.frame(tau = cv$tau, cv$rapid)
print(cv, digits = 3)
p <- ggplot(cv, aes(tau, m)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "darkorange", alpha = 0.3) +
  geom_line(linewidth = 0.8) + geom_point(size = 1.5) +
  geom_vline(xintercept = 0.3, linetype = "dashed", color = "red", linewidth = 0.5) +
  annotate("text", x = 0.32, y = max(cv$m) * 0.9, label = "tau == 0.3", parse = TRUE, hjust = 0, color = "red") +
  scale_x_continuous(breaks = taus) + scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.1)) +
  labs(x = expression(paste("Normalized Gain Threshold ", tau)), y = "RAPID (proportion at risk)") +
  theme_minimal(base_size = 13) + theme(panel.grid.minor = element_blank())
ggsave(here("results", "plot_rapid_curve_quantile_1000.pdf"), p, width = 10, height = 6)
cat("riskutility", as.character(packageVersion("riskutility")), "\n")
