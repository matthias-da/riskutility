## Permutation-null means (fixed model, Algorithm 2, B = 199) for every release and every cell of
## Table 3. E_nulls.R covers release 1 only. The columns null and excess of Table 3 are means over
## the five releases, so they need the null of every release. Releases and attacker seeds are those
## of B_threat_models.R (CART, seed 2025 + i; attacker seed i).
source("paper/rapid/common.R")
adult <- load_adult()

M <- 5
syn_list <- lapply(1:M, function(i)
  syn(adult, method = "cart", m = 1, seed = 2025 + i, print.flag = FALSE)$syn)

q_demo <- c("age", "sex", "race", "native.country")
q_ext  <- c(q_demo, "education.num", "workclass", "occupation", "hours.per.week")
scen <- list(demographic = q_demo, extended = q_ext)

res <- list()
for (s in c("income", "marital.status")) {
  sc <- c(scen, list(full = setdiff(names(adult), s)))
  for (nm in names(sc)) {
    qi <- setdiff(sc[[nm]], s)
    for (i in 1:M) {
      cat(s, nm, i, "\n")
      t <- rapid_test(original_data = adult, synthetic_data = syn_list[[i]], quasi_identifiers = qi,
                      sensitive_attribute = s, model_type = "rf", cat_tau = 0.3,
                      cat_eval_method = "RCS_marginal", n_permutations = 199, seed = i)
      obs <- if (!is.null(t$statistic)) t$statistic else t$rapid
      res[[length(res) + 1]] <- data.frame(target = s, scenario = nm, rep = i, n_qi = length(qi),
                                           rapid = obs, null = mean(t$null_distribution),
                                           p = t$p_value)
    }
  }
}
res <- do.call(rbind, res)
res$excess <- res$rapid - res$null
saveRDS(res, here("results", "E3_nulls_scenarios.rds"))
write.csv(res, here("results", "E3_nulls_scenarios.csv"), row.names = FALSE)
summ <- aggregate(cbind(rapid, null, excess) ~ target + scenario + n_qi, data = res, FUN = mean)
rng  <- aggregate(cbind(excess, p) ~ target + scenario + n_qi, data = res, FUN = range)
print(res, digits = 3)
print(summ[order(summ$target, summ$n_qi), ], digits = 3)
print(rng[order(rng$target, rng$n_qi), ], digits = 3)
cat("riskutility", as.character(packageVersion("riskutility")), "\n")
