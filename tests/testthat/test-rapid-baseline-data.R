# SPDX-FileCopyrightText: 2024-2026 Matthias Templ and riskutility contributors
# SPDX-License-Identifier: GPL-3.0-only

test_that("the baseline comes from baseline_data", {
  d <- sim_numeric(300, seed = 1)
  s <- noisy_copy(d, seed = 2)
  qi <- c("x1", "x2")
  full <- rapid(d, s, qi, "y", model_type = "lm", seed = 1)
  part <- rapid(d[1:100, ], s, qi, "y", model_type = "lm", baseline_data = d, seed = 1)
  expect_equal(part$records$b, full$records$b[1:100])
  expect_equal(part$records$g, full$records$g[1:100])
  own <- rapid(d[1:100, ], s, qi, "y", model_type = "lm", seed = 1)
  expect_false(isTRUE(all.equal(own$records$b, part$records$b)))
  expect_null(own$baseline_ref)
  expect_equal(sort(part$baseline_ref), sort(d$y))
})

test_that("holdout, update() and predict() use the same reference", {
  d <- sim_numeric(300, seed = 1)
  s <- noisy_copy(d, seed = 2)
  qi <- c("x1", "x2")
  full <- rapid(d, s, qi, "y", model_type = "lm", num_band_scale = "rank", seed = 1)
  r <- rapid(d[1:200, ], s, qi, "y", model_type = "lm", num_band_scale = "rank",
             holdout = d[201:300, ], baseline_data = d, store_model = TRUE, seed = 1)
  expect_equal(r$holdout$records$b, full$records$b[201:300])
  expect_equal(update(r, num_tau = 0.2)$records$b, r$records$b)
  expect_equal(predict(r, d[201:300, ])$b, full$records$b[201:300])
  refit <- update(r, num_scale = "identity")
  expect_equal(refit$baseline_ref, r$baseline_ref)
  expect_equal(refit$records$b, full$records$b[1:200])
})

test_that("baseline_data works for a categorical target and is checked", {
  d <- sim_categorical(300, seed = 1)
  s <- d[sample(nrow(d)), ]
  qi <- c("x1", "x2")
  full <- rapid(d, s, qi, "y", seed = 1)
  part <- rapid(d[1:100, ], s, qi, "y", baseline_data = d, seed = 1)
  expect_equal(part$records$b, full$records$b[1:100])
  expect_error(rapid(d[1:100, ], s, qi, "y", baseline_data = d[, qi]),
               class = "rapid_error_input")
  bad <- d
  bad$y <- factor(rep("z", nrow(d)))
  expect_error(rapid(d[1:100, ], s, qi, "y", baseline_data = bad), class = "rapid_error_input")
  na <- d
  na$y[1:10] <- NA
  ref <- rapid(d[1:100, ], s, qi, "y", baseline_data = na, seed = 1)$baseline_ref
  expect_equal(length(ref), 300)
  expect_equal(sum(ref == "missing"), 10)
})

test_that("summary() reports the band in units of the baseline_data reference", {
  d <- sim_numeric(300, seed = 1)
  s <- noisy_copy(d, seed = 2)
  qi <- c("x1", "x2")
  full <- rapid(d, s, qi, "y", model_type = "lm", num_band_scale = "rank", seed = 1)
  part <- rapid(d[1:100, ], s, qi, "y", model_type = "lm", num_band_scale = "rank",
                baseline_data = d, seed = 1)
  expect_equal(summary(part)$band_width, summary(full)$band_width)
})

test_that("rapid_width_curve() takes bands and baselines from baseline_data", {
  d <- sim_numeric(300, seed = 1)
  s <- noisy_copy(d, seed = 2)
  qi <- c("x1", "x2")
  widths <- c(0.05, 0.1)
  part <- rapid(d[1:100, ], s, qi, "y", model_type = "lm", num_band_scale = "rank",
                baseline_data = d, n_perm = 0, seed = 1)
  cv <- rapid_width_curve(part, widths = widths)
  expected <- vapply(widths, function(w) {
    full <- rapid(d, s, qi, "y", model_type = "lm", num_band_scale = "rank",
                  num_band_width = w, n_perm = 0, seed = 1)
    mean(full$at_risk[1:100])
  }, numeric(1))
  expect_equal(cv$rapid, expected)
})

test_that("missing values of baseline_data are dropped for a numeric target", {
  d <- sim_numeric(300, seed = 1)
  s <- noisy_copy(d, seed = 2)
  qi <- c("x1", "x2")
  na <- d
  na$y[1:10] <- NA
  r <- rapid(d[1:100, ], s, qi, "y", model_type = "lm", num_band_scale = "rank",
             baseline_data = na, seed = 1)
  expect_equal(length(r$baseline_ref), 290)
  expect_false(anyNA(r$records$b))
  expect_error(rapid(d[1:100, ], s, qi, "y", model_type = "lm",
                     baseline_data = data.frame(y = c("a", "b"))),
               class = "rapid_error_input")
})

test_that("baseline_data = X gives the default result under every na_strategy", {
  quiet <- function(expr) suppressWarnings(expr, classes = "rapid_warning_missing_target")
  qi <- c("x1", "x2")
  num <- sim_numeric(300, seed = 1)
  s_num <- noisy_copy(num, seed = 2)
  num$y[c(3, 50, 120, 200, 260)] <- NA
  cat <- sim_categorical(300, seed = 1)
  s_cat <- cat[sample(nrow(cat)), ]
  cat$y[seq(5, 300, by = 15)] <- NA
  cases <- list(list(X = num, Y = s_num, model_type = "lm"),
                list(X = cat, Y = s_cat, model_type = "rf"))
  for (case in cases) {
    for (strategy in c("drop", "constant", "median")) {
      own <- quiet(rapid(case$X, case$Y, qi, "y", model_type = case$model_type,
                         na_strategy = strategy, seed = 1))
      ref <- quiet(rapid(case$X, case$Y, qi, "y", model_type = case$model_type,
                         na_strategy = strategy, baseline_data = case$X, seed = 1))
      expect_equal(ref$records, own$records)
      expect_equal(ref$rapid, own$rapid)
      expect_equal(ref$chance, own$chance)
      expect_false(anyNA(ref$baseline_ref))
    }
  }
})

test_that("the companions take baseline_data and keep the stored reference", {
  d <- sim_numeric(300, seed = 1)
  s <- noisy_copy(d, seed = 2)
  qi <- c("x1", "x2")
  part <- rapid(d[1:100, ], s, qi, "y", model_type = "lm", num_band_scale = "rank",
                baseline_data = d, seed = 1)
  own <- rapid(d[1:100, ], s, qi, "y", model_type = "lm", num_band_scale = "rank", seed = 1)
  expect_false(isTRUE(all.equal(part$records$b, own$records$b)))
  expect_output(print(part), "Baseline reference: 300 values of baseline_data", fixed = TRUE)
  expect_false(any(grepl("Baseline reference", capture.output(print(own)), fixed = TRUE)))
  # On the data, each companion passes baseline_data on to rapid()
  suite <- rapid_suite(d[1:100, ], s, qi, "y", model_types = "lm", num_band_scale = "rank",
                       baseline_data = d, seed = 1)
  expect_equal(suite$fits$lm$rapid, part$rapid)
  expect_equal(length(suite$fits$lm$baseline_ref), 300)
  tst <- rapid_test(d[1:100, ], s, qi, "y", model_type = "lm", num_band_scale = "rank",
                    baseline_data = d, n_permutations = 19, seed = 1)
  expect_equal(tst$rapid, part$rapid)
  qc <- rapid_qi_contribution(d[1:100, ], s, qi, "y", model_type = "lm",
                              num_band_scale = "rank", baseline_data = d,
                              n_permutations = 0, seed = 1)
  expect_equal(qc$rapid, part$rapid)
  ts_data <- rapid_threshold_select(d[1:100, ], s, qi, "y", model_type = "lm",
                                    num_band_scale = "rank", baseline_data = d,
                                    n_permutations = 19, seed = 1)
  ts_obj <- rapid_threshold_select(part, n_permutations = 19, seed = 1)
  ts_own <- rapid_threshold_select(own, n_permutations = 19, seed = 1)
  expect_equal(ts_data$results$rapid_obs, ts_obj$results$rapid_obs)
  expect_false(isTRUE(all.equal(ts_obj$results$rapid_obs, ts_own$results$rapid_obs)))
  # On an object, rapid_test() permutes against the stored reference
  expect_equal(length(part$attack$ref_y), 300)
  t_part <- rapid_test(part, n_permutations = 19, seed = 1)
  t_own <- rapid_test(own, n_permutations = 19, seed = 1)
  t_data <- rapid_test(d[1:100, ], s, qi, "y", model_type = "lm", num_band_scale = "rank",
                       baseline_data = d, n_permutations = 19, seed = 1)
  expect_equal(t_part$null_distribution, t_data$null_distribution)
  expect_false(isTRUE(all.equal(t_part$null_distribution, t_own$null_distribution)))
})
