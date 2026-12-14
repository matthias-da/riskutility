# SPDX-FileCopyrightText: 2024-2026 Matthias Templ and riskutility contributors
# SPDX-License-Identifier: GPL-3.0-only

# Band bounds on the rank and normal-score scale

test_that("rank band holds 2w of the original values away from the edges", {
  set.seed(1)
  y <- rnorm(1000)
  b <- .rapid_band_bounds_scale(y, y, "rank", 0.05)
  expect_named(b, c("lo", "hi"))
  share <- .rapid_baseline_num(b$lo, b$hi, y)
  mid <- rank(y) > 100 & rank(y) <= 900
  expect_true(all(abs(share[mid] - 0.10) <= 0.002))
  expect_true(all(b$lo < y & y < b$hi))
})

test_that("normal-score band at the default width has a mean baseline of 10 %", {
  expect_equal(.rapid_default_width("rank"), 0.05)
  expect_equal(.rapid_default_width("normal"), sqrt(2) * qnorm(0.55))
  set.seed(2)
  y <- rexp(2000)
  b <- .rapid_band_bounds_scale(y, y, "normal", .rapid_default_width("normal"))
  expect_lt(abs(mean(.rapid_baseline_num(b$lo, b$hi, y)) - 0.10), 0.005)
})

test_that("bounds are original values and follow a monotone transformation exactly", {
  set.seed(3)
  y <- rnorm(500, 50, 10)
  for (scale in c("rank", "normal")) {
    w <- .rapid_default_width(scale)
    by <- .rapid_band_bounds_scale(y, y, scale, w)
    bz <- .rapid_band_bounds_scale(exp(y / 20), exp(y / 20), scale, w)
    f_lo <- is.finite(by$lo)
    f_hi <- is.finite(by$hi)
    expect_true(all(by$lo[f_lo] %in% y), info = scale)
    expect_identical(is.finite(bz$lo), f_lo, info = scale)
    expect_identical(is.finite(bz$hi), f_hi, info = scale)
    expect_identical(bz$lo[f_lo], exp(by$lo[f_lo] / 20), info = scale)
    expect_identical(bz$hi[f_hi], exp(by$hi[f_hi] / 20), info = scale)
  }
})

test_that("a point mass is inside its own band (Review Focus 1)", {
  ref <- c(rep(0, 300), 1:700)
  for (scale in c("rank", "normal")) {
    b <- .rapid_band_bounds_scale(0, ref, scale, .rapid_default_width(scale))
    expect_equal(b$lo, -Inf, info = scale)
    expect_equal(b$hi, 1, info = scale)
    base <- .rapid_baseline_num(b$lo, b$hi, ref)
    expect_equal(base, 0.3, info = scale)
    g <- .pdist_mass(.pdist_grid(matrix(0, 1, 100)), b$lo, b$hi)
    expect_equal(.rapid_gain(g, base), 1, info = scale)
  }
})

test_that("a value outside the original range gets a one-sided band (Review Focus 2)", {
  for (scale in c("rank", "normal")) {
    b <- .rapid_band_bounds_scale(c(-5, 1e6), 1:100, scale, .rapid_default_width(scale))
    expect_false(anyNA(b), info = scale)
    expect_equal(b$lo[1], -Inf, info = scale)
    expect_equal(b$hi[2], Inf, info = scale)
    expect_true(b$hi[1] > -5 && b$lo[2] < 1e6, info = scale)
  }
  expect_equal(.rapid_band_bounds_scale(1e6, 1:100, "rank", 0.05)$lo, 95)
})

test_that("a constant target gives an unbounded band and gain 0 (Review Focus 3)", {
  for (ref in list(rep(5, 50), 5)) {
    b <- .rapid_band_bounds_scale(5, ref, "normal", .rapid_default_width("normal"))
    expect_equal(c(b$lo, b$hi), c(-Inf, Inf))
    expect_equal(.rapid_gain(1, .rapid_baseline_num(b$lo, b$hi, ref)), 0)
  }
})

test_that("an unknown scale is an input error", {
  expect_error(.rapid_band_bounds_scale(1, 1:10, "log", 0.1), class = "rapid_error_input")
})

# Oscar Thees' case 1 (matthias_cases_band_types.R): ideal attacker, income and age
oscar_case <- function(rho, skip = 0) {
  gen <- function(n, rho) {
    x1 <- rnorm(n); x2 <- rnorm(n)
    s <- rho * (x1 + x2) / sqrt(2) + sqrt(1 - rho^2) * rnorm(n)
    data.frame(x1, x2, y = exp(10 + 0.8 * s))
  }
  set.seed(1)
  for (k in seq_len(skip)) gen(1000, 0)   # his script draws four data sets before o90
  o <- gen(1000, rho)
  p <- (1:100 - 0.5) / 100
  mu <- 10 + 0.8 * rho * (o$x1 + o$x2) / sqrt(2)
  D <- exp(outer(mu, 0.8 * sqrt(1 - rho^2) * qnorm(p), "+"))
  age <- function(v) 50 + 10 * (log(v) - 10) / 0.8
  list(inc = list(y = o$y, D = D), age = list(y = age(o$y), D = age(D)))
}
band_rapid <- function(case, scale) {
  rule <- .rapid_rule("band", 0.3, scale = scale)
  pred <- list(point = rowMeans(case$D), dist = .pdist_grid(case$D))
  mean(.rule_score(rule, pred, case$y, case$y)$r > 0.3)
}

test_that("income and age give the same RAPID under rank and normal bands", {
  for (rho_skip in list(c(0.9, 4), c(0.96, 0))) {
    case <- oscar_case(rho_skip[1], rho_skip[2])
    for (scale in c("rank", "normal")) {
      expect_identical(band_rapid(case$inc, scale), band_rapid(case$age, scale))
    }
  }
})

test_that("rapid() gives a target and its log the same baselines (I2)", {
  d <- sim_numeric(150, seed = 1)
  s <- noisy_copy(d, seed = 2)
  dl <- d
  sl <- s
  dl$y <- log(d$y)
  sl$y <- log(s$y)
  for (scale in c("rank", "normal")) {
    for (model in c("lm", "rf")) {
      r <- rapid(d, s, c("x1", "x2"), "y", model_type = model, num_band_scale = scale,
                 n_perm = 0, seed = 1)
      rl <- rapid(dl, sl, c("x1", "x2"), "y", model_type = model, num_band_scale = scale,
                  n_perm = 0, seed = 1)
      expect_equal(r$baseline, rl$baseline)
      lo <- r$records$band_lo
      finite <- is.finite(lo)
      expect_equal(log(lo[finite]), rl$records$band_lo[finite])
      expect_identical(is.finite(rl$records$band_lo), finite)
    }
  }
})

test_that("values of Oscar's report are reproduced", {
  # Report of 2026-12-07, table "Nachgerechnet mit deinem Code (Fall 1)": normal 4 % and 54 %,
  # rank 20 % and 46 % at rho = 0.9 and 0.96. The algorithm of Task 1 gives 4.9, 55.6, 20.6 and
  # 47.3 % (checked on 2026-12-10). The tolerances allow for his convention of the empirical
  # distribution function, which is not published.
  expect_lt(abs(band_rapid(oscar_case(0.9, 4)$inc, "normal") - 0.04), 0.03)
  expect_lt(abs(band_rapid(oscar_case(0.96)$inc, "normal") - 0.54), 0.04)
  expect_lt(abs(band_rapid(oscar_case(0.9, 4)$inc, "rank") - 0.20), 0.03)
  expect_lt(abs(band_rapid(oscar_case(0.96)$inc, "rank") - 0.46), 0.04)
})

test_that("rapid() takes the band scale and its width", {
  d <- sim_numeric(200, seed = 1)
  s <- noisy_copy(d, seed = 2)
  r <- rapid(d, s, c("x1", "x2"), "y", model_type = "lm", num_band_scale = "normal", seed = 1)
  expect_s3_class(r, "rapid")
  expect_identical(r$rule$scale, "normal")
  expect_equal(r$rule$width, sqrt(2) * qnorm(0.55))
  expect_true(all(c("band_lo", "band_hi", "g", "b", "r") %in% names(r$records)))
  expect_lt(abs(mean(r$records$b) - 0.10), 0.02)
  r2 <- rapid(d, s, c("x1", "x2"), "y", model_type = "lm", num_band_scale = "rank",
              num_band_width = 0.1, seed = 1)
  expect_equal(r2$rule$width, 0.1)
  expect_match(format(r2$rule), "percentile", fixed = TRUE)
})

test_that("a tolerance given with a rank or normal band warns (Review Focus 4)", {
  d <- sim_numeric(120, seed = 1)
  s <- noisy_copy(d, seed = 2)
  expect_warning(
    rapid(d, s, c("x1", "x2"), "y", model_type = "lm", num_band_scale = "normal",
          num_epsilon = 0.1, seed = 1),
    "num_band_width", class = "rapid_warning_ignored_argument")
  expect_warning(
    rapid(d, s, c("x1", "x2"), "y", model_type = "lm", num_band_width = 0.1, seed = 1),
    class = "rapid_warning_ignored_argument")           # width given, scale is "value"
})

test_that("widths and scales out of range are errors", {
  d <- sim_numeric(120, seed = 1)
  s <- noisy_copy(d, seed = 2)
  run <- function(...) rapid(d, s, c("x1", "x2"), "y", model_type = "lm", seed = 1, ...)
  expect_error(run(num_band_scale = "rank", num_band_width = 0.6), class = "rapid_error_tolerance")
  expect_error(run(num_band_scale = "normal", num_band_width = 0), class = "rapid_error_tolerance")
  expect_error(run(num_band_scale = "rank", num_eval_method = "point"), class = "rapid_error_input")
})

test_that("rapid() and the internals reject an unknown scale with the same message", {
  d <- sim_numeric(120, seed = 1)
  s <- noisy_copy(d, seed = 2)
  e_rapid <- tryCatch(rapid(d, s, c("x1", "x2"), "y", model_type = "lm",
                            num_band_scale = "log", seed = 1), error = function(e) e)
  e_rule <- tryCatch(.rapid_rule("band", scale = "log"), error = function(e) e)
  expect_s3_class(e_rapid, "rapid_error_input")
  expect_s3_class(e_rule, "rapid_error_input")
  expect_identical(conditionMessage(e_rule), conditionMessage(e_rapid))
})


# summary() and the companions under a band scale

test_that("summary reports the band in original units", {
  d <- sim_numeric(300, seed = 1)
  s <- noisy_copy(d, seed = 2)
  r <- rapid(d, s, c("x1", "x2"), "y", model_type = "lm", num_band_scale = "normal", seed = 1)
  bw <- summary(r)$band_width
  expect_identical(bw$position, c("P10", "P50", "P90"))
  expect_equal(bw$value, unname(quantile(d$y, c(0.1, 0.5, 0.9), type = 1)))
  expect_true(all(bw$lo < bw$value & bw$value < bw$hi))
  expect_output(print(summary(r)), "P50")
  expect_output(print(summary(r)), "band .* to")
})

test_that("summary reports the band of the value scale and none for a point rule", {
  d <- sim_numeric(200, seed = 1)
  s <- noisy_copy(d, seed = 2)
  r <- rapid(d, s, c("x1", "x2"), "y", model_type = "lm", seed = 1)
  bw <- summary(r)$band_width
  expect_identical(bw$position, c("P10", "P50", "P90"))
  expect_true(all(bw$lo < bw$value & bw$value < bw$hi))
  rp <- rapid(d, s, c("x1", "x2"), "y", model_type = "lm", num_eval_method = "point", seed = 1)
  expect_null(summary(rp)$band_width)
})

test_that("companions keep the band scale", {
  d <- sim_numeric(200, seed = 1)
  s <- noisy_copy(d, seed = 2)
  r <- rapid(d, s, c("x1", "x2"), "y", model_type = "lm", num_band_scale = "rank", seed = 1)
  u <- update(r, num_tau = 0.2)
  expect_identical(u$rule$scale, "rank")
  expect_equal(u$records$b, r$records$b)
  u2 <- update(r, num_band_width = 0.1)
  expect_gt(mean(u2$records$b), mean(r$records$b))
  expect_s3_class(rapid_test(r, n_permutations = 19, seed = 1), "rapid_test")
  expect_s3_class(rapid_threshold_select(r, seed = 1), "rapid_threshold")
  st <- rapid_suite(d, s, c("x1", "x2"), "y", model_type = c("lm", "cart"),
                    num_band_scale = "rank", seed = 1)
  expect_s3_class(st, "rapid_suite")
})

test_that("update refits when the band scale changes", {
  d <- sim_numeric(200, seed = 1)
  s <- noisy_copy(d, seed = 2)
  r <- rapid(d, s, c("x1", "x2"), "y", model_type = "lm", num_band_scale = "rank", seed = 1)
  u <- update(r, num_band_scale = "normal")
  f <- rapid(d, s, c("x1", "x2"), "y", model_type = "lm", num_band_scale = "normal", seed = 1)
  expect_identical(u$rule$scale, "normal")
  expect_equal(u$rapid, f$rapid)
  expect_equal(u$records$b, f$records$b)
})

test_that("a threshold fit keeps a rank or normal band in its call", {
  d <- sim_numeric(200, seed = 1)
  s <- noisy_copy(d, sd = 0.3, seed = 2)
  for (sc in c("rank", "normal")) {
    r <- rapid(d, s, c("x1", "x2"), "y", model_type = "lm", num_band_scale = sc, seed = 1)
    t <- rapid_threshold_select(r, n_permutations = 19, seed = 1)
    expect_false(is.na(t$threshold_star), info = sc)
    expect_identical(t$observed_rapid$rule$scale, sc)
    again <- eval(t$observed_rapid$call)
    expect_equal(again$rapid, t$observed_rapid$rapid, info = sc)
  }
})
