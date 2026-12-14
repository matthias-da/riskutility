# SPDX-FileCopyrightText: 2024-2026 Matthias Templ and riskutility contributors
# SPDX-License-Identifier: GPL-3.0-only

test_that("the width curve rescores a fit over a grid of widths", {
  d <- sim_numeric(300, seed = 1, signal = 0.9)
  s <- noisy_copy(d, seed = 2)
  r <- rapid(d, s, c("x1", "x2"), "y", model_type = "lm", num_band_scale = "normal", seed = 1)
  cv <- rapid_width_curve(r, seed = 1)
  expect_s3_class(cv, "rapid_width_curve")
  expect_named(cv, c("width", "rapid", "chance", "excess"))
  expect_equal(cv$width, seq(0.05, 0.6, by = 0.05))
  expect_equal(cv$excess, cv$rapid - cv$chance)
  at <- rapid_width_curve(r, widths = r$rule$width, seed = 1)
  expect_equal(at$rapid, r$rapid)
  expect_s3_class(plot(cv), "ggplot")
})

test_that("the width curve refuses what it cannot rescore", {
  d <- sim_numeric(120, seed = 1)
  s <- noisy_copy(d, seed = 2)
  qi <- c("x1", "x2")
  r_abs <- rapid(d, s, qi, "y", model_type = "lm", num_error_metric = "absolute",
                 num_epsilon = 2, seed = 1)
  expect_error(rapid_width_curve(r_abs), class = "rapid_error_input")
  expect_s3_class(rapid_width_curve(r_abs, widths = c(1, 2, 4)), "rapid_width_curve")
  r_cat <- rapid(to_classes(d), to_classes(s, ref = d), qi, "y", seed = 1)
  expect_error(rapid_width_curve(r_cat), class = "rapid_error_input")
  r_np <- rapid(d, s, qi, "y", model_type = "lm", store_predictions = FALSE, seed = 1)
  expect_error(rapid_width_curve(r_np), class = "rapid_error_input")
})

test_that("the width curve has default grids per scale and checks its widths", {
  d <- sim_numeric(200, seed = 1)
  s <- noisy_copy(d, seed = 2)
  qi <- c("x1", "x2")
  r_rank <- rapid(d, s, qi, "y", model_type = "lm", num_band_scale = "rank", seed = 1)
  w_rank <- rapid_width_curve(r_rank, seed = 1)
  expect_equal(w_rank$width, seq(0.01, 0.15, by = 0.01))
  expect_identical(attr(w_rank, "scale"), "rank")
  expect_output(print(w_rank), "scale: rank", fixed = TRUE)
  expect_error(rapid_width_curve(r_rank, widths = 0), class = "rapid_error_tolerance")
  expect_error(rapid_width_curve(r_rank, widths = 0.6), class = "rapid_error_tolerance")
  r_val <- rapid(d, s, qi, "y", model_type = "lm", seed = 1)
  w_val <- rapid_width_curve(r_val, seed = 1)
  expect_equal(w_val$width, seq(0.02, 0.3, by = 0.02))
  expect_identical(attr(w_val, "scale"), "value")
  r_np <- rapid(d, s, qi, "y", model_type = "lm", num_band_scale = "rank", n_perm = 0,
                seed = 1)
  w_np <- rapid_width_curve(r_np, widths = c(0.05, 0.1))
  expect_true(all(is.na(w_np$chance)))
  expect_equal(w_np$rapid[1], r_np$rapid)
})
