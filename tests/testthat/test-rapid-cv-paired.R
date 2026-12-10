copy_release <- function(d, ...) d
fresh_sample <- function(d, seed = 1, ...) sim_numeric(nrow(d), seed = 1000 + seed, signal = 0.8)
qi <- c("x1", "x2")

test_that("a copied release shows as participation effect, not as inference", {
  set.seed(11)
  d <- data.frame(x1 = rnorm(150), x2 = rnorm(150), y = 75 + 10 * rnorm(150))
  res <- rapid_synthesizer_cv(d, copy_release, qi, "y", k = 5, paired = TRUE, repeats = 2,
                              model_type = "lookup", num_band_scale = "normal", seed = 1)
  expect_s3_class(res, "rapid_cv")
  expect_gt(res$release_specific, 0.5)
  expect_lt(res$rapid_out, 0.2)
  expect_equal(res$release_specific, res$rapid_in - res$rapid_out)
  expect_equal(nrow(res$records), 150)
  expect_true(all(res$records$n_out == 2) && all(res$records$n_in == 8))
  expect_equal(res$release_specific_score, mean(res$records$d_score))
  expect_equal(nrow(res$repeats), 2)
  expect_length(res$flag_sums, 2)
  expect_equal(dim(res$flag_sums[[1]]), c(5, 5))
  out <- sum(vapply(res$flag_sums, function(m) sum(diag(m)), numeric(1)))
  all <- sum(vapply(res$flag_sums, sum, numeric(1)))
  expect_equal(out / (2 * 150), res$rapid_out)
  expect_equal((all - 5 * out) / (4 * 2 * 150), res$release_specific)
})

test_that("a release that does not depend on the sample has no participation effect", {
  d <- sim_numeric(150, seed = 1, signal = 0.8)
  res <- rapid_synthesizer_cv(d, fresh_sample, qi, "y", k = 5, paired = TRUE, repeats = 2,
                              model_type = "lm", seed = 1)
  expect_lt(abs(res$release_specific), 0.1)
})

test_that("the paired result is reproducible and the unpaired one unchanged", {
  d <- sim_numeric(120, seed = 1)
  a <- rapid_synthesizer_cv(d, copy_release, qi, "y", k = 4, paired = TRUE,
                            model_type = "lm", seed = 3)
  b <- rapid_synthesizer_cv(d, copy_release, qi, "y", k = 4, paired = TRUE,
                            model_type = "lm", seed = 3)
  expect_identical(a$records, b$records)
  u <- rapid_synthesizer_cv(d, copy_release, qi, "y", k = 4, model_type = "lm", seed = 3)
  expect_null(u$records)
  expect_null(u$release_specific)
  expect_false("rapid_in" %in% names(u$folds))
})

test_that("records keep their identity when target values are missing (Review Focus 5)", {
  d <- sim_numeric(150, seed = 1)
  d$y[c(3, 40, 77, 101, 150)] <- NA
  res <- suppressWarnings(
    rapid_synthesizer_cv(d, copy_release, qi, "y", k = 5, paired = TRUE,
                         model_type = "lm", seed = 1))
  expect_equal(nrow(res$records), 145)
  expect_false(anyNA(d$y[res$records$id]))
  expect_true(all(res$records$n_out == 1) && all(res$records$n_in == 4))
})

test_that("paired cross-validation works for a categorical target and checks its arguments", {
  d <- sim_categorical(150, seed = 1)
  res <- rapid_synthesizer_cv(d, copy_release, qi, "y", k = 5, paired = TRUE, seed = 1)
  expect_true(all(c("rapid_in", "rapid_out", "release_specific") %in% names(res)))
  expect_error(rapid_synthesizer_cv(d, copy_release, qi, "y", repeats = 0),
               class = "rapid_error_input")
  expect_error(rapid_synthesizer_cv(d, copy_release, qi, "y", paired = TRUE,
                                    baseline_data = d), class = "rapid_error_input")
})
