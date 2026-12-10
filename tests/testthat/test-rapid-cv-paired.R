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

test_that("the participation effect comes with standard error, interval and p-value", {
  set.seed(11)
  d <- data.frame(x1 = rnorm(150), x2 = rnorm(150), y = 75 + 10 * rnorm(150))
  res <- rapid_synthesizer_cv(d, copy_release, qi, "y", k = 5, paired = TRUE,
                              model_type = "lookup", num_band_scale = "normal", seed = 1)
  expect_equal(res$release_specific_se, sd(res$records$d_flag) / sqrt(150))
  expect_equal(res$release_specific_ci,
               res$release_specific + c(-1, 1) * qnorm(0.975) * res$release_specific_se)
  expect_lt(res$release_specific_p, 0.001)
  expect_equal(as.numeric(res$release_specific_p_perm), 1 / 120)
  expect_true(attr(res$release_specific_p_perm, "exact"))
  expect_equal(res$release_specific_normalized,
               (res$rapid_in - res$rapid_out) / (1 - res$rapid_out))
  out <- capture.output(print(res))
  expect_true(any(grepl("Inference (holdout)", out, fixed = TRUE)))
  expect_true(any(grepl("Participation effect", out, fixed = TRUE)))
  expect_s3_class(summary(res), "summary.rapid_cv")
  expect_equal(nrow(as.data.frame(res, what = "records")), 150)
  expect_equal(nrow(as.data.frame(res)), 5)
})

test_that("the permutation test permutes which fit is the held-out one", {
  m <- matrix(30, 5, 5)
  diag(m) <- 0                                  # flagged in every fit but the held-out one
  p <- .rapid_cv_perm_p(list(m), n = 150)
  expect_true(p$exact)
  expect_equal(p$n_perm, 120)
  expect_equal(p$p, 1 / 120)
  expect_equal(.rapid_cv_perm_p(list(matrix(12, 5, 5)), n = 150)$p, 1)
  rev_m <- matrix(0, 5, 5)
  diag(rev_m) <- 30                             # flagged only when held out
  expect_equal(.rapid_cv_perm_p(list(rev_m), n = 150)$p, 1)
  set.seed(1)
  mc <- .rapid_cv_perm_p(list(m, m, m, m), n = 150)
  expect_false(mc$exact)
  expect_equal(mc$n_perm, 9999)
  expect_equal(mc$p, 1 / 10000)
})

test_that("records are refused for an unpaired result", {
  d <- sim_numeric(120, seed = 1)
  u <- rapid_synthesizer_cv(d, copy_release, qi, "y", k = 4, model_type = "lm", seed = 3)
  expect_error(as.data.frame(u, what = "records"), class = "rapid_error_input")
  expect_false(any(grepl("Participation effect", capture.output(print(u)), fixed = TRUE)))
})

test_that("the column repetition and the settings follow paired, not repeats", {
  d <- sim_numeric(120, seed = 1)
  p1 <- rapid_synthesizer_cv(d, copy_release, qi, "y", k = 4, paired = TRUE,
                             model_type = "lm", seed = 3)
  expect_true("repetition" %in% names(p1$folds))
  expect_true(p1$settings$paired)
  expect_equal(p1$settings$repeats, 1)
  u1 <- rapid_synthesizer_cv(d, copy_release, qi, "y", k = 4, repeats = 1,
                             model_type = "lm", seed = 3)
  expect_false("repetition" %in% names(u1$folds))
  expect_false(u1$settings$paired)
  u2 <- rapid_synthesizer_cv(d, copy_release, qi, "y", k = 4, repeats = 2,
                             model_type = "lm", seed = 3)
  expect_equal(u2$settings$repeats, 2)
  expect_true(any(grepl("2 repetitions", format(u2), fixed = TRUE)))
  expect_false(any(grepl("repetitions", format(p1), fixed = TRUE)))
})

test_that("the fold metrics of the paired path equal those of the unpaired path", {
  d <- sim_numeric(120, seed = 1)
  p <- rapid_synthesizer_cv(d, copy_release, qi, "y", k = 4, paired = TRUE,
                            model_type = "lm", seed = 3)
  u <- rapid_synthesizer_cv(d, copy_release, qi, "y", k = 4, model_type = "lm", seed = 3)
  # rapid, chance and excess differ by design: the paired baseline is all of X and the
  # permutations draw from a different stream; the model metrics must agree
  metrics <- setdiff(names(u$folds), c("fold", "repetition", "n", "rapid", "chance", "excess",
                                       "rapid_in", "threshold"))
  expect_true(all(c("mae", "rmse") %in% metrics))
  expect_equal(p$folds[metrics], u$folds[metrics])
})
