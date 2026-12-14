# SPDX-FileCopyrightText: 2024-2026 Matthias Templ and riskutility contributors
# SPDX-License-Identifier: GPL-3.0-only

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
  expect_equal(nrow(res$repetitions), 2)
  expect_null(res$repeats)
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

test_that("a categorical target with missing values keeps every record in the folds (C1)", {
  d <- sim_categorical(150, seed = 1)
  d4 <- d
  d4$y[c(3, 40, 77, 101)] <- NA
  d1 <- d
  d1$y[77] <- NA
  for (dd in list(d4, d1)) {
    for (strat in c(TRUE, FALSE)) {
      res <- suppressWarnings(
        rapid_synthesizer_cv(dd, copy_release, qi, "y", k = 5, paired = TRUE, repeats = 2,
                             stratified = strat, seed = 1))
      expect_equal(nrow(res$records), 150)
      expect_true(all(res$records$n_out == 2))
      expect_true(all(res$records$n_in == 8))
      expect_false(anyNA(res$records$flag_out))
    }
  }
  # One warning about the missing values, not one per fit
  w <- 0
  withCallingHandlers(
    rapid_synthesizer_cv(d4, copy_release, qi, "y", k = 5, paired = TRUE, seed = 1),
    rapid_warning_missing_target = function(cnd) {
      w <<- w + 1
      invokeRestart("muffleWarning")
    })
  expect_equal(w, 1)
  # The unpaired stratified folds score every record as well
  u <- suppressWarnings(rapid_synthesizer_cv(d4, copy_release, qi, "y", k = 5, seed = 1))
  expect_equal(sum(u$folds$n), 150)
})

test_that("a character target with a class of one record runs paired (C1)", {
  d <- sim_categorical(150, seed = 1)
  d$y <- as.character(d$y)
  d$y[5] <- "rare"
  for (strat in c(TRUE, FALSE)) {
    res <- rapid_synthesizer_cv(d, copy_release, qi, "y", k = 5, paired = TRUE, repeats = 2,
                                stratified = strat, seed = 1)
    expect_equal(nrow(res$records), 150)
    expect_true(all(res$records$n_out == 2))
  }
})

test_that("the paired tally refuses a record that was never scored outside", {
  tally <- list(n_in = c(1, 1), n_out = c(1, 0), flag_in = c(0, 1), flag_out = c(0, 0),
                score_in = c(0, 0), score_out = c(0, 0))
  expect_error(.rapid_cv_paired(tally, list(matrix(0, 2, 2)), 1:2, 2, FALSE),
               class = "rapid_error_internal")
})

test_that("an unpaired call with holdout in ... reports the values of the folds (I1)", {
  d <- sim_numeric(120, seed = 1)
  ho <- sim_numeric(40, seed = 2)
  u <- rapid_synthesizer_cv(d, copy_release, qi, "y", k = 4, model_type = "lm",
                            holdout = ho, seed = 3)
  expect_equal(u$folds$rapid, vapply(u$fits, function(f) f$rapid, numeric(1)))
  expect_equal(u$folds$n, vapply(u$fits, function(f) f$n_total, numeric(1)))
  expect_equal(u$folds$chance, vapply(u$fits, function(f) f$chance, numeric(1)))
  expect_equal(u$rapid, mean(u$folds$rapid))
  u2 <- rapid_synthesizer_cv(d, copy_release, qi, "y", k = 4, model_type = "lm",
                             holdout = ho, store_predictions = FALSE, seed = 3)
  expect_equal(u2$folds$rapid, vapply(u2$fits, function(f) f$rapid, numeric(1)))
})

test_that("the permutation p-value equals a brute-force enumeration", {
  # Statistic written out from its definition: the participation effect when the
  # fit perm[g] is taken as the one that held fold g out
  brute <- function(ms, n) {
    k <- nrow(ms[[1]])
    perms <- as.matrix(expand.grid(rep(list(seq_len(k)), k)))
    perms <- perms[apply(perms, 1, function(p) length(unique(p)) == k), , drop = FALSE]
    effect <- function(sel) {
      out <- sum(mapply(function(m, p) sum(m[cbind(seq_len(k), p)]), ms, sel)) /
        (length(ms) * n)
      all <- sum(vapply(ms, sum, numeric(1)))
      inside <- (all - out * length(ms) * n) / ((k - 1) * n * length(ms))
      inside - out
    }
    observed <- effect(rep(list(seq_len(k)), length(ms)))
    grid <- as.matrix(expand.grid(rep(list(seq_len(nrow(perms))), length(ms))))
    stats <- apply(grid, 1, function(idx) {
      effect(lapply(seq_along(idx), function(r) perms[idx[r], ]))
    })
    mean(stats >= observed - 1e-12)
  }
  set.seed(4)
  m1 <- matrix(sample(0:12, 9, replace = TRUE), 3, 3)
  m2 <- matrix(sample(0:12, 9, replace = TRUE), 3, 3)
  p1 <- .rapid_cv_perm_p(list(m1), n = 30)
  expect_true(p1$exact)
  expect_equal(p1$n_perm, 6)
  expect_equal(p1$p, brute(list(m1), 30))
  p2 <- .rapid_cv_perm_p(list(m1, m2), n = 30)
  expect_true(p2$exact)
  expect_equal(p2$n_perm, 36)
  expect_equal(p2$p, brute(list(m1, m2), 30))
  expect_gt(p2$p, 0)
  expect_lt(p2$p, 1)
})

test_that("the print leaves out empty lines and the plot has a panel per repetition", {
  d <- sim_numeric(120, seed = 1)
  pt <- rapid_synthesizer_cv(d, copy_release, qi, "y", k = 4, paired = TRUE,
                             model_type = "lm", num_eval_method = "point", seed = 3)
  out <- c(format(pt), format(summary(pt)))
  expect_false(any(grepl("On scores", out, fixed = TRUE)))
  expect_false(any(grepl("SD of release_specific", out, fixed = TRUE)))
  expect_equal(sum(grepl("release_specific", format(pt), fixed = TRUE)), 0)
  p2 <- rapid_synthesizer_cv(d, copy_release, qi, "y", k = 4, paired = TRUE, repeats = 2,
                             model_type = "lm", seed = 3)
  expect_true(any(grepl("SD of release_specific", format(summary(p2)), fixed = TRUE)))
  expect_equal(nrow(summary(p2)$repetitions), 2)
  g <- suppressWarnings(plot(p2))
  expect_s3_class(g$facet, "FacetWrap")
  expect_equal(.rapid_cv_all_perms(3), unname(.rapid_cv_all_perms(3)))
})

test_that("the print says when the attacker line differs by fold", {
  d <- sim_numeric(120, seed = 1)
  u <- rapid_synthesizer_cv(d, copy_release, qi, "y", k = 4, model_type = "lm", seed = 3)
  expect_false(any(grepl("attacker line differs", format(u), fixed = TRUE)))
  u$fits[[2]]$attacker <- "something else"
  expect_true(any(grepl("attacker line differs", format(u), fixed = TRUE)))
})
