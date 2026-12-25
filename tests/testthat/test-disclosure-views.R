# SPDX-FileCopyrightText: 2024-2026 Matthias Templ and riskutility contributors
# SPDX-License-Identifier: GPL-3.0-only

view_fixture <- function() {
  X <- data.frame(
    k = c("a", "a", "b", "b", "c", "d", "e", "f"),
    t = c("yes", "no", "yes", "yes", "no", "no", "yes", "no"),
    w = c(3, 1, 2, 4, 5, 2, 3, 4),
    stringsAsFactors = FALSE
  )
  X$public <- X$k == "b"
  Y <- data.frame(
    k = c("a", "a", "b", "c", "d", "d", "f", "g", "g"),
    t = c("yes", "yes", "yes", "yes", "no", "yes", "no", "yes", "no"),
    stringsAsFactors = FALSE
  )
  list(X = X, Y = Y, weights = X$w, known = X$public)
}


dv_row <- function(df, metric, unit = "record", adjusted = FALSE) {
  hit <- df[df$metric == metric & df$unit == unit & df$adjusted == adjusted, , drop = FALSE]
  expect_identical(nrow(hit), 1L, info = paste(metric, unit, adjusted))
  hit
}

expect_totals <- function(df, metric, num, den, unit = "record", adjusted = FALSE) {
  r <- dv_row(df, metric, unit, adjusted)
  expect_equal(r$numerator, num, tolerance = 1e-12)
  expect_equal(r$denominator, den, tolerance = 1e-12)
  expect_equal(r$estimate, if (den == 0) NA_real_ else num / den, tolerance = 1e-12)
  expect_identical(r$status, if (den == 0) "N/A" else "INFO")
  invisible(r)
}

test_that("disclosure_views is exported with documented defaults", {
  expect_true(is.function(disclosure_views))
  expect_true("disclosure_views" %in% getNamespaceExports("riskutility"))
})

test_that("all-options combination has 53 rows and matches fixture", {
  f <- view_fixture()
  df <- disclosure_views(
    X = f$X, Y = f$Y, key_vars = "k", target_var = "t",
    compute = c("repu", "disco", "disdio", "tcap", "dcap"),
    survey_weights = f$weights, known = f$known, by_key = TRUE
  )
  expect_identical(nrow(df), 53L)
  expect_identical(anyDuplicated(df[c("metric", "unit", "adjusted")]), 0L)
  expect_identical(
    names(df),
    c("metric", "unit", "adjusted", "numerator", "denominator",
      "estimate", "baseline", "n_eligible", "n_excluded", "status")
  )

  # Four DCAP cases: explicit numerators from the revised verification gate.
  expect_totals(df, "DCAP", -1 / 6, 7, "record", FALSE)
  expect_totals(df, "DCAP", 0, 21, "survey", FALSE)
  expect_totals(df, "DCAP", -5 / 6, 5, "record", TRUE)
  expect_totals(df, "DCAP", -2, 15, "survey", TRUE)

  # Key view: both DiSCO cases.
  expect_totals(df, "DiSCO", 3, 6, "key", FALSE)
  expect_totals(df, "DiSCO", 2, 5, "key", TRUE)
})

test_that("all combinations preserve ordinary rows and avoid duplicate identity results", {
  f <- view_fixture()
  views <- function(...) disclosure_views(f$X, f$Y, "k", "t", ...)
  for (survey in c(TRUE,FALSE)) for (adj in c(TRUE,FALSE)) for (keys in c(TRUE,FALSE)) {
    v <- views(survey_weights = if (survey) "w", known = if (adj) "public", by_key = keys)
    expect_equal(nrow(v), (1 + survey) * (1 + 11 * (1 + adj)) + keys * (1 + 3 * (1 + adj)))
    expect_identical(anyDuplicated(v[c("metric", "unit", "adjusted")]), 0L)
    expect_totals(v, "repU", 2, 8)
    expect_totals(v, "DiSCO", 4, 8)
    expect_totals(v, "DiSDiO", 3, 8)
    if (survey) {
      expect_totals(v, "repU", 9, 24, "survey")
      expect_totals(v, "TCAP conditional", 13, 19, "survey")
      expect_totals(v, "TCAP certain", 10, 21, "survey")
      expect_totals(v, "CAP", 14, 21, "survey")
      if (adj) {
        expect_totals(v, "TCAP matched", 7, 15, "survey", TRUE)
        expect_totals(v, "DiSDiO", 4, 18, "survey", TRUE)
      }
    }
  }
  expect_equal(views(survey_weights = "w")$estimate, views(survey_weights = f$weights / 4)$estimate)
  v <- views(known = seq_len(nrow(f$X)) == 2, by_key = TRUE)
  expect_totals(v, "DiSDiO", 2, 6, "key", TRUE)
  expect_totals(v, "DiSCO", 3, 6, "key", TRUE)
  expect_totals(v, "DiSDiO", 3, 7, "record", TRUE)
  expect_totals(views(survey_weights = replace(f$weights, 2, 0)), "DiSDiO", 10, 23, "survey")
})

test_that("complete cases, zero denominators and numeric CAP categories stay aligned", {
  f <- view_fixture()
  f$X$t[1] <- NA
  v <- disclosure_views(f$X, f$Y, "k", "t", known = "public", survey_weights = "w")
  expect_totals(v, "DiSCO", 10, 21, "survey")
  expect_totals(v, "DiSCO", 4, 15, "survey", TRUE)
  expect_totals(v, "repU", 9, 24, "survey")
  v <- disclosure_views(f$X, f$Y, "k", "t", known = rep(TRUE,8), by_key = TRUE)
  expect_true(all(v$status[v$adjusted] == "N/A"))
  v <- disclosure_views(f$X, transform(f$Y, k = "z"), "k", "t")
  expect_totals(v, "TCAP matched", 0, 0)
  expect_totals(v, "CAP", 0, 0)
  x <- data.frame(k = 1:100, t = as.numeric(1:100))
  y <- transform(x, t = t + 0.01)
  v <- disclosure_views(x, y, "k", "t")
  expect_totals(v, "DiSCO", 0, 100)
  expect_equal(dv_row(v, "CAP")$estimate, dcap(x, y, "k", "t")$cap)
  expect_gt(dv_row(v, "CAP")$estimate, 0)
})

test_that("report options preserve summary, risk status and default structure", {
  f <- view_fixture()
  pair <- synth_pair(f$X[c("k","t")], f$Y, key_vars = "k", target_var = "t")
  sel <- c("repu","disco","disdio","tcap","dcap")
  r <- disclosure_report(pair, compute = sel, verbose = FALSE)
  v <- disclosure_report(pair, compute = sel, verbose = FALSE, by_key = TRUE,
                         survey_weights = f$weights, known = f$known)
  expect_false("views" %in% names(r))
  expect_identical(r$summary, v$summary)
  expect_identical(r$overall_risk, v$overall_risk)
  expect_equal(nrow(v$views), 41)
  expect_identical(summary(v)$views, v$views)
  expect_output(print(v), "DISCLOSURE VIEWS")
  expect_error(disclosure_report(f$X,f$Y,"k","t", distance_vars = "w", survey_weights = "w"))
  for (w in list(-f$weights, c(NA_real_, f$weights[-1]), 1, rep(0,8), rep(Inf,8), "missing"))
    expect_error(disclosure_views(f$X, f$Y,"k","t", survey_weights = w))
  for (k in list(TRUE, rep(NA,8), as.numeric(f$known)))
    expect_error(disclosure_views(f$X, f$Y,"k","t", known = k))
})

test_that("key groups are stable under permutation and masking", {
  f <- view_fixture()
  x <- data.table::as.data.table(f$X)
  before <- data.table::copy(x)
  v <- disclosure_views(x, f$Y, "k", "t", "attribution", "w", "public", TRUE)
  expect_identical(x, before)
  expect_false("repU" %in% v$metric)
  expect_equal(disclosure_views(f$X[8:1, ], f$Y[9:1, ], "k", "t",
                                "attribution", "w", "public", TRUE), v)
  id <- disclosure_views(x, f$Y, "k", compute = "privacy", by_key = TRUE)
  expect_totals(id, "repU", 2, 6, "key")
  none <- suppressMessages(disclosure_views(x, f$Y[0, ], "k", "t", by_key = TRUE))
  expect_true(all(none$status == "N/A"))
  zero <- disclosure_views(x, f$Y, "k", "t", survey_weights = as.numeric(f$known),
                           known = "public")
  expect_totals(zero, "DiSCO", 0, 0, "survey", TRUE)
  expect_error(disclosure_views(x, f$Y, "k", "t", survey_weights = "k"), "distinct")
})
