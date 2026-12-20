# SPDX-FileCopyrightText: 2024-2026 Matthias Templ and riskutility contributors
# SPDX-License-Identifier: GPL-3.0-only

wp13_pair <- function() {
  # a: mixed original, b: correct, c: wrong, d: copied twice,
  # e: unmatched, f: mixed synthetic, g: singleton in both.
  x <- data.frame(k = c("a","a","b","b","c","d","e","f","g"),
                  t = c("x","y","y","y","x","x","y","x","y"))
  y <- data.frame(k = c("a","b","c","d","d","f","f","g","z","z"),
                  t = c("x","y","y","x","x","x","y","y","y","x"))
  synth_pair(x, y, key_vars = "k", target_var = "t")
}

test_that("repU and singleton copies have different populations", {
  pair <- wp13_pair()
  r <- repu(pair$original, pair$synthetic, vars = "k")
  expect_equal(r$n_unique_train, 5)
  expect_equal(r$n_unique_synthetic, 4)
  expect_equal(r$n_unique_matched, 4)
  expect_equal(r$n_repu, 2)
  expect_equal(r$repu, 2/9)
  expect_equal(r$ims, 6/10)
  twice <- repu(data.frame(k = "a"), data.frame(k = c("a","a")))
  expect_equal(twice$n_identical, 2)
  expect_equal(twice$n_repu, 0)
})

test_that("DiSCO and DiSDiO count people in the original file", {
  pair <- wp13_pair()
  r <- disco(pair)
  expect_equal(r$n_disco_original, 5)
  expect_equal(r$n_disdio, 4)
  expect_equal(r$pct_disco_original, 100 * 5/9)
  expect_equal(disdio(pair)$pct_disdio, 100 * 4/9)
  expect_equal(r$n_disco_potential, 6)
  expect_equal(r$n_disco_certain, 5)
  expect_equal(disdio(pair$original, pair$synthetic, "k", "t"), disdio(pair))
})

test_that("report separates conditional, matched, certain and marginal rates", {
  pair <- wp13_pair()
  r <- disclosure_report(pair, compute = c("repu","disco","disdio","tcap","dcap"),
                         verbose = FALSE)
  v <- setNames(as.numeric(r$summary$value), r$summary$metric)
  expect_equal(unname(v[c("repU", "UiOiS", "DiSCO", "DiSDiO", "DiSCO - DiSDiO")]),
               round(c(2, 4, 5, 4, 1)/9, 6))
  expect_equal(unname(v[c("TCAP conditional", "TCAP matched", "TCAP certain")]),
               round(c(5/7, 5/8, 4/8), 6))
  expect_equal(v[["CAP"]], 5.5/8)
  expect_equal(v[["DCAP"]], 5.5/8 - 0.5)
  expect_equal(r$summary$reference[r$summary$metric == "TCAP conditional"], "5/7")
  expect_equal(disclosure_report(pair, compute = "disdio", verbose = FALSE)$summary$metric,
               "DiSDiO")
  expect_true("repU" %in% disclosure_report(pair$original, pair$synthetic, "k",
                                            compute = "repu", verbose = FALSE)$summary$metric)
})

test_that("missing matches or ambiguous targets give undefined conditional TCAP", {
  x <- data.frame(k = c("a","a"), t = c("x","y"))
  r <- disclosure_report(x, x, "k", "t", compute = "tcap", verbose = FALSE)
  expect_equal(r$summary$status[r$summary$metric == "TCAP conditional"], "N/A")
  expect_equal(r$overall_risk, "N/A")
  y <- transform(x, k = "b")
  r <- disclosure_report(x, y, "k", "t", compute = c("dcap","tcap","disco"), verbose = FALSE)
  expect_false(any(r$summary$status %in% c("PASS", "ERROR")))
  expect_equal(r$results$disco$n_disco_original, 0)
  expect_equal(r$results$tcap$n_unmatched, 2)
})

test_that("tuple matching is invariant to delimiters, factor levels and row order", {
  x <- data.frame(a = c("a|b","a",NA), b = c("c","b|c","d"), t = factor(c("x","y","z")))
  y <- transform(x[2:1, ], t = factor(c("y","x"), levels = c("z","y","x")))
  keys <- c("a","b")
  expect_equal(repu(x,y,keys)$n_repu, 2)
  expect_equal(disco(x,y,keys,"t")$n_disdio, 2)
  expect_equal(tcap(x,y,keys,"t")$tcap_conditional, 100)
  expect_equal(dcap(x,y,keys,"t")$cap, 1)
  y$t[1] <- NA
  expect_equal(disdio(x,y,keys,"t")$pct_disdio, 50)
  expect_equal(repu(x,y,keys)$n_repu, 2)
})

test_that("exact disclosure never groups nearby numeric targets", {
  x <- data.frame(k = 1:100, t = as.numeric(1:100))
  y <- transform(x, t = t + 0.01)
  expect_equal(disco(x,y,"k","t")$n_disco_original, 0)
  expect_equal(disdio(x,y,"k","t")$n_disdio, 0)
  x$t <- 1
  expect_equal(dcap(x,x,"k","t")$dcap, 0)
  expect_equal(tcap(x,x,"k","t")$tcap_conditional, 100)
})

test_that("summaries retain the original counts and grouped selections", {
  pair <- wp13_pair()
  expect_equal(summary(disco(pair))$n_disdio, 4)
  report <- disclosure_report(pair, compute = c("repu", "disco", "disdio", "tcap"),
                              verbose = FALSE)
  expect_output(print(summary(report)), "DiSDiO")
  expect_equal(report$n_info, nrow(report$summary))
  expect_error(disdio(pair$original, pair$synthetic, "k"), "target_var")
})
