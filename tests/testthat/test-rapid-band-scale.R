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
