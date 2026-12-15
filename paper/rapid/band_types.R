## band_types.R -- the band types compared in Experiments I, J and K (riskutility >= 0.3.0)
## Every band has the form B_i = [T^-1(T(y_i) - w), T^-1(T(y_i) + w)] on a scale T:
##   abs     T(y) = y                (value scale, absolute error)
##   pct     T(y) ~ log y            (value scale, symmetric relative error)
##   rank    T(y) = F(y)             (rank scale)
##   normal  T(y) = qnorm(F(y))      (normal scale)
## "pct10" is the relative band with a fixed tolerance of 10 %. "abs" and "pct" are calibrated per
## target so that the mean baseline b is 0.10, the mean baseline of the defaults of rank (0.05)
## and normal (0.178). "point" is the rule without baseline (point prediction within 10 %),
## kept as reference (Table 5 of the paper).

## Share of the reference values strictly inside (lo, hi)
share_in <- function(lo, hi, ref) {
  ys <- sort(ref)
  (findInterval(hi, ys, left.open = TRUE) - findInterval(lo, ys)) / length(ys)
}

## Tolerance of a value band with mean baseline b_target
calibrate_eps <- function(y, metric, b_target = 0.10, delta = 0.01) {
  y <- y[!is.na(y)]
  f <- function(e) {
    bb <- riskutility:::.rapid_band_bounds(y, metric, e, delta)
    mean(share_in(bb$lo, bb$hi, y)) - b_target
  }
  up <- if (metric == "absolute") diff(range(y)) else 1.99
  stats::uniroot(f, c(1e-8, up), tol = 1e-10)$root
}

## Arguments of rapid() for each band type, for the original target values y
band_rules <- function(y, types = c("point", "pct10", "abs", "pct", "rank", "normal")) {
  all <- list(
    point  = function() list(num_eval_method = "point", num_epsilon = 0.1),
    pct10  = function() list(num_eval_method = "band", num_band_scale = "value",
                             num_error_metric = "symmetric", num_epsilon = 0.1, num_tau = 0.3),
    abs    = function() list(num_eval_method = "band", num_band_scale = "value",
                             num_error_metric = "absolute",
                             num_epsilon = calibrate_eps(y, "absolute"), num_tau = 0.3),
    pct    = function() list(num_eval_method = "band", num_band_scale = "value",
                             num_error_metric = "symmetric",
                             num_epsilon = calibrate_eps(y, "symmetric"), num_tau = 0.3),
    rank   = function() list(num_eval_method = "band", num_band_scale = "rank", num_tau = 0.3),
    normal = function() list(num_eval_method = "band", num_band_scale = "normal", num_tau = 0.3))
  out <- lapply(all[types], function(f) tryCatch(f(), error = function(e) NULL))
  out[!vapply(out, is.null, logical(1))]  # a calibration can fail, e.g. for a point mass
}

## Share of flagged records by position of the true value (fifths of the original values)
flags_by_position <- function(y, at_risk) {
  pos <- cut(rank(y, ties.method = "average") / length(y), c(0, .2, .4, .6, .8, 1),
             include.lowest = TRUE, labels = paste0("pos", 1:5))
  v <- tapply(as.numeric(at_risk), pos, mean)
  as.data.frame(as.list(v))
}
