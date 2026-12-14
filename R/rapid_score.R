# SPDX-FileCopyrightText: 2024-2026 Matthias Templ and riskutility contributors
# SPDX-License-Identifier: GPL-3.0-only

# RAPID scoring core: tolerance band, baseline, gain and the rule classes
#
# A *rule* says how one record is scored and when it is flagged. Each rule is a
# subclass of `rapid_rule` with one `.rule_score()` method. Adding a rule means
# adding one branch in `.rapid_rule()` and one method here; nothing outside this
# file may branch on the name of a rule.

# ---- Error metrics and tolerance band ----------------------------------------

.rapid_metrics <- c("symmetric", "stabilised_relative", "absolute")

.rapid_unknown_metric <- function(metric) {
  .rapid_abort(c("Unknown error metric '", metric, "'. Use one of: ",
                 paste(.rapid_metrics, collapse = ", "), "."), "input")
}

#' Error of a value against the true value
#' @noRd
.rapid_error <- function(y, v, metric, delta) {
  switch(metric,
    symmetric = 2 * abs(y - v) / (abs(y) + abs(v) + 2 * delta),
    stabilised_relative = abs(y - v) / (abs(y) + delta),
    absolute = abs(y - v),
    .rapid_unknown_metric(metric)
  )
}

#' Tolerance band around each true value
#'
#' The open interval of values `v` with `e(y, v) < epsilon`, solved in closed
#' form for each error metric.
#'
#' @param y Numeric vector of true values.
#' @param metric One of `"symmetric"`, `"stabilised_relative"`, `"absolute"`.
#' @param epsilon Tolerance on the internal scale (a proportion for the two
#'   relative metrics).
#' @param delta Smoothing constant of the relative metrics.
#' @return Data frame with the columns `lo` and `hi`.
#' @noRd
.rapid_band_bounds <- function(y, metric, epsilon, delta) {
  switch(metric,
    absolute = data.frame(lo = y - epsilon, hi = y + epsilon),
    stabilised_relative = {
      w <- epsilon * (abs(y) + delta)
      data.frame(lo = y - w, hi = y + w)
    },
    symmetric = {
      # Solved for a >= 0; negative values follow by symmetry (v -> -v).
      a <- abs(y)
      if (epsilon >= 2) {
        # The symmetric error never reaches 2, so every value is inside.
        lo <- rep(-Inf, length(a))
        hi <- rep(Inf, length(a))
      } else {
        hi <- (a * (2 + epsilon) + 2 * epsilon * delta) / (2 - epsilon)
        lo <- (a * (2 - epsilon) - 2 * epsilon * delta) / (2 + epsilon)
        # Band crosses zero: below zero the error is 2 (a - v) / (a - v + 2 delta)
        crosses <- lo < 0
        lo[crosses] <- a[crosses] - 2 * epsilon * delta / (2 - epsilon)
      }
      neg <- y < 0
      data.frame(lo = ifelse(neg, -hi, lo), hi = ifelse(neg, -lo, hi))
    },
    .rapid_unknown_metric(metric)
  )
}

# Scales of the tolerance band: the value scale with an error metric, the rank
# scale and the normal-score scale with a width
.rapid_band_scales <- c("value", "rank", "normal")

# Same message as .rapid_choice() gives for the argument num_band_scale of rapid()
.rapid_unknown_scale <- function(scale) {
  .rapid_abort(c("'num_band_scale' must be one of: ",
                 paste0("\"", .rapid_band_scales, "\"", collapse = ", "), "."), "input")
}

#' Default width of a band on the rank or normal-score scale
#'
#' Rank: 0.05, so a band holds about 10 % of the original values. Normal:
#' `sqrt(2) * qnorm(0.55)`, which gives a mean baseline of about 10 %. The
#' value scale has no width (`NULL`): its band is set by the error metric.
#' @noRd
.rapid_default_width <- function(scale) {
  switch(scale,
    value = NULL,
    rank = 0.05,
    normal = sqrt(2) * stats::qnorm(0.55),
    .rapid_unknown_scale(scale))
}

#' Band bounds on the rank or normal-score scale
#'
#' Positions come from the mid-distribution function of the original values
#' (`ref_y`). On the rank scale the band is the position plus or minus `width`;
#' on the normal scale it is the normal score plus or minus `width`, mapped
#' back to a position. The band is the open interval between the nearest
#' original values whose position is at least `width` away, so the bounds are
#' original values (or infinite) and follow monotone transformations exactly.
#' A tied value is always inside its band. A value outside the original range
#' gets a one-sided band.
#' @param y Values for which bounds are computed.
#' @param ref_y Original values that define the positions.
#' @param scale `"rank"` or `"normal"`.
#' @param width Half width on the chosen scale.
#' @return Data frame with columns `lo` and `hi`, one row per element of `y`.
#' @noRd
.rapid_band_bounds_scale <- function(y, ref_y, scale, width) {
  d <- sort(unique(ref_y))                      # distinct original values
  n <- length(ref_y)
  s <- sort(ref_y)
  below <- findInterval(d, s, left.open = TRUE)  # number of ref < d
  upto <- findInterval(d, s)                     # number of ref <= d
  u_d <- (below + upto) / (2 * n)               # mid position of each distinct value
  u <- (findInterval(y, s, left.open = TRUE) + findInterval(y, s)) / (2 * n)
  p <- switch(scale,
    rank = list(lo = u - width, hi = u + width),
    normal = {
      z <- stats::qnorm(pmin(pmax(u, 1 / (2 * n)), 1 - 1 / (2 * n)))
      list(lo = stats::pnorm(z - width), hi = stats::pnorm(z + width))
    },
    .rapid_unknown_scale(scale))
  tol <- 1e-9                                    # a value at distance `width` is outside
  i_lo <- findInterval(p$lo + tol, u_d)                          # last d with u_d <= p_lo
  i_hi <- findInterval(p$hi - tol, u_d, left.open = TRUE) + 1L   # first d with u_d >= p_hi
  data.frame(lo = ifelse(i_lo < 1L, -Inf, d[pmax(i_lo, 1L)]),
             hi = ifelse(i_hi > length(d), Inf, d[pmin(i_hi, length(d))]))
}

#' Marginal baseline of a numeric target
#'
#' Share of the reference values strictly inside each band, counted on the
#' sorted values.
#' @noRd
.rapid_baseline_num <- function(lo, hi, ref_y) {
  s <- sort(ref_y)
  n_below_hi <- findInterval(hi, s, left.open = TRUE)  # number of s <  hi
  n_upto_lo <- findInterval(lo, s)                      # number of s <= lo
  (n_below_hi - n_upto_lo) / length(s)
}

#' Normalised gain over the baseline
#'
#' The gain is `(g - b) / (1 - b)`, and 0 where `b = 1` (no gain is possible).
#' @noRd
.rapid_gain <- function(g, b) {
  r <- numeric(length(g))
  open <- b < 1
  r[open] <- (g[open] - b[open]) / (1 - b[open])
  r
}

# ---- Predictive distributions --------------------------------------------------
# Task 1 defines the grid type; the exact types follow in rapid_models.R.

#' Predictive distribution given as a grid of values per record
#' @param D Numeric matrix, one row per record.
#' @noRd
.pdist_grid <- function(D) {
  if (!is.matrix(D) || !is.numeric(D)) {
    .rapid_abort("A grid distribution needs a numeric matrix with one row per record.",
                 "input")
  }
  structure(list(D = D, n = nrow(D)), class = c("rapid_pdist_grid", "rapid_pdist"))
}

#' Probability mass of a predictive distribution inside open intervals
#' @param pd A `rapid_pdist` object.
#' @param lo,hi Interval bounds, one per record.
#' @noRd
.pdist_mass <- function(pd, lo, hi) UseMethod(".pdist_mass")

#' @exportS3Method .pdist_mass rapid_pdist_grid
#' @noRd
.pdist_mass.rapid_pdist_grid <- function(pd, lo, hi) {
  rowMeans(pd$D > lo & pd$D < hi)
}

# ---- Rules -------------------------------------------------------------------

# Properties of each rule. This table and the `.rule_score()` methods are the
# only places that know the rules by name. `threshold_arg` is the argument of
# rapid() that sets the threshold.
.rapid_rule_spec <- function(method) {
  switch(as.character(method)[1],
    band = list(score_var = "r", direction = "above", gain = TRUE, numeric = TRUE,
                score_label = "Normalized Gain", default = 0.3,
                threshold_arg = "num_tau"),
    point = list(score_var = "error", direction = "below", gain = FALSE, numeric = TRUE,
                 score_label = "Prediction Error", default = NULL,
                 threshold_arg = "num_epsilon"),
    RCS_marginal = list(score_var = "r", direction = "above", gain = TRUE, numeric = FALSE,
                        score_label = "Normalized Gain", default = 0.3,
                        threshold_arg = "cat_tau",
                        # A threshold of 1 or more belongs to the rule of 0.2.0
                        above_one = c(" cat_tau = 1 was the default of cat_eval_method = ",
                                      "\"RCS_conditional\", the rule of riskutility 0.2.0. ",
                                      "Add cat_eval_method = \"RCS_conditional\" for that ",
                                      "rule.")),
    RCS_conditional = list(score_var = "ratio", direction = "above", gain = FALSE,
                           numeric = FALSE, score_label = "Relative Score", default = 1,
                           threshold_arg = "cat_tau"),
    NCE = list(score_var = "nce", direction = "above", gain = FALSE, numeric = FALSE,
               score_label = "Risk Score", default = 0.5, threshold_arg = "cat_tau"),
    .rapid_abort(c("Unknown evaluation method '", method, "'. Use \"band\" or \"point\" ",
                   "for a numeric target and \"RCS_marginal\", \"RCS_conditional\" or ",
                   "\"NCE\" for a categorical one."), "input")
  )
}

#' Default flag threshold of an evaluation method
#' @noRd
.rapid_default_tau <- function(method) .rapid_rule_spec(method)$default

#' Scoring rule
#'
#' @param method `"band"`, `"point"`, `"RCS_marginal"`, `"RCS_conditional"` or
#'   `"NCE"`.
#' @param threshold Flag threshold. For `"point"` it is the tolerance.
#' @param metric,epsilon,delta Error metric, tolerance and smoothing constant
#'   (numeric rules on the value scale only).
#' @param scale Scale of the tolerance band: `"value"`, `"rank"` or `"normal"`.
#'   Only the band rule takes a scale other than `"value"`.
#' @param width Half width of the band on the rank or normal-score scale.
#'   `NULL` takes `.rapid_default_width(scale)`.
#' @return A list of class `c("rapid_rule_<method>", "rapid_rule")`. The
#'   constructor sets `score_var` (the record column that is compared with the
#'   threshold), `direction` (`"above"` or `"below"`) and `gain` (is the score a
#'   normalised gain over a marginal baseline). A numeric rule also carries
#'   `scale` and `width`; under a scale other than `"value"` the fields
#'   `metric`, `epsilon` and `delta` are `NULL`.
#' @noRd
.rapid_rule <- function(method, threshold = NULL, metric = NULL, epsilon = NULL,
                        delta = NULL, scale = "value", width = NULL) {
  spec <- .rapid_rule_spec(method)
  if (is.null(threshold)) threshold <- spec$default
  if (!is.character(scale) || length(scale) != 1 || !scale %in% .rapid_band_scales) {
    .rapid_unknown_scale(scale)
  }
  if (scale != "value" && method != "band") {
    .rapid_abort(c("num_band_scale = \"", scale, "\" needs the band rule of a numeric ",
                   "target; the rule \"", method, "\" has no band on that scale."), "input")
  }

  # Where the score is the error itself (point rule), the threshold is the
  # tolerance: a given tolerance takes the place of the threshold.
  tolerance_is_threshold <- spec$numeric && spec$direction == "below"
  if (tolerance_is_threshold && !is.null(epsilon)) threshold <- epsilon
  if (!is.numeric(threshold) || length(threshold) != 1 || is.na(threshold)) {
    .rapid_abort("The threshold of a rule must be a single number.", "input")
  }
  # A gain is at most 1, so a threshold of 1 or more flags nothing, and a
  # negative one flags records on which the attacker does worse than the baseline
  if (spec$gain && (threshold < 0 || threshold >= 1)) {
    .rapid_abort(c("'", spec$threshold_arg, "' is a threshold on a gain between 0 and 1 and must ",
                   "be at least 0 and below 1, not ", format(threshold), ".",
                   if (threshold >= 1) spec$above_one), "input")
  }
  rule <- list(method = method, threshold = threshold,
               metric = NULL, epsilon = NULL, delta = NULL, scale = NULL, width = NULL,
               score_var = spec$score_var, direction = spec$direction, gain = spec$gain,
               score_label = spec$score_label)
  if (spec$numeric && scale != "value") {
    if (is.null(width)) width <- .rapid_default_width(scale)
    .rapid_check_width(scale, width)
    rule["scale"] <- list(scale)
    rule["width"] <- list(width)
  } else if (spec$numeric) {
    rule["scale"] <- list("value")
    if (is.null(metric) || !metric %in% .rapid_metrics) {
      .rapid_abort(c("A numeric rule needs an error metric: ",
                     paste(.rapid_metrics, collapse = ", "), "."), "input")
    }
    if (is.null(delta)) delta <- 0.01
    if (!is.numeric(delta) || length(delta) != 1 || is.na(delta) || delta < 0) {
      .rapid_abort("'num_delta' must be a single non-negative number.", "input")
    }
    rule["metric"] <- list(metric)
    rule["delta"] <- list(delta)
    rule["epsilon"] <- list(if (tolerance_is_threshold) threshold else epsilon)
    if (!is.numeric(rule$epsilon) || length(rule$epsilon) != 1 || is.na(rule$epsilon) ||
        rule$epsilon <= 0) {
      .rapid_abort("The tolerance of a numeric rule must be a single positive number.",
                   "tolerance")
    }
  }
  structure(rule, class = c(paste0("rapid_rule_", method), "rapid_rule"))
}

#' Check the width of a band on the rank or normal-score scale
#' @noRd
.rapid_check_width <- function(scale, width) {
  max_width <- if (scale == "rank") 0.5 else Inf
  if (!is.numeric(width) || length(width) != 1 || !is.finite(width) || width <= 0 ||
      width > max_width) {
    .rapid_abort(c("'num_band_width' must be a single number above 0",
                   if (scale == "rank") " and at most 0.5" else "",
                   " for num_band_scale = \"", scale, "\", not ", format(width), "."),
                 "tolerance")
  }
  invisible(width)
}

#' Build the rule from the flat arguments of `rapid()`
#'
#' @param is_categorical Type of the target.
#' @param num,cat Lists of the numeric (`method, metric, epsilon, epsilon_type,
#'   delta, tau, band_scale, band_width`) and categorical (`method, tau`)
#'   arguments.
#' @noRd
.rapid_make_rule <- function(is_categorical, num, cat) {
  if (is_categorical) {
    tau <- if (is.null(cat$tau)) .rapid_default_tau(cat$method) else cat$tau
    return(.rapid_rule(cat$method, tau))
  }
  if (!identical(num$band_scale, "value")) {
    # A band on the rank or normal-score scale has a width, not a tolerance
    return(.rapid_rule(num$method, num$tau, scale = num$band_scale, width = num$band_width))
  }
  tol <- .rapid_resolve_tolerance(num$metric, num$epsilon, num$epsilon_type)
  .rapid_rule(num$method, num$tau, tol$metric, tol$epsilon, num$delta)
}

#' Flag records by comparing their score with the threshold of the rule
#' @noRd
.rule_flag <- function(rule, score) {
  flag <- if (rule$direction == "below") score < rule$threshold else score > rule$threshold
  !is.na(flag) & flag
}

#' Replace the threshold of a rule
#'
#' Under the point rule the threshold is the tolerance, so both change.
#' @noRd
.rule_set_threshold <- function(rule, value) {
  rule$threshold <- value
  if (rule$direction == "below") rule$epsilon <- value
  rule
}

#' Replace the width of a band rule
#'
#' The width is the half width on the rank or normal-score scale and the
#' tolerance (`epsilon`, in the units of the metric) on the value scale.
#' @param rule A band rule.
#' @param width A single positive number.
#' @noRd
.rule_set_width <- function(rule, width) {
  .rule_check_band(rule)
  if (rule$scale != "value") {
    .rapid_check_width(rule$scale, width)
    rule$width <- width
  } else {
    if (!is.numeric(width) || length(width) != 1 || !is.finite(width) || width <= 0) {
      .rapid_abort("The tolerance of a numeric rule must be a single positive number.",
                   "tolerance")
    }
    rule$epsilon <- width
  }
  rule
}

#' Default grid of band widths for a band rule
#' @return A numeric vector, or `NULL` where the rule has no default grid
#'   (the absolute metric on the value scale: its tolerance is in the units of
#'   the target).
#' @noRd
.rule_width_grid <- function(rule) {
  .rule_check_band(rule)
  switch(rule$scale,
    normal = seq(0.05, 0.6, by = 0.05),
    rank = seq(0.01, 0.15, by = 0.01),
    value = if (rule$metric != "absolute") seq(0.02, 0.3, by = 0.02),
    .rapid_unknown_scale(rule$scale))
}

#' Is the rule a band rule?
#' @noRd
.rule_is_band <- function(rule) inherits(rule, "rapid_rule_band")

#' Refuse a rule that is not a band rule
#' @return The rule, invisibly.
#' @noRd
.rule_check_band <- function(rule) {
  if (!.rule_is_band(rule)) {
    .rapid_abort("Only the band rule of a numeric target has a band width.", "input")
  }
  invisible(rule)
}

# A threshold or tolerance in a printed rule: four significant digits, so that
# a threshold calibrated by permutation does not print with all its digits
.rule_number <- function(v) format(v, digits = 4)

.rule_tolerance_label <- function(rule) {
  if (identical(rule$scale, "rank")) {
    return(paste("\u00b1", .rule_number(100 * rule$width), "percentiles"))
  }
  if (identical(rule$scale, "normal")) {
    return(paste("\u00b1", .rule_number(rule$width), "SD of the normal scores"))
  }
  tol <- if (rule$metric == "absolute") {
    .rule_number(rule$epsilon)
  } else {
    paste(.rule_number(100 * rule$epsilon), "%")
  }
  paste0(gsub("_", " ", rule$metric, fixed = TRUE), " error < ", tol)
}

#' @export
format.rapid_rule <- function(x, ...) {
  # Fallback for a rule subclass without its own format method
  paste0(x$method, ": ", x$score_var, if (x$direction == "below") " < " else " > ",
         .rule_number(x$threshold))
}

#' @export
format.rapid_rule_band <- function(x, ...) {
  paste0("band: ", .rule_tolerance_label(x), ", gain > ", .rule_number(x$threshold))
}

#' @export
format.rapid_rule_point <- function(x, ...) {
  paste0("point: ", .rule_tolerance_label(x))
}

#' @export
format.rapid_rule_RCS_marginal <- function(x, ...) {
  paste0("RCS_marginal: gain over the marginal baseline > ", .rule_number(x$threshold))
}

#' @export
format.rapid_rule_RCS_conditional <- function(x, ...) {
  paste0("RCS_conditional: ratio to the class-conditional baseline > ",
         .rule_number(x$threshold))
}

#' @export
format.rapid_rule_NCE <- function(x, ...) {
  paste0("NCE: normalised cross-entropy score > ", .rule_number(x$threshold))
}

#' Score records under a rule
#'
#' @param rule A `rapid_rule`.
#' @param pred The attacker's prediction: a probability matrix with the class
#'   names as column names (categorical target), or
#'   `list(point = <numeric>, dist = <rapid_pdist>)` (numeric target).
#' @param y True values of the scored records.
#' @param ref_y Reference values for the marginal baseline (usually `y`).
#' @return Data frame with the record columns of the rule, one row per record.
#' @noRd
.rule_score <- function(rule, pred, y, ref_y) UseMethod(".rule_score")

#' Reference values of the baseline of an attack
#'
#' The values of `baseline_data` (`attack$ref_y`) when `rapid()` was given
#' them, the true values of the scored records otherwise.
#' @noRd
.rapid_ref_y <- function(attack) {
  if (is.null(attack$ref_y)) attack$y else attack$ref_y
}

#' Scores under permuted true values
#'
#' The attacker is held fixed: each record keeps its prediction, the true values
#' are permuted, and the baseline is that of the permuted value (the reference
#' values stay the observed ones). Draws come from the current random stream.
#'
#' @param attack A `rapid_attack`.
#' @param rule A `rapid_rule`.
#' @param n_perm Number of permutations.
#' @param ref_y Reference values of the baseline (the original values, or those
#'   of `baseline_data`; for a holdout they differ from the permuted values).
#' @return Numeric matrix, one row per record and one column per permutation,
#'   holding the score of the rule.
#' @noRd
.rapid_null <- function(attack, rule, n_perm, ref_y = .rapid_ref_y(attack)) {
  y <- attack$y
  null <- vapply(seq_len(n_perm), function(k) {
    .rule_score(rule, attack$pred, y[sample.int(length(y))], ref_y)[[rule$score_var]]
  }, numeric(length(y)))
  # One record: vapply() returns a vector
  matrix(null, nrow = length(y), ncol = n_perm)
}

.rule_check_numeric <- function(pred, y, need_dist) {
  if (!is.list(pred) || !is.numeric(pred$point) || length(pred$point) != length(y)) {
    .rapid_abort("Numeric predictions must hold one point prediction per record.", "input")
  }
  if (need_dist && (!inherits(pred$dist, "rapid_pdist") || pred$dist$n != length(y))) {
    .rapid_abort(c("The band method needs a predictive distribution with one entry per ",
                   "record."), "input")
  }
  invisible(TRUE)
}

#' Band bounds of a band rule
#'
#' The one place that chooses between the value band and a band on the rank or
#' normal-score scale.
#' @param rule A band rule.
#' @param y Values for which bounds are computed.
#' @param ref_y Original target values.
#' @return Data frame with columns `lo` and `hi`, one row per element of `y`.
#' @noRd
.rule_band <- function(rule, y, ref_y) {
  if (!is.null(rule$scale) && rule$scale != "value") {
    .rapid_band_bounds_scale(y, ref_y, rule$scale, rule$width)
  } else {
    .rapid_band_bounds(y, rule$metric, rule$epsilon, rule$delta)
  }
}

#' @exportS3Method .rule_score rapid_rule_band
#' @noRd
.rule_score.rapid_rule_band <- function(rule, pred, y, ref_y) {
  .rule_check_numeric(pred, y, need_dist = TRUE)
  band <- .rule_band(rule, y, ref_y)
  g <- .pdist_mass(pred$dist, band$lo, band$hi)
  b <- .rapid_baseline_num(band$lo, band$hi, ref_y)
  data.frame(predicted_value = as.numeric(pred$point), band_lo = band$lo,
             band_hi = band$hi, g = g, b = b, r = .rapid_gain(g, b))
}

#' @exportS3Method .rule_score rapid_rule_point
#' @noRd
.rule_score.rapid_rule_point <- function(rule, pred, y, ref_y) {
  .rule_check_numeric(pred, y, need_dist = FALSE)
  band <- .rapid_band_bounds(y, rule$metric, rule$epsilon, rule$delta)
  data.frame(predicted_value = as.numeric(pred$point),
             error = .rapid_error(y, as.numeric(pred$point), rule$metric, rule$delta),
             b = .rapid_baseline_num(band$lo, band$hi, ref_y))
}

# Probability of the true class and the predicted class, shared by the
# categorical rules.
.rule_class_probs <- function(pred, y) {
  P <- if (is.data.frame(pred)) as.matrix(pred) else pred
  if (!is.matrix(P) || !is.numeric(P) || is.null(colnames(P)) || nrow(P) != length(y)) {
    .rapid_abort(c("Class predictions must be a probability matrix with one row per ",
                   "record and the class names as column names."), "input")
  }
  col <- match(as.character(y), colnames(P))
  if (anyNA(col)) {
    .rapid_abort(c("No predicted probability for the class(es): ",
                   paste(unique(as.character(y)[is.na(col)]), collapse = ", "), "."),
                 "input")
  }
  list(P = P, g = unname(P[cbind(seq_len(nrow(P)), col)]),
       predicted_class = .rapid_predicted_class(P))
}

# The class with the highest predicted probability (the first one on ties)
.rapid_predicted_class <- function(P) {
  P <- if (is.data.frame(P)) as.matrix(P) else P
  colnames(P)[max.col(P, ties.method = "first")]
}

#' @exportS3Method .rule_score rapid_rule_RCS_marginal
#' @noRd
.rule_score.rapid_rule_RCS_marginal <- function(rule, pred, y, ref_y) {
  p <- .rule_class_probs(pred, y)
  share <- table(as.character(ref_y)) / length(ref_y)
  b <- as.numeric(share[as.character(y)])
  b[is.na(b)] <- 0                      # class absent from the reference values
  data.frame(predicted_class = p$predicted_class, g = p$g, b = b,
             r = .rapid_gain(p$g, b), stringsAsFactors = FALSE)
}

#' @exportS3Method .rule_score rapid_rule_RCS_conditional
#' @noRd
.rule_score.rapid_rule_RCS_conditional <- function(rule, pred, y, ref_y) {
  p <- .rule_class_probs(pred, y)
  # Baseline: mean probability of the true class among the records of that class
  b <- as.numeric(stats::ave(p$g, as.character(y)))
  data.frame(predicted_class = p$predicted_class, g = p$g, b = b, ratio = p$g / b,
             stringsAsFactors = FALSE)
}

#' @exportS3Method .rule_score rapid_rule_NCE
#' @noRd
.rule_score.rapid_rule_NCE <- function(rule, pred, y, ref_y) {
  p <- .rule_class_probs(pred, y)
  nce <- 1 + log(pmax(p$g, 1e-10)) / log(ncol(p$P))
  data.frame(predicted_class = p$predicted_class, g = p$g, nce = nce,
             stringsAsFactors = FALSE)
}
