# SPDX-FileCopyrightText: 2024-2026 Matthias Templ and riskutility contributors
# SPDX-License-Identifier: GPL-3.0-only

#' RAPID Over the Band Width
#'
#' Shows RAPID and its chance level as a curve over the width of the band. With
#' one width the result can be misleading: on the normal-score scale, where
#' all records are equally uncertain, the share at risk can jump from 0 to
#' over 50 percent within a small range of widths. The curve shows where that
#' happens. The stored attack of a \code{rapid} object is scored again at each
#' width. The model is not fitted again.
#'
#' The width is the half width of the band on the scale of the object. On the
#' rank scale it is a share of the records (0.05 is 5 percentiles), on the
#' normal-score scale it is in standard deviations of the normal scores, and on
#' the value scale it is the tolerance \code{num_epsilon} (a proportion for the
#' relative error metrics, in the units of the target for the absolute metric).
#' The threshold of the object stays fixed at its value, also if it was
#' calibrated by permutation. The permutations of the chance level are drawn
#' anew at each width, with the number \code{n_perm} of the object.
#'
#' @param x for \code{rapid_width_curve()}, an object of class \code{"rapid"}
#'   for a numeric target with the band rule, fitted with
#'   \code{store_predictions = TRUE}. For the \code{print()} and \code{plot()}
#'   methods, the result of \code{rapid_width_curve()}.
#' @param widths numeric vector of band widths. The default grid is
#'   \code{seq(0.05, 0.6, by = 0.05)} on the normal-score scale,
#'   \code{seq(0.01, 0.15, by = 0.01)} on the rank scale and
#'   \code{seq(0.02, 0.3, by = 0.02)} on the value scale with a relative
#'   metric. For the absolute metric there is no default, because the tolerance
#'   is in the units of the target.
#' @param seed optional seed, set once before the first width.
#' @param ... not used.
#'
#' @return An object of class \code{c("rapid_width_curve", "data.frame")} with
#'   one row per width and the columns \code{width}, \code{rapid}, \code{chance}
#'   (mean share flagged under permuted true values, \code{NA} if
#'   \code{n_perm = 0}) and \code{excess} (\code{rapid - chance}). The
#'   attribute \code{scale} holds the band scale. \code{plot()} draws RAPID
#'   (solid) and the chance level (dotted) against the width and returns the
#'   ggplot object, invisibly.
#'
#' @seealso \code{\link{rapid}}, \code{\link{rapid_threshold_select}}.
#' @family rapid
#' @author Oscar Thees, Matthias Templ
#' @examples
#' \donttest{
#' set.seed(42)
#' X <- data.frame(age = sample(20:60, 150, replace = TRUE),
#'                 hours = sample(10:50, 150, replace = TRUE))
#' X$income <- 20000 + 600 * X$age + 300 * X$hours + rnorm(150, 0, 5000)
#' Y <- X
#' Y$income <- Y$income + rnorm(150, 0, 3000)
#' r <- rapid(X, Y, key_vars = c("age", "hours"), target_var = "income",
#'            model_type = "lm", num_band_scale = "normal", seed = 1)
#' cv <- rapid_width_curve(r, seed = 1)
#' cv
#' plot(cv)
#' }
#'
#' @export
rapid_width_curve <- function(x, widths = NULL, seed = NULL) {
  if (!inherits(x, "rapid")) {
    .rapid_abort("'x' must be an object of class \"rapid\".", "input")
  }
  .rapid_require(x, "version")
  if (is.null(x$attack)) {
    .rapid_abort(c("The object does not hold the attacker's predictions; re-run rapid() ",
                   "with store_predictions = TRUE."), "input")
  }
  if (x$is_categorical) {
    .rapid_abort("A width curve needs a numeric target; the target is categorical.", "input")
  }
  rule <- x$rule
  if (is.null(widths)) {
    widths <- .rule_width_grid(rule)
    if (is.null(widths)) {
      .rapid_abort(c("The absolute error metric has no default grid of widths: its tolerance ",
                     "is in the units of the target. Give 'widths'."), "input")
    }
  }
  if (!is.numeric(widths) || length(widths) == 0 || anyNA(widths)) {
    .rapid_abort("'widths' must be a numeric vector without missing values.", "input")
  }
  if (!is.null(seed)) set.seed(seed)
  res <- lapply(widths, function(w) {
    fit <- .rapid_rescore(x, .rule_set_width(rule, w), n_perm = x$n_perm,
                          threshold_rule = "fixed", perm_level = x$perm_level, call = x$call)
    c(rapid = fit$rapid, chance = fit$chance)
  })
  res <- do.call(rbind, res)
  out <- data.frame(width = widths, rapid = res[, "rapid"], chance = res[, "chance"],
                    row.names = NULL)
  out$excess <- out$rapid - out$chance
  structure(out, scale = rule$scale,
            class = c("rapid_width_curve", "data.frame"))
}

#' @rdname rapid_width_curve
#' @export
print.rapid_width_curve <- function(x, ...) {
  cat("RAPID over the band width (scale: ", attr(x, "scale"), ")\n", sep = "")
  print(as.data.frame(x), row.names = FALSE, ...)
  invisible(x)
}

#' @rdname rapid_width_curve
#' @export
plot.rapid_width_curve <- function(x, ...) {
  df <- as.data.frame(x)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$width)) +
    ggplot2::geom_line(ggplot2::aes(y = .data$rapid),
                       color = "steelblue", linewidth = 1) +
    ggplot2::geom_line(ggplot2::aes(y = .data$chance),
                       color = "grey50", linetype = "dotted", linewidth = 0.8) +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      x = paste0("Band width (", attr(x, "scale"), " scale)"),
      y = "RAPID",
      title = "RAPID over the band width",
      subtitle = "Solid = observed, dotted = chance level"
    )
  print(p)
  invisible(p)
}
