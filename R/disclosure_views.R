# SPDX-FileCopyrightText: 2024-2026 Matthias Templ and riskutility contributors
# SPDX-License-Identifier: GPL-3.0-only

# Optional WP13 views. The legacy measures and the default report do not use
# this path.

.dv_abort <- function(...) stop(paste0(...), call. = FALSE)

.dv_resolve <- function(arg, value, X) {
  if (is.null(value)) return(NULL)
  if (is.character(value)) {
    if (length(value) != 1L || is.na(value) || !nzchar(value)) {
      .dv_abort(arg, " must be NULL, a vector aligned to the original rows, or one column name.")
    }
    if (!value %in% names(X)) .dv_abort(arg, " column '", value, "' is missing from the original data.")
    value <- X[[value]]
  }
  if (length(value) != nrow(X)) {
    .dv_abort(arg, " must have one value per original row (no recycling).")
  }
  if (arg == "survey_weights") {
    if (!is.numeric(value) || !is.null(dim(value))) .dv_abort(arg, " must be a numeric vector.")
    value <- as.numeric(value)
    if (any(!is.finite(value)) || any(value < 0)) .dv_abort(arg, " must contain finite nonnegative values.")
    if (!is.finite(sum(value))) .dv_abort("Non-finite accumulated survey weights.")
    if (sum(value) <= 0) .dv_abort(arg, " must contain at least one positive value.")
  } else {
    if (!is.logical(value) || !is.null(dim(value))) .dv_abort(arg, " must be a logical vector.")
    if (anyNA(value)) .dv_abort(arg, " must not contain missing values.")
  }
  value
}

.dv_expand <- function(compute) {
  choices <- c("repu", "disco", "disdio", "tcap", "dcap")
  if (!length(compute)) .dv_abort("Select at least one disclosure measure.")
  if (!is.character(compute) || anyNA(compute)) {
    .dv_abort("compute must be a character vector of supported selections.")
  }
  compute <- tolower(compute)
  if ("all" %in% compute) return(choices)
  if ("attribution" %in% compute) compute <- c(setdiff(compute, "attribution"), choices[-1L])
  if ("privacy" %in% compute) compute <- c(setdiff(compute, "privacy"), "repu")
  unknown <- setdiff(tolower(compute), choices)
  if (length(unknown)) {
    .dv_abort("Unsupported compute selection(s): ", paste(unknown, collapse = ", "), ".")
  }
  choices[choices %in% unique(tolower(compute))]
}

.dv_row <- function(metric, unit, adjusted, numerator, denominator,
                    baseline = NA_real_, n_eligible, n_excluded, status = NULL) {
  if (is.null(status)) status <- if (is.finite(numerator) && denominator > 0) "INFO" else "N/A"
  estimate <- if (status == "INFO") numerator / denominator else NA_real_
  data.frame(metric = metric, unit = unit, adjusted = adjusted,
             numerator = as.numeric(numerator), denominator = as.numeric(denominator),
             estimate = as.numeric(estimate), baseline = as.numeric(baseline),
             n_eligible = as.integer(n_eligible), n_excluded = as.integer(n_excluded),
             status = as.character(status), stringsAsFactors = FALSE)
}

#' Disclosure views for a paired original and released data frame
#'
#' Computes exact-match disclosure measures with optional survey weights,
#' externally known rows and key-level aggregation.
#'
#' @param X Original data frame.
#' @param Y Released data frame.
#' @param key_vars Character vector of key columns.
#' @param target_var Optional target column for attribution measures.
#' @param compute Character vector of measures or groups. Supported values are
#'   \code{"all"}, \code{"attribution"}, \code{"privacy"}, \code{"repu"}, \code{"disco"},
#'   \code{"disdio"}, \code{"tcap"} and \code{"dcap"}.
#' @param survey_weights Optional numeric vector aligned to original rows or
#'   one original column name.
#' @param known Optional logical vector aligned to original rows or one
#'   original column name. Known rows are excluded only from adjusted
#'   attribution scoring.
#' @param by_key Logical; add distinct-key results.
#' @details
#' Every original row has unit weight in the record view. The survey view
#' weights the original contributions, leaving observed key counts and
#' released conditional probabilities unchanged. Supply finite nonnegative
#' weights with positive total. The key view counts distinct original keys
#' with at least one qualifying row. Unmatched keys remain in the denominator.
#' For adjusted attribution scores, known rows leave the scoring set after
#' classifying keys and targets. Identity calculations use complete keys.
#' Attribution uses complete keys and targets. CAP uses the pooled numeric
#' categories of \code{\link{tcap}}. DiSCO uses exact targets.
#' @param na.rm Remove incomplete records separately for each analysis.
#' @return A data frame with columns metric, unit, adjusted, numerator,
#'   denominator, estimate, baseline, n_eligible, n_excluded and status.
#'   Counts of eligible and excluded rows are unweighted. Undefined estimates
#'   have status N/A. CAP and differential CAP use the synthetic modal share
#'   as baseline. All other rows have no baseline.
#' @examples
#' x <- data.frame(k = c("a", "a", "b"), t = c("yes", "no", "yes"))
#' y <- data.frame(k = c("a", "a", "b"), t = c("yes", "yes", "yes"))
#' disclosure_views(x, y, "k", "t", compute = "disco")
#' @export
disclosure_views <- function(X, Y, key_vars, target_var = NULL, compute = "all",
                             survey_weights = NULL, known = NULL, by_key = FALSE, na.rm = TRUE) {
  if (!is.data.frame(X) || !is.data.frame(Y)) .dv_abort("X and Y must be data frames.")
  if (!is.character(key_vars) || !length(key_vars) || anyNA(key_vars) || any(!nzchar(key_vars))) {
    .dv_abort("Provide one or more non-empty key column names.")
  }
  if (anyDuplicated(key_vars)) .dv_abort("key_vars must be unique.")
  if (!is.null(target_var) && (length(target_var) != 1L || !is.character(target_var) ||
                               is.na(target_var) || !nzchar(target_var) || target_var %in% key_vars)) {
    .dv_abort("Provide one target column name distinct from key_vars.")
  }
  if (!is.logical(by_key) || length(by_key) != 1L || is.na(by_key)) .dv_abort("by_key must be TRUE or FALSE.")
  if (anyDuplicated(names(X)) || anyDuplicated(names(Y))) .dv_abort("Column names must be unique.")
  X <- as.data.frame(X)
  Y <- as.data.frame(Y)
  missing_X <- setdiff(c(key_vars, target_var), names(X))
  missing_Y <- setdiff(c(key_vars, target_var), names(Y))
  if (length(missing_X)) .dv_abort("Variables missing in X: ", paste(missing_X, collapse = ", "), ".")
  if (length(missing_Y)) .dv_abort("Variables missing in Y: ", paste(missing_Y, collapse = ", "), ".")
  for (v in c(key_vars, target_var)) {
    if (!identical(class(X[[v]]), class(Y[[v]]))) .dv_abort("Variable ", v, " has a different class in X and Y.")
  }
  aux <- c(if (is.character(survey_weights)) survey_weights, if (is.character(known)) known)
  if (any(aux %in% c(key_vars, target_var))) .dv_abort("Auxiliary columns must be distinct from keys and target.")
  w <- .dv_resolve("survey_weights", survey_weights, X)
  known <- .dv_resolve("known", known, X)
  sel <- .dv_expand(compute)
  if (is.null(target_var) && any(sel != "repu")) {
    if (!"repu" %in% sel) .dv_abort("target_var is required for attribution measures.")
    message("Attribution views skipped because target_var is missing.")
    sel <- "repu"
  }
  if (!is.null(known) && !any(sel != "repu")) message("known only applies to attribution measures.")
  if (by_key && !any(sel %in% c("repu","disco","disdio"))) {
    message("by_key requires repu, disco or disdio.")
  }
  eligible <- function(z) if (na.rm) complete.cases(z) else rep(TRUE, nrow(z))
  rows <- list()
  append_row <- function(...) rows[[length(rows) + 1L]] <<- .dv_row(...)
  weights <- list(record = rep(1, nrow(X)))
  if (!is.null(w)) weights$survey <- w

  if ("repu" %in% sel) {
    ix <- eligible(X[key_vars])
    iy <- eligible(Y[key_vars])
    n <- sum(ix)
    singleton <- logical(n)
    n_keys <- 0L
    if (n) {
      ids <- .disclosure_keys(X[ix, , drop = FALSE], Y[iy, , drop = FALSE], key_vars)
      counts <- tabulate(ids$x)
      n_keys <- sum(counts > 0L)
      singleton <- counts[ids$x] == 1L & tabulate(ids$y, nbins = length(counts))[ids$x] == 1L
    }
    if (!any(iy)) message("No complete released keys. Identity estimates unavailable.")
    for (unit in names(weights)) {
      mass <- weights[[unit]][ix]
      append_row("repU", unit, FALSE, if (any(iy)) sum(mass[singleton]) else NA_real_,
                 sum(mass), n_eligible = n, n_excluded = 0L)
    }
    if (by_key) append_row("repU", "key", FALSE, if (any(iy)) sum(singleton) else NA_real_,
                           n_keys, n_eligible = n, n_excluded = 0L)
  }

  if (any(sel != "repu")) {
    vars <- c(key_vars, target_var)
    ix <- eligible(X[vars])
    x <- X[ix, vars, drop = FALSE]
    y <- Y[eligible(Y[vars]), vars, drop = FALSE]
    n <- nrow(x)
    available <- nrow(y) > 0L
    if (!available) message("No complete released keys and targets. Attribution estimates unavailable.")
    correct <- both <- matched <- certain <- unambiguous <- logical(n)
    p <- numeric(n)
    baseline <- NA_real_
    if (n) {
      keys <- .disclosure_keys(x, y, key_vars)
      if (available && any(sel %in% c("disco", "disdio"))) {
        pairs <- .disclosure_keys(x, y, vars)
        correct <- pairs$x %in% pairs$y & .homogeneous_keys(keys$y, pairs$y)[keys$x]
        both <- correct & .homogeneous_keys(keys$x, pairs$x)[keys$x]
      }
      # Reuse the standalone CAP categories and matches before exclusions.
      if (available && any(sel %in% c("tcap", "dcap"))) {
        cap <- tcap(x, y, key_vars, target_var, na.rm = FALSE)
        p <- cap$tcap_scores
        matched <- !is.na(p)
        p[!matched] <- 0
        certain <- cap$is_certain
        unambiguous <- cap$is_disclosive
        baseline <- cap$baseline
      }
    }
    for (adj in if (is.null(known)) FALSE else c(FALSE, TRUE)) {
      use <- if (adj) !known[ix] else rep(TRUE, n)
      excluded <- sum(!use)
      for (unit in c(names(weights), if (by_key) "key")) {
        mass <- if (unit != "key") weights[[unit]][ix]
        total <- function(flag) {
          selected <- use & flag
          if (unit == "key") {
            if (!n) return(0L)
            return(length(unique(keys$x[selected])))
          }
          sum(mass[selected])
        }
        den <- total(TRUE)
        add <- function(metric, num, denom = den, base = NA_real_) {
          append_row(metric, unit, adj, if (available) num else NA_real_,
                     denom, base, n, excluded)
        }
        if ("disco" %in% sel) add("DiSCO", total(correct))
        if ("disdio" %in% sel) add("DiSDiO", total(both))
        if (all(c("disco", "disdio") %in% sel)) add("DiSCO - DiSDiO", total(correct) - total(both))
        if (unit == "key") next
        if ("tcap" %in% sel) {
          add("TCAP conditional", total(p == 1), total(unambiguous))
          add("TCAP matched", total(p == 1), total(matched))
          add("TCAP certain", total(certain), total(matched))
          add("Matched keys", total(matched))
          add("Unmatched keys", total(!matched))
          add("Unambiguous predictions", total(unambiguous))
        }
        if ("dcap" %in% sel) {
          num <- sum(mass[use] * p[use])
          matched_mass <- total(matched)
          add("CAP", num, matched_mass, baseline)
          add("DCAP", if (matched_mass) num - matched_mass * baseline else 0,
              matched_mass, baseline)
        }
      }
    }
  }
  do.call(rbind, rows)
}
