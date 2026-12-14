# SPDX-FileCopyrightText: 2024-2026 Matthias Templ and riskutility contributors
# SPDX-License-Identifier: GPL-3.0-only

#' Cross-Validation of Synthesizer Disclosure Risk
#'
#' @description
#' Answers the question how much a synthesis method lets an attacker infer
#' about persons whose records were not used for the synthesis. The original
#' data are split into \code{k} folds. In each fold the synthesizer is trained
#' on the other folds, and \code{\link{rapid}} scores the records of the
#' left-out fold against that release. Every fold is one call of
#' \code{rapid()}, so the fold values come with their chance level and excess.
#'
#' The scored records are never among the records the synthesizer saw. The
#' result measures the inference from the quasi-identifiers that the method
#' transmits, as the \code{holdout} of \code{rapid()} does. It does not
#' measure whether the method reproduces its training records. A synthesizer
#' that returns its training data unchanged gets a cross-validated excess near
#' zero when the target does not depend on the quasi-identifiers (see the
#' second example). To assess a release, call \code{rapid()} on the release
#' itself, with a holdout where one exists. With \code{paired = TRUE} the
#' attacker of each fold scores the training records as well, and the
#' difference of the two shares measures the participation effect (see the
#' section "Inference and participation effect").
#'
#' @section Inference and participation effect:
#' Under \code{paired = TRUE} every fold is one call of \code{rapid()} on the
#' training records with the left-out fold as \code{holdout} and all original
#' records as \code{baseline_data}. One attacker thus scores the records that
#' were used for its release and records that were not. Over the folds each
#' record is scored \code{repeats} times outside and \code{repeats * (k - 1)}
#' times inside the training data. \code{rapid_out}, the share flagged outside,
#' is the inference: the release conveys what holds in the population and hits
#' persons who were not in the data alike. \code{release_specific}, the share
#' flagged inside minus the share flagged outside, is the participation effect:
#' what the release gives away about the records it was made from. Three cases
#' show how to read the two numbers.
#' \describe{
#'   \item{A synthesizer that draws an independent sample}{The release does not
#'     depend on the training records. Inside and outside are scored alike, and
#'     \code{release_specific} is about 0, whatever \code{rapid_out} is.}
#'   \item{A synthesizer that copies its training records}{The attacker finds
#'     the training records in the release, \code{release_specific} is large.}
#'   \item{A copy when the target does not depend on the
#'     quasi-identifiers}{There is nothing to infer: \code{rapid_out} (and
#'     \code{rapid}) is about 0, while \code{release_specific} stays large.
#'     The unpaired cross-validation sees only the first number.}
#' }
#'
#' The participation effect comes with a standard error, a Wald interval and
#' two tests. The standard error is \eqn{s_d / \sqrt{n}}{sd(d_flag) /
#' sqrt(n)}, where \eqn{s_d} is the standard deviation of the per-record
#' difference \code{d_flag}; the interval is the effect \eqn{\pm 1.96} standard
#' errors, and the Wald p-value is one-sided for \code{release_specific > 0}.
#' The records of a fold share the synthetic data and the attacker, and the
#' repetitions share the records, so the interval and the Wald p-value are a
#' rough guide, as the fold interval is, in particular when few records are
#' flagged. The permutation test assumes that
#' under the null it does not matter in which fit a fold was held out. It
#' permutes, in every repetition, which fit counts as the one that held a fold
#' out, so it keeps the records of a fold together. With one repetition its
#' smallest p-value is \code{1 / factorial(k)}. It enumerates all
#' permutations when \code{factorial(k)^repeats} is at most 10000, and else
#' draws 9999 random ones from the current random-number state, so with
#' \code{seed = NULL} the p-value varies between calls.
#' \code{release_specific_normalized} is \code{(rapid_in - rapid_out) / (1 -
#' rapid_out)}, the form of the risk of Anonymeter (Giomi et al. 2023).
#'
#' With \code{repeats > 1} and \code{paired = FALSE} the fold interval uses
#' \code{k * repeats} fold values that reuse the same records. Repetitions make
#' it narrower without adding independent information.
#'
#' @param X A data frame of original (confidential) records. A
#'   \code{synth_pair} is not accepted, because the synthetic data of each
#'   fold come from \code{synthesizer}.
#' @param synthesizer A function that takes a data frame, the training records
#'   of a fold, as its first argument and returns a synthetic data frame with
#'   at least the columns \code{key_vars} and \code{target_var}, of the same
#'   types as in \code{X}. The number of rows is free. If it has a \code{seed}
#'   argument (or \code{...}), it receives one seed per fold, see \code{seed}.
#'   If \code{NULL}, \code{synthpop::syn()} with its default methods is used,
#'   and the package synthpop must be installed.
#' @param key_vars character vector with the names of the quasi-identifiers
#' @param target_var character, name of the sensitive variable (the target)
#' @param k Number of folds, a whole number of at least 2 and at most
#'   \code{nrow(X)} (default 5). Each fold scores about \code{nrow(X) / k}
#'   records against a release made from the other records.
#' @param stratified Logical. Use stratified folds for a categorical
#'   target (default \code{TRUE})?
#' @param paired Logical (default \code{FALSE}). If \code{TRUE}, the attacker
#'   of each fold scores the training records and the left-out records, and the
#'   result holds the per-record shares and the participation effect, see the
#'   section "Inference and participation effect". \code{holdout},
#'   \code{baseline_data} and \code{store_predictions} cannot be passed in
#'   \code{...} then. For a numeric target under \code{na_strategy = "drop"}
#'   (the default of \code{rapid()}) the records with a missing target are
#'   removed before the folds are drawn, with a warning. A categorical target
#'   becomes a factor on the values of all records before the folds are drawn,
#'   and a missing value becomes the level \code{"missing"}, with one warning.
#'   The synthesizer and every fit receive these prepared records.
#' @param repeats Number of repetitions of the cross-validation, a whole number
#'   of at least 1 (default 1). Each repetition draws new folds. With
#'   \code{repeats > 1}, or under \code{paired = TRUE}, the table \code{folds}
#'   has the column \code{repetition}, and the statistics run over the folds of all
#'   repetitions.
#' @param seed Optional random seed. There is no default. With a seed, the
#'   folds are drawn from it and the synthesizer of fold \eqn{i} of repetition
#'   \eqn{r} receives \code{seed + (r - 1) * k + i} (\code{seed + i} with one
#'   repetition) when it has a \code{seed} argument (or \code{...}).
#'   A synthesizer without one draws from the random stream the seed started.
#'   The attacker of each fold and its permutations draw from that stream as
#'   well. \code{rapid()} is called without a seed of its own, and \code{seed}
#'   is not passed on to it. The whole result is reproducible for a given
#'   \code{seed}. With a seed, \code{set.seed()} is called and the random
#'   stream of the session is not restored afterwards. In a simulation, set
#'   the seed once before the loop and leave \code{seed = NULL}, or pass a
#'   different seed in every replication.
#' @param verbose Logical. Print progress messages (default \code{FALSE})?
#' @param ... Additional arguments passed to \code{\link{rapid}} in every fold
#'   (e.g. \code{model_type}, \code{cat_tau}, \code{num_tau}, \code{n_perm}).
#'   \code{Y} is refused, because the synthetic data come from
#'   \code{synthesizer}. The old argument names \code{original_data},
#'   \code{quasi_identifiers} and \code{sensitive_attribute} are accepted
#'   as aliases of \code{X}, \code{key_vars} and \code{target_var}.
#' @param return_details,return_all_records Deprecated and ignored, with a
#'   warning of class \code{"rapid_warning_deprecated"}. The object always
#'   holds the per-fold table \code{folds} and the fold objects \code{fits}.
#'
#' @return An object of class \code{"rapid_cv"} with components:
#' \describe{
#'   \item{folds}{Data frame with one row per fold: \code{fold},
#'     \code{n} (records of the test split), \code{rapid},
#'     \code{chance}, \code{excess}, the model metrics and the
#'     \code{threshold} of the fold (it differs between folds under
#'     \code{threshold_rule = "permutation"}). With \code{repeats > 1}
#'     or \code{paired = TRUE} it starts with the column \code{repetition}.
#'     Under \code{paired = TRUE} the values belong to the left-out records
#'     (the holdout of the fold), and the column \code{rapid_in} holds RAPID
#'     on the training records.}
#'   \item{fits}{List of the \code{rapid} objects of the folds.}
#'   \item{cv_summary}{List with \code{mean}, \code{sd}, \code{se},
#'     \code{median}, \code{min}, \code{max}, \code{ci_lower},
#'     \code{ci_upper} of the fold-level RAPID values, their
#'     \code{mean_chance} and \code{mean_excess} (\code{NA} with
#'     \code{n_perm = 0}), the mean of each model metric (for example
#'     \code{mean_mae}) and, for a categorical target, \code{sd_accuracy}.}
#'   \item{rapid, chance, excess}{Means over the folds. Under \code{paired =
#'     TRUE} these are the values of the left-out records, so \code{rapid}
#'     equals \code{rapid_out} up to the fold sizes.}
#'   \item{rule}{The scoring rule, taken from the first fold. Under a
#'     permutation threshold the print adds the range of the fold thresholds.}
#'   \item{method, threshold, model_type, attacker}{Method and threshold of
#'     the rule, the attacker model and its settings line, all taken from the
#'     first fold. When the attacker line differs between folds (a tuned node
#'     size, the size of a pruned tree), the print says so.}
#'   \item{settings}{List of the settings: \code{k}, \code{cv_type},
#'     \code{stratified}, \code{is_categorical}, \code{n_original},
#'     \code{target_var}, \code{key_vars}, \code{paired}, \code{repeats}.}
#' }
#' Under \code{paired = TRUE} the object has in addition:
#' \describe{
#'   \item{records}{Data frame with one row per record: \code{id} (the row of
#'     \code{X}), \code{n_in}, \code{n_out} (the number of fits that scored it
#'     inside and outside the training data), \code{flag_in}, \code{flag_out}
#'     (the share of those fits that flagged it), \code{score_in},
#'     \code{score_out} (its mean score, \code{NA} unless the rule is a gain
#'     rule), \code{d_flag = flag_in - flag_out} and \code{d_score = score_in -
#'     score_out}.}
#'   \item{rapid_in, rapid_out}{\code{mean(flag_in)} and \code{mean(flag_out)}.}
#'   \item{release_specific}{\code{rapid_in - rapid_out}, the participation
#'     effect on the flags.}
#'   \item{release_specific_se, release_specific_ci}{The standard error
#'     \code{sd(records$d_flag) / sqrt(nrow(records))} and the interval
#'     \code{release_specific} \eqn{\pm} \code{qnorm(0.975)} standard errors.}
#'   \item{release_specific_p}{One-sided Wald p-value of
#'     \code{release_specific > 0}; \code{NA} when the standard error is 0.}
#'   \item{release_specific_p_perm}{p-value of the permutation test of
#'     \code{release_specific > 0}, with the attributes \code{n_perm} (the
#'     number of permutations or draws) and \code{exact}.}
#'   \item{release_specific_normalized}{\code{(rapid_in - rapid_out) / (1 -
#'     rapid_out)}, the form of Anonymeter's risk; \code{NA} when
#'     \code{rapid_out} is 1.}
#'   \item{release_specific_score}{\code{mean(d_score)}, the participation
#'     effect on the scores (\code{NA} unless the rule is a gain rule).}
#'   \item{repetitions}{Data frame with one row per repetition: \code{repetition},
#'     \code{rapid_in}, \code{rapid_out}, \code{release_specific}.}
#'   \item{flag_sums}{List with one \code{k x k} matrix per repetition. Entry
#'     \code{[g, j]} is the number of flagged records of fold \code{g} in the
#'     fit of fold \code{j}. The diagonal holds the fits in which the fold was
#'     left out.}
#' }
#' The interval \code{ci_lower}, \code{ci_upper} is the t interval
#' \eqn{\bar R \pm t_{0.975, m-1} s / \sqrt{m}}{mean +/- qt(0.975, m - 1) s /
#' sqrt(m)} of the mean of the \eqn{m = k \cdot repeats}{m = k * repeats} fold
#' values, where \eqn{s} is their
#' standard deviation. It is a rough guide. The folds share the original data,
#' so the fold values are not independent, and the interval can be too narrow.
#' It is not truncated and can leave the range from 0 to 1.
#' \code{format()} returns the printed lines and \code{print()} the object,
#' invisibly. \code{summary()} returns an object of class
#' \code{"summary.rapid_cv"} with the statistics over the folds and the fold
#' table. \code{plot()} draws RAPID and the chance level by fold with the mean
#' and its interval, in one panel per repetition when there are several, and
#' returns the ggplot object, invisibly.
#' \code{as.data.frame()} returns \code{folds}, or with \code{what =
#' "records"} the per-record table of a paired result (an error for an unpaired
#' one).
#'
#' @references
#' Templ, M., Thees, O. and Müller, R. (2026). RAPID: Risk of Attribute
#' Prediction-Induced Disclosure. Manuscript under review at EPJ Data Science.
#'
#' @seealso \code{\link{rapid}}, \code{\link{rapid_test}}.
#'   The section "Cross-validation of a synthesizer" of
#'   \code{vignette("rapid", package = "riskutility")}.
#'
#' @family rapid
#' @author Oscar Thees, Matthias Templ
#' @examples
#' set.seed(1)
#' df <- data.frame(age = sample(20:80, 150, replace = TRUE),
#'                  sex = factor(sample(c("m", "f"), 150, replace = TRUE)))
#' df$income <- 20000 + 500 * df$age + rnorm(150, 0, 5000)
#' noisy <- function(data, seed = NULL) {
#'   if (!is.null(seed)) set.seed(seed)
#'   data$income <- data$income + rnorm(nrow(data), 0, 3000)
#'   data[sample(nrow(data)), ]
#' }
#' cv <- rapid_synthesizer_cv(df, noisy, key_vars = c("age", "sex"),
#'                            target_var = "income", model_type = "lm",
#'                            k = 3, seed = 1)
#' cv
#' summary(cv)
#' as.data.frame(cv)
#' plot(cv)
#'
#' # The folds score records the synthesizer has not seen. A synthesizer that
#' # copies its training data looks harmless here, while rapid() on its
#' # release puts nearly every record at risk.
#' set.seed(3)
#' d <- data.frame(age = sample(20:80, 300, replace = TRUE),
#'                 zip = factor(sample(1:30, 300, replace = TRUE)))
#' d$income <- exp(rnorm(300, 10, 1))
#' copy <- function(data, seed = NULL) data
#' cv_copy <- rapid_synthesizer_cv(d, copy, key_vars = c("age", "zip"),
#'                                 target_var = "income", model_type = "lookup",
#'                                 k = 3, seed = 1)
#' cv_copy$excess
#' rapid(d, copy(d), key_vars = c("age", "zip"), target_var = "income",
#'       model_type = "lookup", seed = 1)$excess
#' \donttest{
#' # With synthpop as the synthesizer
#' if (requireNamespace("synthpop", quietly = TRUE)) {
#'   cv <- rapid_synthesizer_cv(
#'     df,
#'     synthesizer = function(data, seed = NULL) {
#'       synthpop::syn(data, m = 1, seed = seed, print.flag = FALSE)$syn
#'     },
#'     key_vars = c("age", "sex"), target_var = "income",
#'     model_type = "rf", k = 5, seed = 1
#'   )
#'   print(cv)
#' }
#' }
#'
#' @export
rapid_synthesizer_cv <- function(X,
                                 synthesizer = NULL,
                                 key_vars,
                                 target_var,
                                 k = 5,
                                 stratified = TRUE,
                                 paired = FALSE,
                                 repeats = 1,
                                 seed = NULL,
                                 verbose = FALSE,
                                 ...,
                                 return_details,
                                 return_all_records) {
  deprecated <- c(return_details = !missing(return_details),
                  return_all_records = !missing(return_all_records))
  for (arg in names(deprecated)[deprecated]) {
    .rapid_warn(c("'", arg, "' is deprecated and ignored: the object always keeps the ",
                  "per-fold table 'folds' and the fold objects 'fits'."), "deprecated")
  }
  resolved <- .rapid_resolve_aliases(
    list(X = if (missing(X)) NULL else X,
         key_vars = if (missing(key_vars)) NULL else key_vars,
         target_var = if (missing(target_var)) NULL else target_var),
    list(...))
  X <- resolved$arg$X
  key_vars <- resolved$arg$key_vars
  target_var <- resolved$arg$target_var
  dots <- resolved$dots
  if (!is.logical(paired) || length(paired) != 1 || is.na(paired)) {
    .rapid_abort("'paired' must be TRUE or FALSE.", "input")
  }
  if (!is.numeric(repeats) || length(repeats) != 1 || !is.finite(repeats) || repeats < 1 ||
      repeats != round(repeats)) {
    .rapid_abort("'repeats' must be a single whole number of at least 1.", "input")
  }
  reserved <- c(
    Y = "the synthetic data of each fold come from 'synthesizer'",
    synthetic_data = "the synthetic data of each fold come from 'synthesizer'")
  if (paired) {
    reserved <- c(reserved,
      holdout = "under paired = TRUE the left-out fold is the holdout of each fit",
      baseline_data = "under paired = TRUE the baseline of every fit comes from 'X'",
      store_predictions = "under paired = TRUE the predictions of the left-out records are kept")
  }
  .rapid_check_reserved(dots, reserved, "rapid_synthesizer_cv")
  if (!is.data.frame(X)) {
    .rapid_abort("The original data are missing: pass 'X' (a data frame).", "input")
  }
  if (!is.character(key_vars) || length(key_vars) == 0 || !is.character(target_var) ||
      length(target_var) != 1) {
    .rapid_abort("'key_vars' and 'target_var' must be given as variable names.", "input")
  }
  # Under paired = TRUE the records rapid() would drop are removed first, so
  # that every fit scores exactly the records it is given
  rows <- if (paired) .rapid_cv_rows(X, target_var, dots[["na_strategy"]]) else seq_len(nrow(X))
  if (!is.numeric(k) || length(k) != 1 || is.na(k) || k < 2 || length(rows) < k) {
    .rapid_abort("'k' must be a single number of at least 2 and at most the number of rows.",
                 "input")
  }
  if (!is.null(synthesizer) && !is.function(synthesizer)) {
    .rapid_abort("'synthesizer' must be a function.", "input")
  }
  if (!is.null(seed)) set.seed(seed)

  # Default synthesizer: synthpop
  if (is.null(synthesizer)) {
    if (!requireNamespace("synthpop", quietly = TRUE)) {
      .rapid_abort(c("Package 'synthpop' is required for the default synthesizer. ",
                     "Install it or provide a custom synthesizer function."), "dependency")
    }
    synthesizer <- function(data, seed = NULL) {
      synthpop::syn(data, m = 1, seed = seed, print.flag = FALSE)$syn
    }
  }

  # A synthesizer without a seed argument draws from the stream seeded above
  syn_args <- names(formals(args(synthesizer)))
  takes_seed <- any(c("seed", "...") %in% syn_args)

  data <- if (length(rows) < nrow(X)) X[rows, , drop = FALSE] else X
  n <- nrow(data)
  is_categorical <- with(list(y = data[[target_var]]),
                         is.factor(y) || is.character(y) || is.logical(y))
  # Under paired = TRUE a categorical target is prepared once on all records, so
  # that every fit knows every class, also one that lies only in its left-out fold
  if (paired && is_categorical) data <- .rapid_cv_prepare_categorical(data, target_var)
  baseline <- if (paired && is_categorical) data else X
  target_vec <- data[[target_var]]

  if (verbose) {
    msg <- sprintf("  RAPID Synthesizer CV (%d folds", k)
    if (repeats > 1) msg <- paste0(msg, sprintf(", %d repetitions", repeats))
    if (stratified && is_categorical) msg <- paste0(msg, ", stratified")
    if (paired) msg <- paste0(msg, ", paired")
    message(msg, ")")
  }

  # Per record: number of fits, flags and scores inside and outside the training data
  if (paired) {
    tally <- list(n_in = numeric(n), n_out = numeric(n), flag_in = numeric(n),
                  flag_out = numeric(n), score_in = numeric(n), score_out = numeric(n))
    flag_sums <- vector("list", repeats)
  }

  # ---- Run CV ----
  fits <- vector("list", k * repeats)
  fold_ids <- vector("list", k * repeats)
  for (r in seq_len(repeats)) {
    if (stratified && is_categorical) {
      folds <- .create_stratified_folds(target_vec, k)
    } else {
      folds <- split(seq_len(n), sample(rep(seq_len(k), length.out = n)))
    }
    if (paired) {
      fold_of <- integer(n)
      fold_of[unlist(folds)] <- rep(seq_len(k), lengths(folds))
      flag_sums[[r]] <- matrix(0, k, k)
    }

    for (fold_id in seq_len(k)) {
      fit_id <- (r - 1) * k + fold_id
      if (verbose) {
        message(sprintf("  %sFold %d/%d: ", if (repeats > 1) sprintf("Repetition %d, ", r) else "",
                        fold_id, k), appendLF = FALSE)
      }

      test_idx  <- folds[[fold_id]]
      train_idx <- setdiff(seq_len(n), test_idx)

      # Synthesize from training split
      if (verbose) message(sprintf("synthesizing %d  ", length(train_idx)), appendLF = FALSE)
      synth <- if (!is.null(seed) && takes_seed) {
        synthesizer(data[train_idx, ], seed = seed + fit_id)
      } else {
        synthesizer(data[train_idx, ])
      }

      if (verbose) message(sprintf("evaluating %d... ", length(test_idx)), appendLF = FALSE)
      if (paired) {
        # One attacker scores the training records and the left-out records
        fit <- do.call(rapid, c(
          list(X = data[train_idx, ], Y = synth, key_vars = key_vars, target_var = target_var,
               holdout = data[test_idx, ], baseline_data = baseline, store_predictions = TRUE,
               verbose = FALSE),
          dots))
        if (nrow(fit$records) != length(train_idx) ||
            nrow(fit$holdout$records) != length(test_idx)) {
          .rapid_abort(c("The fit of fold ", fold_id, " of repetition ", r, " scored a ",
                         "different number of records than it was given."), "internal")
        }
        inside <- .rapid_cv_values(fit, fit$records)
        outside <- .rapid_cv_values(fit, fit$holdout$records)
        tally$n_in[train_idx] <- tally$n_in[train_idx] + 1
        tally$flag_in[train_idx] <- tally$flag_in[train_idx] + inside$flag
        tally$score_in[train_idx] <- tally$score_in[train_idx] + inside$score
        tally$n_out[test_idx] <- tally$n_out[test_idx] + 1
        tally$flag_out[test_idx] <- tally$flag_out[test_idx] + outside$flag
        tally$score_out[test_idx] <- tally$score_out[test_idx] + outside$score
        flagged <- c(train_idx[inside$flag], test_idx[outside$flag])
        flag_sums[[r]][, fold_id] <- tabulate(fold_of[flagged], nbins = k)
      } else {
        # Evaluate RAPID on test split
        fit <- do.call(rapid, c(
          list(X = data[test_idx, ], Y = synth, key_vars = key_vars, target_var = target_var,
               verbose = FALSE),
          dots))
      }
      fits[[fit_id]] <- fit
      fold_ids[[fit_id]] <- c(repetition = r, fold = fold_id)
      if (verbose) message(sprintf("done (RAPID: %.3f)", .rapid_cv_fold_values(fit, paired)$rapid))
    }
  }

  # ---- Aggregate ----
  fold_df <- do.call(rbind, lapply(seq_along(fits), function(i) {
    v <- .rapid_cv_fold_values(fits[[i]], paired)
    cols <- c(
      if (paired || repeats > 1) list(repetition = fold_ids[[i]][["repetition"]]),
      list(fold = fold_ids[[i]][["fold"]], n = v$n, rapid = v$rapid, chance = v$chance,
           excess = v$excess),
      if (paired) list(rapid_in = fits[[i]]$rapid),
      v$metrics, list(threshold = fits[[i]]$threshold))
    as.data.frame(cols)
  }))
  rapids <- fold_df$rapid
  m <- length(rapids)
  half <- stats::qt(0.975, m - 1) * stats::sd(rapids) / sqrt(m)

  cv_summary <- list(
    mean   = mean(rapids),
    sd     = stats::sd(rapids),
    se     = stats::sd(rapids) / sqrt(m),
    median = stats::median(rapids),
    min    = min(rapids),
    max    = max(rapids),
    ci_lower = mean(rapids) - half,
    ci_upper = mean(rapids) + half,
    mean_chance = mean(fold_df$chance),
    mean_excess = mean(fold_df$excess)
  )
  metrics <- setdiff(names(fold_df), c("repetition", "fold", "n", "rapid", "chance", "excess",
                                       "rapid_in", "threshold"))
  for (mt in metrics) {
    cv_summary[[paste0("mean_", mt)]] <- mean(fold_df[[mt]], na.rm = TRUE)
  }
  if (is_categorical) cv_summary$sd_accuracy <- stats::sd(fold_df$accuracy, na.rm = TRUE)

  out <- list(
    folds       = fold_df,
    fits        = fits,
    cv_summary  = cv_summary,
    rapid       = cv_summary$mean,
    chance      = cv_summary$mean_chance,
    excess      = cv_summary$mean_excess,
    rule        = fits[[1]]$rule,
    method      = fits[[1]]$method,
    threshold   = fits[[1]]$threshold,
    model_type  = fits[[1]]$model_type,
    attacker    = fits[[1]]$attacker,
    settings    = list(
      k = k,
      cv_type = "synthesizer",
      stratified = stratified,
      paired = paired,
      repeats = repeats,
      is_categorical = is_categorical,
      n_original = nrow(X),
      target_var = target_var,
      key_vars = key_vars
    )
  )
  if (paired) out <- c(out, .rapid_cv_paired(tally, flag_sums, rows, k, isTRUE(out$rule$gain)))
  out <- structure(out, class = "rapid_cv")

  if (verbose) {
    message(sprintf("  Mean RAPID: %.4f [%.4f, %.4f]",
                    cv_summary$mean, cv_summary$ci_lower, cv_summary$ci_upper))
  }
  out
}


# ---- Internal helpers: paired folds ----

#' Rows of X that rapid() scores under paired cross-validation
#'
#' A numeric target under `na_strategy = "drop"` (the default of `rapid()`)
#' loses its records with a missing value, with the warning `rapid()` gives. A
#' categorical target keeps them (class "missing"), and so do `"constant"` and
#' `"median"`.
#' @param na_strategy The `na_strategy` passed in `...`, or `NULL`.
#' @return The row numbers of `X` to keep.
#' @noRd
.rapid_cv_rows <- function(X, target_var, na_strategy) {
  rows <- seq_len(nrow(X))
  y <- X[[target_var]]
  if (is.null(y) || !is.numeric(y) || !anyNA(y)) return(rows)
  strategy <- .rapid_choice(if (is.null(na_strategy)) "drop" else na_strategy,
                            c("drop", "constant", "median"), "na_strategy")
  if (strategy != "drop") return(rows)
  .rapid_warn_missing_target(target_var, c(X = sum(is.na(y))), c(
    .rapid_na_treatment(FALSE, "drop", NULL),
    " RAPID is computed on the remaining records of X."))
  rows[!is.na(y)]
}

#' Flags and scores of the records of a fit, in the order of the record table
#'
#' The flag is the record column `at_risk`, the score the column of the rule's
#' `score_var`; the score is `NA` unless the rule is a gain rule.
#' @param records `fit$records` or `fit$holdout$records`.
#' @noRd
.rapid_cv_values <- function(fit, records) {
  cols <- fit$record_cols
  flag <- records[[cols[["at_risk"]]]]
  score <- if (isTRUE(fit$rule$gain)) {
    records[[cols[[fit$rule$score_var]]]]
  } else {
    rep(NA_real_, nrow(records))
  }
  list(flag = flag, score = score)
}

#' The values of a fold: the scored records, or under paired folds the holdout
#'
#' @param paired Is the cross-validation paired? An unpaired fit can carry a
#'   holdout the user passed in `...`; its fold values are still those of the
#'   scored records.
#' @return `list(n, rapid, chance, excess, metrics)`.
#' @noRd
.rapid_cv_fold_values <- function(fit, paired) {
  if (!paired) {
    return(list(n = fit$n_total, rapid = fit$rapid, chance = fit$chance,
                excess = fit$excess, metrics = fit$model_metrics))
  }
  ho <- fit$holdout
  pred <- fit$attack$holdout$pred
  list(n = ho$n, rapid = ho$rapid, chance = ho$chance, excess = ho$excess,
       metrics = .compute_rapid_metrics(fit$attack$holdout$y,
                                        if (fit$is_categorical) pred else pred$point))
}

#' A categorical target prepared once for paired folds
#'
#' The target becomes a factor on the values of all records, and a missing
#' value the level "missing", with one warning. The records with a missing value
#' stay in the folds and in the denominator, as in `rapid()`.
#' @noRd
.rapid_cv_prepare_categorical <- function(data, target_var) {
  y <- data[[target_var]]
  if (!is.factor(y)) y <- factor(y)
  if (anyNA(y)) {
    .rapid_warn_missing_target(target_var, c(X = sum(is.na(y))), c(
      .rapid_na_treatment(TRUE, NULL, NULL),
      " The records of X with a missing value stay in the denominator of RAPID."))
    y <- addNA(y)
    levels(y)[is.na(levels(y))] <- "missing"
  }
  data[[target_var]] <- y
  data
}

#' The fields of a paired cross-validation
#'
#' @param tally Per-record sums over the fits (`n_in`, `n_out`, `flag_in`,
#'   `flag_out`, `score_in`, `score_out`).
#' @param flag_sums List of the `k x k` matrices of flagged records per fold
#'   and fit, one per repetition.
#' @param rows The rows of `X` the records belong to.
#' @param gain Is the rule a gain rule (scores are comparable)?
#' @noRd
.rapid_cv_paired <- function(tally, flag_sums, rows, k, gain) {
  if (any(tally$n_in == 0) || any(tally$n_out == 0)) {
    .rapid_abort(c("Some records were not scored both inside and outside the training data ",
                   "of a fit."), "internal")
  }
  score_in <- if (gain) tally$score_in / tally$n_in else NA_real_
  score_out <- if (gain) tally$score_out / tally$n_out else NA_real_
  records <- data.frame(id = rows, n_in = tally$n_in, n_out = tally$n_out,
                        flag_in = tally$flag_in / tally$n_in,
                        flag_out = tally$flag_out / tally$n_out,
                        score_in = score_in, score_out = score_out)
  records$d_flag <- records$flag_in - records$flag_out
  records$d_score <- records$score_in - records$score_out
  n <- length(rows)
  per_repetition <- do.call(rbind, lapply(seq_along(flag_sums), function(r) {
    out <- sum(diag(flag_sums[[r]])) / n
    inside <- (sum(flag_sums[[r]]) - sum(diag(flag_sums[[r]]))) / ((k - 1) * n)
    data.frame(repetition = r, rapid_in = inside, rapid_out = out,
               release_specific = inside - out)
  }))
  rapid_in <- mean(records$flag_in)
  rapid_out <- mean(records$flag_out)
  effect <- rapid_in - rapid_out
  se <- stats::sd(records$d_flag) / sqrt(n)
  perm <- .rapid_cv_perm_p(flag_sums, n)
  p_perm <- perm$p
  attr(p_perm, "n_perm") <- perm$n_perm
  attr(p_perm, "exact") <- perm$exact
  list(records = records,
       rapid_in = rapid_in,
       rapid_out = rapid_out,
       release_specific = effect,
       release_specific_se = se,
       release_specific_ci = effect + c(-1, 1) * stats::qnorm(0.975) * se,
       release_specific_p = if (isTRUE(se > 0)) {
         stats::pnorm(effect / se, lower.tail = FALSE)
       } else {
         NA_real_
       },
       release_specific_p_perm = p_perm,
       release_specific_normalized = if (rapid_out < 1) {
         (rapid_in - rapid_out) / (1 - rapid_out)
       } else {
         NA_real_
       },
       release_specific_score = mean(records$d_score),
       repetitions = per_repetition,
       flag_sums = flag_sums)
}

#' All permutations of 1:k, one per row
#' @noRd
.rapid_cv_all_perms <- function(k) {
  if (k == 1) return(matrix(1L, 1, 1))
  sub <- .rapid_cv_all_perms(k - 1)
  unname(do.call(rbind, lapply(seq_len(k), function(first) {
    cbind(first, ifelse(sub >= first, sub + 1L, sub))
  })))
}

#' Permutation test of the participation effect
#'
#' Under the null it does not matter in which fit a fold was held out. The
#' statistic `D(pi) = sum_r (T_r - k * sum_g M_r[g, pi_r(g)]) / ((k - 1) n B)`
#' is the participation effect when the fit of fold `g` is the one that held
#' it out (the identity). It is computed for every permutation of the fits per
#' repetition when there are at most `max_exact` of them, else for `n_draws`
#' random ones. Draws from the current random-number state, sets no seed.
#' @param flag_sums List of `k x k` matrices, one per repetition.
#' @param n Number of records.
#' @return `list(p, n_perm, exact)`.
#' @noRd
.rapid_cv_perm_p <- function(flag_sums, n, max_exact = 10000, n_draws = 9999) {
  k <- nrow(flag_sums[[1]])
  B <- length(flag_sums)
  total <- sum(vapply(flag_sums, sum, numeric(1)))
  scale <- (k - 1) * n * B
  stat <- function(s) (total - k * s) / scale
  observed <- stat(sum(vapply(flag_sums, function(m) sum(diag(m)), numeric(1))))
  if (factorial(k)^B <= max_exact) {
    perms <- .rapid_cv_all_perms(k)
    per_rep <- lapply(flag_sums, function(m) {
      apply(perms, 1, function(pi) sum(m[cbind(seq_len(k), pi)]))
    })
    s <- Reduce(function(a, b) as.vector(outer(a, b, "+")), per_rep)
    return(list(p = mean(stat(s) >= observed - 1e-12), n_perm = length(s), exact = TRUE))
  }
  s <- vapply(seq_len(n_draws), function(i) {
    sum(vapply(flag_sums, function(m) sum(m[cbind(seq_len(k), sample.int(k))]), numeric(1)))
  }, numeric(1))
  list(p = (1 + sum(stat(s) >= observed - 1e-12)) / (1 + n_draws),
       n_perm = n_draws, exact = FALSE)
}


# ---- Internal helper: stratified folds ----

#' Create stratified k-fold indices
#' @noRd
.create_stratified_folds <- function(y, k) {
  folds <- vector("list", k)
  # A missing value is a class of its own, so that no record is lost. The
  # classes keep the order of unique(y), and with it the random numbers drawn.
  for (cls in unique(y)) {
    class_indices <- if (is.na(cls)) which(is.na(y)) else which(y == cls)
    # sample() on a single index n would permute 1:n; sample.int() draws the same
    # numbers as sample() for longer vectors
    shuffled <- class_indices[sample.int(length(class_indices))]
    fold_assignment <- rep(seq_len(k), length.out = length(class_indices))
    for (fold_id in seq_len(k)) {
      folds[[fold_id]] <- c(folds[[fold_id]],
                            shuffled[fold_assignment == fold_id])
    }
  }
  lapply(folds, function(f) f[sample.int(length(f))])
}


# The attacker line is that of the first fold; this line says when it differs
.rapid_cv_attacker_line <- function(x) {
  attackers <- vapply(x$fits, function(fit) fit$attacker, character(1))
  if (length(unique(attackers)) < 2) return(NULL)
  "  The attacker line differs by fold (fits[[i]]$attacker)"
}


# A permutation threshold is calibrated in each fold: the rule line shows the
# first, this line the range
.rapid_cv_threshold_line <- function(x, f) {
  th <- x$folds$threshold
  if (is.null(th) || length(unique(th)) < 2) return(NULL)
  paste0("  The threshold differs by fold: ", f(min(th)), " to ", f(max(th)),
         " (folds$threshold)")
}


.rapid_cv_format_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001) "<0.001" else formatC(p, digits = 3, format = "f")
}

#' @rdname rapid_synthesizer_cv
#' @param x,object an object of class \code{"rapid_cv"}
#' @param digits number of decimal places
#' @export
format.rapid_cv <- function(x, digits = 3, ...) {
  f <- function(v) formatC(v, digits = digits, format = "f")
  s <- x$cv_summary
  repetitions <- x$settings$repeats
  c(
    paste0("RAPID cross-validation of a synthesizer (", x$settings$k, " folds",
           if (repetitions > 1) paste0(", ", repetitions, " repetitions"),
           if (x$settings$stratified && x$settings$is_categorical) ", stratified",
           if (isTRUE(x$settings$paired)) ", paired", ")"),
    paste0("Target '", x$settings$target_var, "', attacker ", x$attacker),
    .rapid_cv_attacker_line(x),
    paste0("Rule: ", format(x$rule)),
    .rapid_cv_threshold_line(x, f),
    paste0("RAPID: mean ", f(s$mean), ", SD ", f(s$sd), ", 95% CI [", f(s$ci_lower), ", ",
           f(s$ci_upper), "]"),
    if (!is.na(s$mean_chance)) {
      paste0("Chance level: mean ", f(s$mean_chance), "; excess: mean ", f(s$mean_excess))
    },
    if (!is.null(x$release_specific)) {
      c(paste0("Paired: RAPID inside the training data ", f(x$rapid_in), ", outside ",
               f(x$rapid_out)),
        paste0("Inference (holdout): ", f(x$rapid_out)),
        paste0("Participation effect: ", f(x$release_specific), " [", f(x$release_specific_ci[1]),
               ", ", f(x$release_specific_ci[2]), "], p = ",
               .rapid_cv_format_p(x$release_specific_p_perm), " (permutation), ",
               .rapid_cv_format_p(x$release_specific_p), " (Wald)"),
        if (!is.na(x$release_specific_score)) {
          paste0("On scores: ", f(x$release_specific_score))
        })
    },
    "Next: summary(), plot(), as.data.frame()"
  )
}

#' @rdname rapid_synthesizer_cv
#' @export
print.rapid_cv <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' @rdname rapid_synthesizer_cv
#' @export
summary.rapid_cv <- function(object, ...) {
  structure(c(
    list(rule = format(object$rule),
         method = object$method,
         threshold = object$threshold,
         model_type = object$model_type,
         attacker = object$attacker,
         k = object$settings$k,
         stratified = object$settings$stratified,
         is_categorical = object$settings$is_categorical,
         n_original = object$settings$n_original,
         target_var = object$settings$target_var,
         key_vars = object$settings$key_vars),
    object$cv_summary[c("mean", "sd", "se", "median", "min", "max", "ci_lower", "ci_upper",
                        "mean_chance", "mean_excess")],
    list(cv_summary = object$cv_summary, folds = object$folds,
         paired = isTRUE(object$settings$paired),
         repeats_n = object$settings$repeats),
    if (isTRUE(object$settings$paired)) {
      list(participation = object[c("rapid_in", "rapid_out", "release_specific",
                                    "release_specific_se", "release_specific_ci",
                                    "release_specific_p", "release_specific_p_perm",
                                    "release_specific_normalized", "release_specific_score")],
           repetitions = object$repetitions,
           sd_release_specific = if (nrow(object$repetitions) > 1) {
             stats::sd(object$repetitions$release_specific)
           } else {
             NA_real_
           })
    }
  ), class = "summary.rapid_cv")
}

#' @rdname rapid_synthesizer_cv
#' @export
format.summary.rapid_cv <- function(x, ...) {
  f <- function(v) formatC(v, digits = 4, format = "f")
  s <- x$cv_summary
  perf <- if (x$is_categorical) {
    if (!is.null(s$mean_accuracy)) paste0("  Mean accuracy: ", f(s$mean_accuracy))
  } else if (!is.null(s$mean_mae)) {
    c(paste0("  Mean MAE:  ", f(s$mean_mae)), paste0("  Mean RMSE: ", f(s$mean_rmse)))
  }
  c(
    "Summary: RAPID Cross-Validation",
    "================================",
    "Configuration:",
    paste0("  Rule:                ", x$rule),
    paste0("  Attacker:            ", x$attacker),
    paste0("  Target variable:     ", x$target_var),
    paste0("  K-folds:             ", x$k, if (x$stratified && x$is_categorical) " (stratified)"),
    paste0("  Original data size:  ", x$n_original),
    "RAPID over the folds:",
    paste0("  Mean:   ", f(x$mean)),
    paste0("  Median: ", f(x$median)),
    paste0("  SD:     ", f(x$sd)),
    paste0("  SE:     ", f(x$se)),
    paste0("  Range:  [", f(x$min), ", ", f(x$max), "]"),
    paste0("  95% CI: [", f(x$ci_lower), ", ", f(x$ci_upper), "]"),
    if (!is.na(x$mean_chance)) {
      c(paste0("  Mean chance level: ", f(x$mean_chance)),
        paste0("  Mean excess:       ", f(x$mean_excess)))
    },
    if (length(perf) > 0) c("Model performance:", perf),
    if (x$paired) {
      pa <- x$participation
      c("Participation effect (paired):",
        paste0("  Inside / outside: ", f(pa$rapid_in), " / ", f(pa$rapid_out)),
        paste0("  Effect:  ", f(pa$release_specific), ", SE ", f(pa$release_specific_se),
               ", 95% CI [", f(pa$release_specific_ci[1]), ", ", f(pa$release_specific_ci[2]),
               "]"),
        paste0("  p-value: ", .rapid_cv_format_p(pa$release_specific_p_perm), " (permutation), ",
               .rapid_cv_format_p(pa$release_specific_p), " (Wald)"),
        paste0("  Normalized (Anonymeter form): ", f(pa$release_specific_normalized)),
        if (!is.na(pa$release_specific_score)) {
          paste0("  On scores: ", f(pa$release_specific_score))
        },
        paste0("Repetitions (", x$repeats_n, "):"),
        paste0("  ", utils::capture.output(print(x$repetitions, row.names = FALSE, digits = 4))),
        if (!is.na(x$sd_release_specific)) {
          paste0("  SD of release_specific over the repetitions: ", f(x$sd_release_specific))
        })
    },
    "Folds:",
    paste0("  ", utils::capture.output(print(x$folds, row.names = FALSE, digits = 4)))
  )
}

#' @rdname rapid_synthesizer_cv
#' @export
print.summary.rapid_cv <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' @rdname rapid_synthesizer_cv
#' @export
plot.rapid_cv <- function(x, ...) {
  s <- x$cv_summary
  repetition <- if (is.null(x$folds$repetition)) 1 else x$folds$repetition
  df <- rbind(
    data.frame(repetition = repetition, fold = x$folds$fold, value = x$folds$rapid,
               series = "RAPID"),
    if (!anyNA(x$folds$chance)) {
      data.frame(repetition = repetition, fold = x$folds$fold, value = x$folds$chance,
                 series = "Chance level")
    }
  )
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$fold, y = .data$value,
                                        colour = .data$series, shape = .data$series)) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = s$ci_lower, ymax = s$ci_upper,
                      fill = "steelblue", alpha = 0.15) +
    ggplot2::geom_hline(yintercept = s$mean, colour = "steelblue", linetype = "dashed") +
    ggplot2::geom_point(size = 2.5) +
    ggplot2::scale_x_continuous(breaks = sort(unique(x$folds$fold))) +
    ggplot2::scale_colour_manual(values = c(RAPID = "steelblue", `Chance level` = "grey50")) +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      x = "Fold", y = "Share of records at risk", colour = NULL, shape = NULL,
      title = "RAPID by cross-validation fold",
      subtitle = sprintf("Dashed = mean RAPID %.3f, band = 95%% interval of the mean", s$mean))
  if (length(unique(repetition)) > 1) {
    p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$repetition), labeller = "label_both")
  }
  print(p)
  invisible(p)
}

#' @rdname rapid_synthesizer_cv
#' @param row.names,optional not used
#' @param what \code{"folds"} (default) or \code{"records"}
#' @export
as.data.frame.rapid_cv <- function(x, row.names = NULL, optional = FALSE,
                                   what = c("folds", "records"), ...) {
  what <- .rapid_choice(what, c("folds", "records"), "what")
  if (what == "folds") return(x$folds)
  if (is.null(x$records)) {
    .rapid_abort("The per-record table exists only for paired = TRUE.", "input")
  }
  x$records
}
