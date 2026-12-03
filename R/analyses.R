# Loop over the Features of a data set (refactor step 6).
#
# `posterior_mean()` and `fit_kernel()` run the core analysis (`posterior_mean_core()`,
# `fit_kernel_core()`) on every Feature of the data. A failure in one Feature is recorded in
# a `log` (columns Feature, Block, type, message) and the loop goes on; warnings of the core
# are recorded there too instead of being printed. The result is indexed by Feature, even
# when there is a single Feature.

## ===========================================================================
## Splitting and running
## ===========================================================================

#' @noRd
#' @details Splits `data` into one data frame per Feature (named by Feature, in order of
#'   appearance), or returns `NULL` when the data has no Feature column.
split_by_feature <- function(data) {
  if (!is.data.frame(data)) stop("'data' must be a data frame.", call. = FALSE)
  cols <- find_columns(data)
  if (!"feature" %in% names(cols)) return(NULL)
  f <- data[[cols[["feature"]]]]
  if (anyNA(f)) {
    stop("Missing values (NA) in: ", cols[["feature"]], ". Remove those rows first.", call. = FALSE)
  }
  f <- as.character(f)
  cells <- split(as.data.frame(data), factor(f, levels = unique(f)))
  attr(cells, "feature_column") <- cols[["feature"]]
  cells
}

#' @noRd
#' @details Checks, once and before the loop, the arguments that do not depend on the data
#'   of a Feature: a wrong argument is the user's mistake and stops the call, it is not a
#'   failure of each Feature to be recorded in the log. `mu_0` given per position only makes
#'   sense for one analysis: with several Features it must be `NULL` (the mean of each
#'   Feature) or a single number.
check_loop_args <- function(kern, lambda_0, mu_0, n_cells) {
  check_lambda_0(lambda_0)
  if (!is.null(mu_0) && (!is.numeric(mu_0) || anyNA(mu_0) || !length(mu_0))) {
    stop("'mu_0' must be NULL, a single number, or one number per position.", call. = FALSE)
  }
  if (length(mu_0) > 1 && n_cells > 1) {
    stop("With several Features 'mu_0' must be NULL (the mean of each Feature) or a single number, ",
         "not one number per position.", call. = FALSE)
  }
  is_list <- is.list(kern) && !inherits(kern, c("kernel", "bayesomics_fit_set")) && length(kern) > 0 &&
    all(vapply(kern, inherits, logical(1), "kernel"))
  if (!is.null(kern) && !inherits(kern, c("kernel", "bayesomics_fit_set")) && !is_list) {
    stop("'kern' must be a kernel object from the keRnel package, a named list of kernel objects ",
         "(one per group), or the result of fit_kernel() on the same data.", call. = FALSE)
  }
  invisible(NULL)
}

#' @noRd
warn_if_all_failed <- function(results, what) {
  if (length(results) && all(vapply(results, is.null, logical(1)))) {
    warning("The ", what, " failed for every Feature: see the log (result$log).", call. = FALSE)
  }
}

#' @noRd
empty_log <- function() {
  data.frame(Feature = character(0), Block = character(0), type = character(0),
             message = character(0), stringsAsFactors = FALSE)
}

#' @noRd
#' @details Runs `fn(cell, feature, note)` on every cell. Errors and warnings are recorded
#'   (also what `note(type, message)` is given) and the loop continues; a failed cell gives
#'   `NULL`. Returns `list(results, log)`, `results` named by Feature.
run_cells <- function(cells, fn) {
  rows <- list()
  results <- lapply(names(cells), function(f) {
    note <- function(type, message) {
      rows[[length(rows) + 1]] <<- data.frame(Feature = f, Block = NA_character_, type = type,
                                              message = message, stringsAsFactors = FALSE)
    }
    withCallingHandlers(
      tryCatch(fn(cells[[f]], f, note), error = function(e) {
        note("error", conditionMessage(e))
        NULL
      }),
      warning = function(w) {
        note("warning", conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
  })
  names(results) <- names(cells)
  list(results = results, log = if (length(rows)) do.call(rbind, rows) else empty_log())
}

#' @noRd
#' @details The kernel to use for one Feature: the same `kern` for every Feature, or, when
#'   `kern` is the result of a loop of `fit_kernel()`, the kernel fitted for this Feature.
kernel_for_feature <- function(kern, feature) {
  if (!inherits(kern, "bayesomics_fit_set")) return(kern)
  fits <- unclass(kern)
  if (!feature %in% names(fits)) {
    stop("no fitted kernel for this Feature (its fit failed or was not run: see the log of the fit).",
         call. = FALSE)
  }
  fits[[feature]]
}

#' @noRd
note_dropped <- function(prep, note) {
  n <- nrow(prep$dropped)
  if (n) note("warning", sprintf("%d incomplete replicate(s) dropped", n))
}

## ===========================================================================
## Posterior of every Feature
## ===========================================================================

#' @noRd
posterior_by_feature <- function(cells, kern, mu_0, lambda_0, pooled, df_warn, reml, incomplete) {
  check_loop_args(kern, lambda_0, mu_0, length(cells))
  out <- run_cells(cells, function(cell, feature, note) {
    prep <- prepare_data(cell, incomplete = incomplete)
    note_dropped(prep, note)
    posterior_mean_core(prep, kern = kernel_for_feature(kern, feature), mu_0 = mu_0,
                        lambda_0 = lambda_0, pooled = pooled, df_warn = df_warn, reml = reml)
  })
  warn_if_all_failed(out$results, "posterior computation")
  ok <- !vapply(out$results, is.null, logical(1))
  prior <- if (any(ok)) {
    do.call(rbind, lapply(names(out$results)[ok], function(f) {
      p <- out$results[[f]]$prior
      data.frame(Feature = f, Block = NA_character_, mu_0 = mean(p$mu_0), lambda_0 = p$lambda_0,
                 stringsAsFactors = FALSE)
    }))
  } else {
    data.frame(Feature = character(0), Block = character(0), mu_0 = numeric(0),
               lambda_0 = numeric(0), stringsAsFactors = FALSE)
  }
  structure(out$results[ok], class = "bayesomics_posterior_set", log = out$log, prior = prior,
            features = names(cells), feature_column = attr(cells, "feature_column"))
}

#' @export
`$.bayesomics_posterior_set` <- function(x, name) {
  if (name %in% c("log", "prior", "features")) return(attr(x, name, exact = TRUE))
  unclass(x)[[name]]
}

#' @noRd
#' @details One row per Feature tried: number of positions, replicates per group and status
#'   (`ok`, `N warning(s)` or `failed`).
posterior_set_summary <- function(x) {
  feats <- attr(x, "features")
  lg <- attr(x, "log")
  res <- unclass(x)
  rows <- lapply(feats, function(f) {
    p <- res[[f]]
    n_warn <- sum(lg$Feature == f & lg$type == "warning")
    data.frame(
      Feature = f,
      positions = if (is.null(p)) NA_integer_ else nrow(p$positions),
      replicates = if (is.null(p)) NA_character_ else paste(vapply(p$groups, function(g) g$n_obs, integer(1)), collapse = " / "),
      status = if (is.null(p)) "failed" else if (n_warn) sprintf("%d warning(s)", n_warn) else "ok",
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

#' @noRd
log_line <- function(lg, what) {
  n_err  <- sum(lg$type == "error")
  n_warn <- sum(lg$type == "warning")
  n_skip <- sum(lg$type == "skipped")
  parts <- c(if (n_err) sprintf("%d error(s)", n_err), if (n_warn) sprintf("%d warning(s)", n_warn),
             if (n_skip) sprintf("%d skipped", n_skip))
  if (length(parts)) sprintf("log: %s  ->  %s$log\n", paste(parts, collapse = ", "), what) else "log: empty\n"
}

#' Print the Posteriors of Several Features
#'
#' Summary table of the result of \code{\link{posterior_mean}} on data with a \code{Feature}
#' column: one row per Feature (positions, replicates per group, status), then a one-line
#' summary of the \code{log}. The posterior of one Feature is \code{x[["<Feature>"]]}, an
#' ordinary posterior; \code{x$log} lists the errors and warnings met in the loop and
#' \code{x$prior} the prior used for each Feature.
#'
#' @param x The result of \code{\link{posterior_mean}} with a \code{Feature} column.
#' @param ... Unused.
#' @return \code{x}, invisibly.
#' @export
print.bayesomics_posterior_set <- function(x, ...) {
  res <- unclass(x)
  first <- if (length(res)) res[[1]] else NULL
  inputs <- if (!is.null(first)) {
    setdiff(names(first$positions), c(".id", "label"))
  } else character(0)
  cat(sprintf("<BayesOmics posterior> %d Feature(s)%s%s\n", length(attr(x, "features")),
              if (!is.null(first)) sprintf(", %d group(s)", length(first$groups)) else "",
              if (length(inputs)) paste0(", input: ", paste(vapply(inputs, function(i) first$columns[[i]], ""), collapse = ", ")) else ""))
  print(posterior_set_summary(x), row.names = FALSE)
  cat(log_line(attr(x, "log"), "post"))
  invisible(x)
}

## ===========================================================================
## Kernel fit of every Feature
## ===========================================================================

#' @noRd
fit_by_feature <- function(cells, kern, mu_0, lambda_0, reml, pooled, pen_diag, verbose, max_iter,
                           factr, pgtol, track_trace, df_warn, incomplete) {
  check_loop_args(kern, lambda_0, mu_0, length(cells))
  out <- run_cells(cells, function(cell, feature, note) {
    prep <- prepare_data(cell, incomplete = incomplete)
    note_dropped(prep, note)
    fit_kernel_core(prep, kern = kern, mu_0 = mu_0, lambda_0 = lambda_0, reml = reml, pooled = pooled,
                    pen_diag = pen_diag, verbose = verbose, max_iter = max_iter, factr = factr,
                    pgtol = pgtol, track_trace = track_trace, df_warn = df_warn)
  })
  warn_if_all_failed(out$results, "kernel fit")
  ok <- !vapply(out$results, is.null, logical(1))
  fits <- out$results[ok]
  structure(fits, class = "bayesomics_fit_set", log = out$log, table = fit_table(fits),
            features = names(cells), feature_column = attr(cells, "feature_column"))
}

#' @noRd
#' @details Hyperparameters of the fitted kernels, one row per Feature (and per Group when
#'   one kernel was fitted per group), one column per hyperparameter, and `converged`
#'   (`NA` for the closed-form fit). The structure of the kernel must be the same everywhere.
fit_table <- function(fits) {
  rows <- list()
  for (f in names(fits)) {
    k <- fits[[f]]
    per_group <- !inherits(k, "kernel")
    ks <- if (per_group) k else list(k)
    for (i in seq_along(ks)) {
      hp <- keRnel::get_trainable_params(ks[[i]])
      conv <- attr(ks[[i]], "convergence")
      row <- data.frame(Feature = f, Block = NA_character_, stringsAsFactors = FALSE)
      if (per_group) row$Group <- names(ks)[i]
      row <- cbind(row, as.data.frame(as.list(hp), check.names = FALSE, optional = TRUE),
                   converged = if (is.null(conv)) NA else conv == 0)
      rows[[length(rows) + 1]] <- row
    }
  }
  if (!length(rows)) return(data.frame(Feature = character(0), Block = character(0)))
  shapes <- unique(lapply(rows, names))
  if (length(shapes) > 1) {
    stop("The fitted kernels do not all have the same structure (hyperparameters differ between Features).",
         call. = FALSE)
  }
  do.call(rbind, rows)
}

#' @export
`$.bayesomics_fit_set` <- function(x, name) {
  if (name %in% c("log", "table", "features")) return(attr(x, name, exact = TRUE))
  unclass(x)[[name]]
}

#' Print the Kernels Fitted for Several Features
#'
#' Table of the fitted hyperparameters of the result of \code{\link{fit_kernel}} on data with a
#' \code{Feature} column (one row per Feature, and per group with \code{pooled = FALSE}),
#' then a one-line summary of the \code{log}. The kernel of one Feature is
#' \code{x[["<Feature>"]]}; \code{x$table} is the table and \code{x$log} the log. The whole
#' object can be given to \code{\link{posterior_mean}} as \code{kern}.
#'
#' @param x The result of \code{\link{fit_kernel}} with a \code{Feature} column.
#' @param digits Significant digits shown. Default 4.
#' @param ... Unused.
#' @return \code{x}, invisibly.
#' @export
print.bayesomics_fit_set <- function(x, digits = 4, ...) {
  tab <- attr(x, "table")
  cat(sprintf("<BayesOmics kernel fit> %d of %d Feature(s) fitted\n", length(unclass(x)),
              length(attr(x, "features"))))
  tab$Block <- NULL
  num <- vapply(tab, is.numeric, logical(1))
  tab[num] <- lapply(tab[num], function(v) formatC(v, digits = digits, format = "g"))
  print(tab, row.names = FALSE)
  cat(log_line(attr(x, "log"), "fit"))
  invisible(x)
}
