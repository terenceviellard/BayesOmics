# Loops over the Features and the Blocks of a data set (refactor step 6).
#
# `posterior_mean()` and `fit_kernel()` run the core analysis (`posterior_mean_core()`,
# `fit_kernel_core()`) on every cell of the data, a cell being one Feature in one Block.
#   * A `Feature` column makes every Feature an independent analysis; the result is indexed
#     by Feature, even when there is a single Feature.
#   * A `Block` column splits a Feature (or the whole data when there is no Feature) into
#     independent analyses, one per Block, whose posteriors are then concatenated into one
#     posterior with a block-diagonal covariance (blocks are independent).
# A failure in one cell is recorded in a `log` (columns Feature, Block, type, message) and
# the loop goes on; warnings of the core are recorded there too instead of being printed.

## ===========================================================================
## Splitting and running
## ===========================================================================

#' @noRd
#' @details Splits `data` into one data frame per value of the column `what` ("feature" or
#'   "block"; named by value, in order of appearance), or returns `NULL` when the data has no
#'   such column.
split_by_column <- function(data, what) {
  if (!is.data.frame(data)) stop("'data' must be a data frame.", call. = FALSE)
  cols <- find_columns(data)
  if (!what %in% names(cols)) return(NULL)
  v <- data[[cols[[what]]]]
  if (anyNA(v)) {
    stop("Missing values (NA) in: ", cols[[what]], ". Remove those rows first.", call. = FALSE)
  }
  v <- as.character(v)
  cells <- split(as.data.frame(data), factor(v, levels = unique(v)))
  attr(cells, "column") <- cols[[what]]
  cells
}

#' @noRd
split_by_feature <- function(data) {
  cells <- split_by_column(data, "feature")
  if (!is.null(cells)) {
    attr(cells, "feature_column") <- attr(cells, "column")
    split_by_column(data, "block")  # fails early on a missing Block value
  }
  cells
}

#' @noRd
split_by_block <- function(data) split_by_column(data, "block")

#' @noRd
#' @details Number of analyses (Feature x Block cells) in the data.
count_cells <- function(data) {
  cols <- find_columns(data)
  keys <- intersect(c("feature", "block"), names(cols))
  if (!length(keys)) return(1L)
  nrow(unique(as.data.frame(data)[unname(cols[keys])]))
}

#' @noRd
#' @details Checks, once and before the loop, the arguments that do not depend on the data
#'   of a cell: a wrong argument is the user's mistake and stops the call, it is not a
#'   failure of each cell to be recorded in the log. `mu_0` given per position only makes
#'   sense for one analysis: with several cells it must be `NULL` (the mean of each cell) or
#'   a single number.
check_loop_args <- function(kern, lambda_0, mu_0, n_cells) {
  check_lambda_0(lambda_0)
  if (!is.null(mu_0) && (!is.numeric(mu_0) || anyNA(mu_0) || !length(mu_0))) {
    stop("'mu_0' must be NULL, a single number, or one number per position.", call. = FALSE)
  }
  if (length(mu_0) > 1 && n_cells > 1) {
    stop("With several Features or Blocks 'mu_0' must be NULL (the mean of each analysis) or a ",
         "single number, not one number per position.", call. = FALSE)
  }
  fitted <- c("kernel", "bayesomics_fit_set", "bayesomics_block_kernels")
  is_list <- is.list(kern) && !inherits(kern, fitted) && length(kern) > 0 &&
    all(vapply(kern, inherits, logical(1), "kernel"))
  if (!is.null(kern) && !inherits(kern, fitted) && !is_list) {
    stop("'kern' must be a kernel object from the keRnel package, a named list of kernel objects ",
         "(one per group), or the result of fit_kernel() on the same data.", call. = FALSE)
  }
  invisible(NULL)
}

#' @noRd
empty_log <- function() {
  data.frame(Feature = character(0), Block = character(0), type = character(0),
             message = character(0), stringsAsFactors = FALSE)
}

#' @noRd
#' @details Runs `fn(note)` for one Feature (`NULL` when the data has none). Errors and
#'   warnings are recorded and what `note(type, message, block)` is given too; an error gives
#'   a `NULL` result. Returns `list(result, log)`.
run_logged <- function(feature, fn) {
  rows <- list()
  note <- function(type, message, block = NA_character_) {
    rows[[length(rows) + 1]] <<- data.frame(
      Feature = if (is.null(feature)) NA_character_ else feature, Block = block, type = type,
      message = message, stringsAsFactors = FALSE)
  }
  result <- withCallingHandlers(
    tryCatch(fn(note), error = function(e) {
      note("error", conditionMessage(e))
      NULL
    }),
    warning = function(w) {
      note("warning", conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(result = result, log = if (length(rows)) do.call(rbind, rows) else empty_log())
}

#' @noRd
#' @details Same as `run_logged()` for one Block of a Feature: the records carry the Block.
run_block <- function(note, block, fn) {
  withCallingHandlers(
    tryCatch(fn(), error = function(e) {
      note("error", conditionMessage(e), block)
      NULL
    }),
    warning = function(w) {
      note("warning", conditionMessage(w), block)
      invokeRestart("muffleWarning")
    }
  )
}

#' @noRd
#' @details Runs `fn(cell, feature, note)` on every Feature. Returns `list(results, log)`,
#'   `results` named by Feature (`NULL` for a failed one).
run_cells <- function(cells, fn) {
  outs <- lapply(names(cells), function(f) run_logged(f, function(note) fn(cells[[f]], f, note)))
  results <- lapply(outs, `[[`, "result")
  names(results) <- names(cells)
  list(results = results, log = do.call(rbind, c(list(empty_log()), lapply(outs, `[[`, "log"))))
}

#' @noRd
#' @details The kernel to use for one Feature in one Block: the same `kern` everywhere, or,
#'   when `kern` is the result of a `fit_kernel()` on the same data, the kernel fitted for this
#'   Feature (a set) and Block.
kernel_for_cell <- function(kern, feature, block = NA_character_) {
  if (inherits(kern, "bayesomics_fit_set")) {
    fits <- unclass(kern)
    if (is.null(feature) || !feature %in% names(fits)) {
      stop("no fitted kernel for this Feature (its fit failed or was not run: see the log of the fit).",
           call. = FALSE)
    }
    kern <- fits[[feature]]
  }
  if (inherits(kern, "bayesomics_block_kernels")) {
    ks <- unclass(kern)
    if (is.na(block) || !block %in% names(ks)) {
      stop("no fitted kernel for this Block (its fit failed, or the data has no Block column).",
           call. = FALSE)
    }
    kern <- ks[[block]]
  }
  kern
}

#' @noRd
note_dropped <- function(prep, note, block = NA_character_) {
  n <- nrow(prep$dropped)
  if (n) note("warning", sprintf("%d incomplete replicate(s) dropped", n), block)
}

#' @noRd
#' @details The Blocks of a cell: runs `one(data, block)` on each (`block` is `NA` when there
#'   is no Block column) and returns the successful results named by Block, or the single
#'   result when there are no Blocks. `NULL` when every Block failed.
over_blocks <- function(cell, note, one) {
  blocks <- split_by_block(cell)
  if (is.null(blocks)) return(structure(list(one(cell, NA_character_)), single = TRUE))
  res <- lapply(names(blocks), function(b) run_block(note, b, function() one(blocks[[b]], b)))
  names(res) <- names(blocks)
  res[!vapply(res, is.null, logical(1))]
}

## ===========================================================================
## Posterior: one cell, concatenation of the Blocks
## ===========================================================================

#' @noRd
position_inputs <- function(positions) setdiff(names(positions), c(".id", "label", "block"))

#' @noRd
block_id <- function(block, id) paste0(block, " / ", id)

#' @noRd
#' @details Concatenates the posteriors of the Blocks of one Feature (named by Block) into one
#'   posterior. Positions are renamed `<block> / <id>`; the kernel matrices stay separate
#'   (one per Block, see `get_sigmak()`); each group keeps, for every Block it has, the
#'   kernel, the scale `N + lambda_0` and the number of replicates of that Block.
concatenate_posteriors <- function(res, feature) {
  blocks <- names(res)
  kernels <- list(); positions <- list(); mu <- list(); parts <- list()
  for (b in blocks) {
    p   <- res[[b]]
    map <- stats::setNames(block_id(b, p$positions$.id), p$positions$.id)
    for (k in names(p$kernels)) {
      m <- p$kernels[[k]]
      dimnames(m) <- list(unname(map[rownames(m)]), unname(map[colnames(m)]))
      kernels[[block_id(b, k)]] <- m
    }
    pos <- p$positions
    pos$.id <- unname(map)
    pos$block <- b
    pos$label <- if (all(pos$label == "constant")) b else block_id(b, pos$label)
    positions[[b]] <- pos[c(".id", "block", position_inputs(pos), "label")]
    mu[[b]] <- stats::setNames(unname(p$prior$mu_0), unname(map))
    for (g in names(p$groups)) {
      if (is.null(parts[[g]])) parts[[g]] <- list()
      e <- p$groups[[g]]
      parts[[g]][[b]] <- list(muk = stats::setNames(e$muk, unname(map[names(e$muk)])),
                              key = block_id(b, e$kernel_key), scale = e$scale, n_obs = e$n_obs)
    }
  }
  groups <- lapply(parts, function(pg) {
    muk <- do.call(c, unname(lapply(pg, `[[`, "muk")))
    list(muk = muk,
         kernel_key = vapply(pg, `[[`, "", "key"),
         scale = vapply(pg, `[[`, 0, "scale"),
         n_obs = vapply(pg, `[[`, 0L, "n_obs"),
         blocks = stats::setNames(rep(names(pg), vapply(pg, function(x) length(x$muk), 1L)), names(muk)))
  })
  first <- res[[1]]
  structure(
    list(kernels = kernels, groups = groups, positions = do.call(rbind, unname(positions)),
         prior = list(mu_0 = do.call(c, unname(mu)), lambda_0 = first$prior$lambda_0),
         kernel = structure(lapply(res, `[[`, "kernel"), class = "bayesomics_block_kernels"),
         feature = feature, block = NULL, blocks = blocks, columns = first$columns),
    class = "bayesomics_posterior"
  )
}

#' @noRd
posterior_cell <- function(cell, feature, note, kern, mu_0, lambda_0, pooled, df_warn, reml, incomplete) {
  one <- function(d, block) {
    prep <- prepare_data(d, incomplete = incomplete)
    note_dropped(prep, note, block)
    posterior_mean_core(prep, kern = kernel_for_cell(kern, feature, block), mu_0 = mu_0,
                        lambda_0 = lambda_0, pooled = pooled, df_warn = df_warn, reml = reml)
  }
  res <- over_blocks(cell, note, one)
  if (!length(res)) return(NULL)
  if (isTRUE(attr(res, "single"))) return(res[[1]])
  concatenate_posteriors(res, feature)
}

#' @noRd
#' @details One row per Feature and Block: the mean of the prior mean and `lambda_0`.
prior_rows <- function(p, feature) {
  pos <- p$positions
  mu <- p$prior$mu_0
  if (!"block" %in% names(pos)) {
    return(data.frame(Feature = feature, Block = NA_character_, mu_0 = mean(mu),
                      lambda_0 = p$prior$lambda_0, stringsAsFactors = FALSE))
  }
  bl <- unique(pos$block)
  data.frame(Feature = feature, Block = bl,
             mu_0 = vapply(bl, function(b) mean(mu[pos$.id[pos$block == b]]), 0, USE.NAMES = FALSE),
             lambda_0 = p$prior$lambda_0, stringsAsFactors = FALSE)
}

#' @noRd
posterior_by_feature <- function(cells, n_cells, kern, mu_0, lambda_0, pooled, df_warn, reml, incomplete) {
  check_loop_args(kern, lambda_0, mu_0, n_cells)
  out <- run_cells(cells, function(cell, feature, note) {
    posterior_cell(cell, feature, note, kern, mu_0, lambda_0, pooled, df_warn, reml, incomplete)
  })
  warn_if_all_failed(out$results, "posterior computation")
  ok <- !vapply(out$results, is.null, logical(1))
  prior <- if (any(ok)) {
    do.call(rbind, lapply(names(out$results)[ok], function(f) prior_rows(out$results[[f]], f)))
  } else {
    data.frame(Feature = character(0), Block = character(0), mu_0 = numeric(0),
               lambda_0 = numeric(0), stringsAsFactors = FALSE)
  }
  structure(out$results[ok], class = "bayesomics_posterior_set", log = out$log, prior = prior,
            features = names(cells), feature_column = attr(cells, "feature_column"))
}

#' @noRd
#' @details Data with a Block column but no Feature column: the Blocks are analysed and
#'   concatenated into one posterior, whose `log` is attached.
posterior_blocks <- function(data, kern, mu_0, lambda_0, pooled, df_warn, reml, incomplete) {
  check_loop_args(kern, lambda_0, mu_0, count_cells(data))
  out <- run_logged(NULL, function(note) {
    posterior_cell(data, NULL, note, kern, mu_0, lambda_0, pooled, df_warn, reml, incomplete)
  })
  if (is.null(out$result)) {
    msg <- out$log$message[out$log$type == "error"]
    stop("Every Block failed. First error: ", msg[1], call. = FALSE)
  }
  res <- out$result
  res$log <- out$log
  res
}

#' @export
`$.bayesomics_posterior_set` <- function(x, name) {
  if (name %in% c("log", "prior", "features")) return(attr(x, name, exact = TRUE))
  unclass(x)[[name]]
}

#' @noRd
#' @details Replicates of one group as text: `6`, or `5-6` when the Blocks differ.
fmt_replicates <- function(n_obs) {
  r <- range(n_obs)
  if (r[1] == r[2]) as.character(r[1]) else paste0(r[1], "-", r[2])
}

#' @noRd
#' @details One row per Feature tried: number of Blocks (if any), positions, replicates per
#'   group and status (`ok`, a count of failed Blocks and warnings, or `failed`).
posterior_set_summary <- function(x) {
  feats <- attr(x, "features")
  lg <- attr(x, "log")
  res <- unclass(x)
  has_blocks <- any(vapply(res, function(p) !is.null(p$blocks), logical(1)))
  rows <- lapply(feats, function(f) {
    p <- res[[f]]
    n_warn <- sum(lg$Feature %in% f & lg$type == "warning")
    n_bfail <- sum(lg$Feature %in% f & lg$type == "error" & !is.na(lg$Block))
    status <- if (is.null(p)) "failed" else {
      parts <- c(if (n_bfail) sprintf("%d block(s) failed", n_bfail), if (n_warn) sprintf("%d warning(s)", n_warn))
      if (length(parts)) paste(parts, collapse = ", ") else "ok"
    }
    row <- data.frame(Feature = f, stringsAsFactors = FALSE)
    if (has_blocks) row$blocks <- if (is.null(p)) NA_integer_ else length(p$blocks)
    row$positions <- if (is.null(p)) NA_integer_ else nrow(p$positions)
    row$replicates <- if (is.null(p)) NA_character_ else
      paste(vapply(p$groups, function(g) fmt_replicates(g$n_obs), ""), collapse = " / ")
    row$status <- status
    row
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

#' @noRd
warn_if_all_failed <- function(results, what) {
  if (length(results) && all(vapply(results, is.null, logical(1)))) {
    warning("The ", what, " failed for every Feature: see the log (result$log).", call. = FALSE)
  }
}

#' Print the Posteriors of Several Features
#'
#' Summary table of the result of \code{\link{posterior_mean}} on data with a \code{Feature}
#' column: one row per Feature (number of Blocks if the data has a \code{Block} column,
#' positions, replicates per group, status), then a one-line summary of the \code{log}. The
#' posterior of one Feature is \code{x[["<Feature>"]]}, an ordinary posterior; \code{x$log}
#' lists the errors and warnings met in the loop and \code{x$prior} the prior used for each
#' Feature (and Block).
#'
#' @param x The result of \code{\link{posterior_mean}} with a \code{Feature} column.
#' @param ... Unused.
#' @return \code{x}, invisibly.
#' @export
print.bayesomics_posterior_set <- function(x, ...) {
  res <- unclass(x)
  first <- if (length(res)) res[[1]] else NULL
  inputs <- if (!is.null(first)) position_inputs(first$positions) else character(0)
  cat(sprintf("<BayesOmics posterior> %d Feature(s)%s%s\n", length(attr(x, "features")),
              if (!is.null(first)) sprintf(", %d group(s)", length(first$groups)) else "",
              if (length(inputs)) paste0(", input: ", paste(vapply(inputs, function(i) first$columns[[i]], ""), collapse = ", ")) else ""))
  print(posterior_set_summary(x), row.names = FALSE)
  cat(log_line(attr(x, "log"), "post"))
  invisible(x)
}

## ===========================================================================
## Kernel fit of every Feature and Block
## ===========================================================================

#' @noRd
fit_cell <- function(cell, feature, note, kern, mu_0, lambda_0, reml, pooled, pen_diag, verbose,
                     max_iter, factr, pgtol, track_trace, df_warn, incomplete) {
  one <- function(d, block) {
    prep <- prepare_data(d, incomplete = incomplete)
    note_dropped(prep, note, block)
    fit_kernel_core(prep, kern = kern, mu_0 = mu_0, lambda_0 = lambda_0, reml = reml, pooled = pooled,
                    pen_diag = pen_diag, verbose = verbose, max_iter = max_iter, factr = factr,
                    pgtol = pgtol, track_trace = track_trace, df_warn = df_warn)
  }
  res <- over_blocks(cell, note, one)
  if (!length(res)) return(NULL)
  if (isTRUE(attr(res, "single"))) return(res[[1]])
  structure(res, class = "bayesomics_block_kernels")
}

#' @noRd
fit_by_feature <- function(cells, n_cells, kern, mu_0, lambda_0, reml, pooled, pen_diag, verbose,
                           max_iter, factr, pgtol, track_trace, df_warn, incomplete) {
  check_loop_args(kern, lambda_0, mu_0, n_cells)
  out <- run_cells(cells, function(cell, feature, note) {
    fit_cell(cell, feature, note, kern, mu_0, lambda_0, reml, pooled, pen_diag, verbose, max_iter,
             factr, pgtol, track_trace, df_warn, incomplete)
  })
  warn_if_all_failed(out$results, "kernel fit")
  ok <- !vapply(out$results, is.null, logical(1))
  fits <- out$results[ok]
  structure(fits, class = "bayesomics_fit_set", log = out$log, table = fit_table(fits),
            features = names(cells), feature_column = attr(cells, "feature_column"))
}

#' @noRd
#' @details Data with a Block column but no Feature column: one kernel per Block.
fit_blocks <- function(data, kern, mu_0, lambda_0, reml, pooled, pen_diag, verbose, max_iter, factr,
                       pgtol, track_trace, df_warn, incomplete) {
  check_loop_args(kern, lambda_0, mu_0, count_cells(data))
  out <- run_logged(NULL, function(note) {
    fit_cell(data, NULL, note, kern, mu_0, lambda_0, reml, pooled, pen_diag, verbose, max_iter,
             factr, pgtol, track_trace, df_warn, incomplete)
  })
  if (is.null(out$result)) {
    msg <- out$log$message[out$log$type == "error"]
    stop("Every Block failed. First error: ", msg[1], call. = FALSE)
  }
  res <- unclass(out$result)
  structure(res, class = "bayesomics_block_kernels", log = out$log,
            table = fit_table(list(out$result)))
}

#' @noRd
#' @details Hyperparameters of the fitted kernels, one row per Feature, Block and, when one
#'   kernel was fitted per group, Group; one column per hyperparameter, and `converged`
#'   (`NA` for the closed-form fit). The structure of the kernel must be the same everywhere.
fit_table <- function(fits) {
  rows <- list()
  add <- function(k, feature, block) {
    per_group <- !inherits(k, "kernel")
    ks <- if (per_group) k else list(k)
    for (i in seq_along(ks)) {
      hp <- keRnel::get_trainable_params(ks[[i]])
      conv <- attr(ks[[i]], "convergence")
      row <- data.frame(Feature = feature, Block = block, stringsAsFactors = FALSE)
      if (per_group) row$Group <- names(ks)[i]
      rows[[length(rows) + 1]] <<- cbind(row, as.data.frame(as.list(hp), check.names = FALSE, optional = TRUE),
                                         converged = if (is.null(conv)) NA else conv == 0)
    }
  }
  for (i in seq_along(fits)) {
    feature <- if (is.null(names(fits))) NA_character_ else names(fits)[i]
    k <- fits[[i]]
    if (inherits(k, "bayesomics_block_kernels")) {
      for (b in names(unclass(k))) add(unclass(k)[[b]], feature, b)
    } else {
      add(k, feature, NA_character_)
    }
  }
  if (!length(rows)) return(data.frame(Feature = character(0), Block = character(0)))
  shapes <- unique(lapply(rows, names))
  if (length(shapes) > 1) {
    stop("The fitted kernels do not all have the same structure (hyperparameters differ between ",
         "Features or Blocks).", call. = FALSE)
  }
  do.call(rbind, rows)
}

#' @export
`$.bayesomics_fit_set` <- function(x, name) {
  if (name %in% c("log", "table", "features")) return(attr(x, name, exact = TRUE))
  unclass(x)[[name]]
}

#' @export
`$.bayesomics_block_kernels` <- function(x, name) {
  if (name %in% c("log", "table")) return(attr(x, name, exact = TRUE))
  unclass(x)[[name]]
}

#' @noRd
print_fit_table <- function(tab, digits) {
  if (all(is.na(tab$Block))) tab$Block <- NULL
  if (all(is.na(tab$Feature))) tab$Feature <- NULL
  num <- vapply(tab, is.numeric, logical(1))
  tab[num] <- lapply(tab[num], function(v) formatC(v, digits = digits, format = "g"))
  print(tab, row.names = FALSE)
}

#' Print the Kernels Fitted for Several Features or Blocks
#'
#' Table of the fitted hyperparameters of the result of \code{\link{fit_kernel}} on data with a
#' \code{Feature} and/or a \code{Block} column (one row per Feature and Block, and per group
#' with \code{pooled = FALSE}), then a one-line summary of the \code{log}. The kernel of one
#' Feature is \code{x[["<Feature>"]]} (itself indexed by Block when there are Blocks);
#' \code{x$table} is the table and \code{x$log} the log. The whole object can be given to
#' \code{\link{posterior_mean}} as \code{kern}.
#'
#' @param x The result of \code{\link{fit_kernel}} with a \code{Feature} or \code{Block} column.
#' @param digits Significant digits shown. Default 4.
#' @param ... Unused.
#' @return \code{x}, invisibly.

#' @export
print.bayesomics_fit_set <- function(x, digits = 4, ...) {
  cat(sprintf("<BayesOmics kernel fit> %d of %d Feature(s) fitted\n", length(unclass(x)),
              length(attr(x, "features"))))
  print_fit_table(attr(x, "table"), digits)
  cat(log_line(attr(x, "log"), "fit"))
  invisible(x)
}

#' @rdname print.bayesomics_fit_set
#' @export
print.bayesomics_block_kernels <- function(x, digits = 4, ...) {
  tab <- attr(x, "table")
  if (is.null(tab)) {
    cat("<BayesOmics block kernels> ", length(unclass(x)), " Block(s): ",
        paste(names(unclass(x)), collapse = ", "), "\n", sep = "")
    return(invisible(x))
  }
  cat(sprintf("<BayesOmics kernel fit> %d Block(s) fitted\n", length(unclass(x))))
  print_fit_table(tab, digits)
  cat(log_line(attr(x, "log"), "fit"))
  invisible(x)
}
