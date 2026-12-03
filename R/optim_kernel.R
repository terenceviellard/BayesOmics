#' @noRd
#'
#' @details Shared diagonal-jitter loop used by both \code{chol_inv_jitter()}
#'   (returns the inverse) and \code{chol_inv_jitter_diag()} in simu_db.R
#'   (returns the jittered matrix itself). \code{transform} is applied to the
#'   jittered matrix on each attempt and must throw an error (or return NULL)
#'   if the matrix is not positive-definite. Handles \code{pen_diag = 0} by
#'   bumping to \code{1e-6} only once jitter is actually needed, instead of
#'   multiplying zero by ten forever.
jitter_until_pd <- function(mat, pen_diag, transform, max_tries = 20,
                             warn_ratio = 100, label = "jitter_until_pd") {
  initial_pen_diag <- if (pen_diag == 0) 1e-6 else pen_diag
  current <- pen_diag
  for (i in seq_len(max_tries)) {
    mat_j <- mat
    diag(mat_j) <- diag(mat_j) + current
    result <- tryCatch(transform(mat_j), error = function(e) NULL)
    if (!is.null(result)) {
      if (current > warn_ratio * initial_pen_diag) {
        warning(
          label, ": required a jitter of ", signif(current, 3),
          " (", signif(current / initial_pen_diag, 3), "x the initial pen_diag = ",
          signif(initial_pen_diag, 3), ") to reach positive-definiteness; ",
          "this may indicate ill-conditioned kernel hyperparameters."
        )
      }
      return(result)
    }
    last_attempted <- current
    current <- if (current == 0) 1e-6 else 10 * current
  }
  stop(label, ": matrix could not be made positive-definite after ",
       max_tries, " jitter attempts (last attempted pen_diag = ", last_attempted, ").")
}

#' @noRd
#'
#' @details Memoizes the result of `compute()` (expected to be expensive, e.g.
#'   building and inverting a kernel covariance matrix) keyed by exact equality
#'   of `free` (the free/unconstrained hyperparameter vector) against the last
#'   call. `cache` must be a single environment reused across calls (e.g. one
#'   created per `fit_kernel()` run); if `cache` is `NULL`, `compute()` is always
#'   called fresh (no memoization).
cached_cov_inv <- function(cache, free, compute) {
  if (is.null(cache)) {
    return(compute())
  }
  if (!is.null(cache$free) && identical(cache$free, free)) {
    return(cache$inv)
  }
  inv <- compute()
  cache$free <- free
  cache$inv  <- inv
  inv
}

#' @noRd
chol_inv_jitter <- function(mat, pen_diag, max_tries = 20, warn_ratio = 100) {
  jitter_until_pd(mat, pen_diag, function(m) chol2inv(chol(m)),
                  max_tries, warn_ratio, label = "chol_inv_jitter")
}

#' @noRd
#'
#' @details Appends one row to `trace_log$rows` (a plain list, grown by
#'   index) recording a single objective/gradient evaluation. No-ops when
#'   `trace_log` is `NULL`, so callers can pass it unconditionally without
#'   branching, and `track_trace = FALSE` costs nothing beyond the `NULL`
#'   check. `value` is the NLL for `type = "fn"` rows or the gradient norm
#'   for `type = "gr"` rows; `hp` is recorded as a named list so rows can be
#'   reassembled into a data.frame with one column per hyperparameter.
record_trace <- function(trace_log, type, hp, value, t0) {
  if (is.null(trace_log)) {
    return(invisible(NULL))
  }
  i <- length(trace_log$rows) + 1L
  trace_log$rows[[i]] <- c(
    list(eval_type = type, eval_index = i),
    as.list(hp),
    list(value = value, elapsed_sec = as.numeric(proc.time()["elapsed"] - t0))
  )
  invisible(NULL)
}

#' @noRd
#'
#' @details Reassembles `trace_log$rows` (set by `record_trace()`) into a
#'   single data.frame, one row per evaluation. Returns `NULL` when
#'   `trace_log` is `NULL` or no evaluations were recorded.
build_trace_df <- function(trace_log) {
  if (is.null(trace_log) || length(trace_log$rows) == 0) {
    return(NULL)
  }
  do.call(rbind, lapply(trace_log$rows, function(r) as.data.frame(r, stringsAsFactors = FALSE)))
}
