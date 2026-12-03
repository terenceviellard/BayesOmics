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
#' @details Centers `output` on its own `(group, id)`-specific empirical mean
#'   -- used by `fit_kernel()`'s `group_col` argument to pool replicates from
#'   multiple groups without an unmodeled between-group mean shift
#'   contaminating the fitted kernel hyperparameters. Demeaning by `group`
#'   alone (this function's previous behavior) only exactly cancels a
#'   between-group shift that is UNIFORM across every id (`mu_g = mu_0 +
#'   Delta_g * 1_p`); for a real differential-expression pattern (only some
#'   ids shifted, or shifted by different amounts), it leaves a residual that
#'   leaks into the fitted kernel `variance` -- worse the less uniform the
#'   pattern, confirmed empirically to roughly double the package's own OVL
#'   metric on a realistic partial-shift pattern (severe understatement of
#'   real differential signal, not just an internal HP bias). Demeaning by
#'   the full `(group, id)` cell instead removes the group's entire mean
#'   PROFILE (whatever its shape), not just its scalar average, closing this
#'   gap. See `dev/optim_exploration/14_group_and_id_demean/README.md` and
#'   `demeaning_likelihood.tex` for the full derivation, numeric validation
#'   (HP recovery, end-to-end OVL, joint coverage) and known pathological
#'   cases (very small `N` per cell; extreme `mu_random` prior spread).
#'
#'   `n_groups` in the returned list is still the number of distinct
#'   GROUPS (not `groups x ids`): the REML correction's lost degrees of
#'   freedom track the rank of the replicate/row space the mean was
#'   projected out of, not the number of scalar mean parameters estimated --
#'   estimating a full per-group mean VECTOR instead of a per-group scalar
#'   does not change this (proved in `dev/optim_exploration/NOTES_math.md`
#'   sec. 8-9 and `demeaning_likelihood.tex` sec. 6.4).
#'
#'   `tapply()` returns a 1-d array; naive arithmetic on its result (`output -
#'   cell_means[key]`) silently keeps a stray `dim` attribute that breaks
#'   `dmnorm()`'s `is.vector(x)` check downstream, producing a cryptic
#'   "missing value where TRUE/FALSE needed" error with no hint of the real
#'   cause -- guarded here with `unname(as.numeric(...))` and asserted via
#'   `stopifnot()`.
demean_by_group_and_id <- function(output, group, id) {
  key <- interaction(group, id, drop = TRUE)
  cell_means <- tapply(output, key, mean)
  demeaned   <- unname(as.numeric(output - cell_means[key]))
  stopifnot(is.null(dim(demeaned)))
  list(output = demeaned, n_groups = length(unique(group)))
}

#' @noRd
#'
#' @details `df <= 0` means the variance is structurally undefined (as many or
#'   more cells being averaged over as residual observations -- see
#'   `resolve_closed_form_kernel()`'s callers) and always errors; `0 < df <
#'   df_warn` means the fit runs but is noisy (see
#'   `dev/optim_exploration/14_group_and_id_demean/README.md`, point 3: the
#'   coefficient of variation of the fitted variance empirically drops below
#'   0.5 around 8 residual degrees of freedom) and only warns.
check_closed_form_df <- function(df, df_warn, label, pooled) {
  pooling_hint <- if (pooled) "" else ", or pooled = TRUE to share degrees of freedom across groups"
  if (df <= 0) {
    stop(
      "posterior_mean(): not enough residual degrees of freedom to estimate a ",
      "closed-form variance for ", label, " (df = ", df, "); need at least one ",
      "replicate beyond the number of (Group, ID) cells being averaged over ",
      "(more samples", pooling_hint, ")."
    )
  }
  if (df < df_warn) {
    warning(
      "posterior_mean(): only ", df, " residual degree(s) of freedom for ", label,
      " (below df_warn = ", df_warn, "); the closed-form variance estimate will be ",
      "noisy -- consider more replicates", pooling_hint, "."
    )
  }
}

#' @noRd
#'
#' @details Injects the univariate-mode dummy `ID`/`Input` columns (`ID =
#'   "1"`, `Input = 0`) when BOTH are absent from `data`, with a warning --
#'   or errors when only one of the two is present (ambiguous: e.g. a real,
#'   multi-valued `Input` with no `ID` would otherwise get every one of its
#'   distinct positions collapsed onto a single dummy ID). With one distinct
#'   ID/Input per group, every downstream consumer keyed by ID (the kernel
#'   matrix, `compute_group_diff()`, ...) runs unmodified: the "kernel
#'   matrix" is already a literal 1x1 matrix, not a slice of a larger one
#'   (verified in `dev/univariate/01_closed_form_check.R`). Shared by
#'   `posterior_mean()` and `fit_kernel()`'s `kern = NULL` branch so both
#'   switch into univariate mode under the exact same condition, with the
#'   exact same warning/error text (just prefixed by `caller`, e.g.
#'   `"posterior_mean"` or `"fit_kernel"`, so the message still points at
#'   whichever function the user actually called).
inject_univariate_dummy_cols <- function(data, caller) {
  has_id    <- "ID" %in% names(data)
  has_input <- "Input" %in% names(data)
  if (!has_id && !has_input) {
    warning(
      caller, "(): no 'ID'/'Input' columns found in 'data' -- running in ",
      "univariate mode (each group treated as a single feature, no cross-feature ",
      "correlation structure)."
    )
    data$ID    <- "1"
    data$Input <- 0
  } else if (has_id != has_input) {
    stop(
      caller, "(): 'data' has one of 'ID'/'Input' but not the other -- ",
      "either supply both (the general multi-feature case) or neither ",
      "(univariate mode: one feature per group, both added automatically)."
    )
  }
  data
}

#' @noRd
#'
#' @details Closed-form MLE/REML noise variance for `posterior_mean()`'s
#'   `kern = NULL` path (derivation in `dev/univariate/NOTES_univariate.md`):
#'   the minimizer of the exact same restricted likelihood
#'   `fit_kernel(group_col = "Group")` fits numerically via L-BFGS-B, computed
#'   directly instead (validated to agree with the numeric fit to ~1e-6
#'   relative error across 405 configurations in
#'   `dev/univariate/01_closed_form_check.R`). `pooled = TRUE` returns a
#'   single `keRnel::white_noise_kernel()` shared by every group (SSR pooled
#'   across every `(Group, ID)` cell, `df = N_tot - n_cells`); `pooled =
#'   FALSE` returns a named list, one kernel per group (SSR pooled only within
#'   that group's own IDs, `df = N_g - n_ids_in_g`), which `posterior_mean()`
#'   then evaluates separately per group instead of sharing one cached matrix
#'   across groups (see its `groups_list` loop in `R/compute_posterior.R`).
#'   `white_noise_kernel()` (diagonal: `noise` on the diagonal, `0`
#'   off-diagonal) rather than `variance_kernel()` (constant, `noise`
#'   EVERYWHERE including off-diagonal -- i.e. every feature perfectly
#'   correlated, wrong here) is required for correctness whenever a group has
#'   more than one ID: with a single ID (the univariate case) the two are
#'   numerically identical, but they diverge as soon as `nb_id > 1`.
#'
#'   `data` must already be the validated/normalized data.frame
#'   `posterior_mean()` builds internally (character `Group`, non-missing
#'   `ID`), with `Input_ID` present via `normalize_input_cols()`.
resolve_closed_form_kernel <- function(data, pooled, df_warn) {
  obs <- if ("Sample" %in% names(data)) {
    dplyr::distinct(data, .data$Group, .data$ID, .data$Sample, .data$Output)
  } else if (length(unique(data$Input_ID)) > 1) {
    stop(
      "posterior_mean(): closed-form variance estimation (kern = NULL) requires ",
      "a 'Sample' column when Input has more than one dimension (Input_ID), to ",
      "identify individual replicate observations."
    )
  } else {
    unique(data[, c("Group", "ID", "Output")])
  }

  demeaned <- demean_by_group_and_id(obs$Output, obs$Group, obs$ID)
  resid    <- demeaned$output

  if (pooled) {
    n_cells <- length(unique(interaction(obs$Group, obs$ID, drop = TRUE)))
    df      <- length(resid) - n_cells
    check_closed_form_df(df, df_warn, label = "the pooled fit across all groups", pooled = TRUE)
    return(keRnel::white_noise_kernel(noise = sum(resid^2) / df))
  }

  kern_by_group <- lapply(split(seq_along(resid), obs$Group), function(idx) {
    g       <- obs$Group[idx[1]]
    n_ids_g <- length(unique(obs$ID[idx]))
    df_g    <- length(idx) - n_ids_g
    check_closed_form_df(df_g, df_warn, label = paste0("group '", g, "'"), pooled = FALSE)
    keRnel::white_noise_kernel(noise = sum(resid[idx]^2) / df_g)
  })
  kern_by_group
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


#' @noRd
#'
#' @details Accepts `prior_cov` as either a single numeric value (applied as a
#'   uniform diagonal of size `n`) or a square matrix of size `n x n`. Any other
#'   shape produces an informative error naming the offending class/dimensions,
#'   instead of the cryptic failure that would occur from indexing `dim()` on a
#'   non-matrix object.
resolve_prior_cov <- function(prior_cov, n) {
  if (length(prior_cov) == 1 && is.numeric(prior_cov)) {
    return(diag(n) * prior_cov)
  }
  if (!is.matrix(prior_cov)) {
    stop(
      "prior_cov must be a single numeric value (used as a uniform diagonal) ",
      "or a square matrix of size ", n, "x", n, ", but got an object of class '",
      class(prior_cov)[1], "' with length ", length(prior_cov), "."
    )
  }
  if (nrow(prior_cov) != n || ncol(prior_cov) != n) {
    stop(
      "prior_cov must be a square matrix of size ", n, "x", n,
      ", but got a ", nrow(prior_cov), "x", ncol(prior_cov), " matrix."
    )
  }
  prior_cov
}

#' @noRd
# TODO: dmnorm()'s mu <- matrix(rep(mu, n), ncol = p, byrow = TRUE) below
# duplicates mu into a full n x p matrix. Currently harmless because the only
# call site (sum_logGaussian(), passing db$Output as a single vector) always
# has n = 1, but this is an un-enforced assumption -- if dmnorm() is ever
# called with n > 1 this becomes an O(n*p) allocation with no guard or test.
dmnorm <- function(x, mu, inv_Sigma, log = FALSE) {
  if (is.vector(x)) {
    x <- matrix(x, nrow = 1)
  }

  n <- nrow(x)
  p <- ncol(x)

  if (is.vector(mu)) {
    if (length(mu) != p) {
      stop("The length of mu must match the number of columns in x.")
    }
    mu <- matrix(rep(mu, n), ncol = p, byrow = TRUE)
  } else if (is.matrix(mu)) {
    if (ncol(mu) != p || nrow(mu) != n) {
      stop("The dimensions of mu must match the dimensions of x.")
    }
  } else {
    stop("mu must be a vector or a matrix.")
  }

  z <- x - mu


  if (ncol(z) != nrow(inv_Sigma)) {
    if (nrow(z) == nrow(inv_Sigma)) {
      # Transpose z if necessary
      z <- t(z)
    } else {
      stop("The number of columns in z must match the number of rows in inv_Sigma.")
    }
  }

  logdetS <- tryCatch(
    -determinant(inv_Sigma, logarithm = TRUE)$modulus,
    error = function(e) {
      stop(
        "dmnorm: failed to compute the determinant of 'inv_Sigma' (", e$message, "). ",
        "This usually means 'inv_Sigma' is not a valid precision matrix; check the ",
        "kernel covariance and the 'pen_diag' jitter used to build it.",
        call. = FALSE
      )
    }
  )
  attributes(logdetS) <- NULL

  ssq <- sum((z %*% inv_Sigma) * z)

  loglik <- as.vector(-(p * log(2 * pi) + logdetS + ssq) / 2)

  if (log) {
    return(loglik)
  } else {
    return(exp(loglik))
  }
}

#' @noRd
#'
#' @details Recovers one Output value per (grouping key) from a `db` whose
#'   Output is repeated identically across the D `Input_ID` rows of one
#'   observation, aligning the result to `row_order` (a character vector of
#'   `ID` values, e.g. `rownames(input_mat)`). Errors if any ID in `row_order`
#'   is missing from `sub`, or if `sub` doesn't have exactly one Output value
#'   per ID (a contract violation -- Output must not vary across the
#'   Input_ID rows of a single observation).
aligned_output <- function(sub, row_order) {
  out <- dplyr::distinct(sub, .data$ID, .data$Output)
  if (nrow(out) != length(row_order) || !setequal(out$ID, row_order)) {
    stop(
      "Each observation must have exactly one Output value per ID, matching ",
      "the ID set of the Input positions -- check for a ragged design or an ",
      "Output value that varies across the Input_ID rows of one observation."
    )
  }
  out$Output[match(row_order, out$ID)]
}

#' @noRd
#'
#' @details Everything `sum_logGaussian()`/`gr_sum_logGaussian()` derive from
#'   `db` alone (never from the hyperparameters) is computed here, ONCE per
#'   optimization run: the normalized `db`, the input-position matrix, the
#'   replicate structure, and -- for a replicated design -- the
#'   `n_replicates x p` matrix `Y` of outputs aligned on the position order
#'   (one row per Group x Sample). Before this helper existed, every objective
#'   and gradient evaluation redid all of it (a `db[...]` subset plus a
#'   `dplyr::distinct()` per replicate), which cost ~1 ms per replicate per
#'   call and dominated the whole fit (>95 % of the time at p <= 65) while the
#'   actual linear algebra took well under 1 ms. The two likelihood functions
#'   build it on demand when `prep = NULL`, so direct callers are unchanged.
#'
#'   Returns `list(db, n_dim, is_replicated, input_mat, p, Y, output)`;
#'   `Y` is set only when `is_replicated`, `output` (the aligned Output
#'   vector) only for a multi-dimensional, non-replicated design.
prep_likelihood_data <- function(db) {
  db    <- normalize_input_cols(db)
  n_dim <- length(unique(db$Input_ID))
  out   <- list(db = db, n_dim = n_dim, is_replicated = FALSE,
                input_mat = NULL, p = NULL, Y = NULL, output = NULL)

  grp_of <- function() {
    if ("Group" %in% names(db)) interaction(db$Group, db$Sample, drop = TRUE) else db$Sample
  }
  stack_rows <- function(reps, grp, align) {
    do.call(rbind, lapply(reps, function(gs) align(db[grp == gs, ])))
  }

  if (n_dim == 1) {
    unique_inputs <- sort(unique(db$Input))
    p             <- length(unique_inputs)
    out$p         <- p
    if ("Sample" %in% names(db) && nrow(db) > p) {
      grp <- grp_of()
      out$is_replicated <- all(table(grp) == p)
    }
    if (out$is_replicated) {
      out$input_mat <- as.matrix(unique_inputs)
      out$Y <- stack_rows(levels(grp), grp, function(sub) sub$Output[order(sub$Input)])
    }
  } else {
    if (!("ID" %in% names(db))) {
      stop(
        "Multi-dimensional Input (more than one distinct Input_ID) requires ",
        "an 'ID' column to group each observation's Input_ID rows."
      )
    }
    input_mat <- input_matrix_by_id(
      dplyr::distinct(db, .data$ID, .data$Input_ID, .data$Input),
      key_cols = "ID"
    )$matrix
    p   <- nrow(input_mat)
    out$input_mat <- input_mat
    out$p         <- p

    if ("Sample" %in% names(db)) {
      grp         <- grp_of()
      replicates  <- levels(factor(grp))
      obs_per_rep <- vapply(replicates, function(gs) dplyr::n_distinct(db$ID[grp == gs]), integer(1))
      out$is_replicated <- length(replicates) > 1 && all(obs_per_rep == p)
    }
    if (out$is_replicated) {
      out$Y <- stack_rows(replicates, grp, function(sub) aligned_output(sub, rownames(input_mat)))
    } else {
      out$output <- tryCatch(aligned_output(db, rownames(input_mat)), error = function(e) NULL)
    }
  }
  out
}

#' @noRd
#'
#' @details Sum over the rows of `Y` (one replicate each) of
#'   `dmnorm(y_s, mean_vec, inv, log = TRUE)`, in one pass:
#'   `-0.5 * (n_s * (p * log(2 pi) + log|Sigma|) + sum_s z_s' inv z_s)`, with
#'   `inv = Sigma^-1`. Numerically identical to the per-replicate loop (checked
#'   in `test-optim_kernel.R`).
replicated_loglik <- function(Y, mean_vec, inv) {
  n_s <- nrow(Y)
  p   <- ncol(Y)
  Z   <- sweep(Y, 2, mean_vec)
  logdet_sigma <- -as.numeric(determinant(inv, logarithm = TRUE)$modulus)
  -0.5 * (n_s * (p * log(2 * pi) + logdet_sigma) + sum((Z %*% inv) * Z))
}

#' @noRd
#'
#' @details If `cache` is a (single, fresh-per-optimization-run) environment,
#'   the kernel covariance and its inverse are memoized by `free`: since
#'   `fit_kernel()`'s objective and gradient are evaluated at the same
#'   `free` within one L-BFGS-B iteration, this avoids recomputing
#'   `evaluate()` (an O(n^3) operation) twice for the same point.
#'   `cache = NULL` (the default) disables memoization and recomputes as before.
#'
#'   `db` must already contain `Input_ID`/`Input` columns (see
#'   `normalize_input_cols()`, called by `fit_kernel()` before this function is
#'   ever reached). When `db` has exactly one distinct `Input_ID` (the legacy
#'   scalar-Input case, or an explicitly single-dimensional design), the
#'   original scalar-position logic runs unchanged: if `db` also contains a
#'   `Sample` column and duplicate `Input` values (i.e. multiple replicates
#'   share the same input positions), the function uses the correct
#'   replicated likelihood: it builds a pxp kernel matrix on the *unique*
#'   input positions and sums independent log N(y_s; mu, K_p) terms over
#'   each sample s. When `db` has more than one distinct `Input_ID` (a
#'   genuinely multi-dimensional Input), the same replicated/non-replicated
#'   logic is generalized over a p x D matrix of unique ID positions,
#'   requiring an `ID` column to group each observation's Input_ID rows.
#'
#'   `n_groups`, when non-`NULL`, adds the closed-form REML correction for
#'   `n_groups` group-specific means already profiled out of `db$Output`
#'   upstream (by `fit_kernel()`'s `group_col` demeaning step -- see there):
#'   `NLL_REML(theta) = NLL(theta) - (n_groups/2) * log|Sigma'_theta|`. This
#'   is the exact restricted-likelihood correction for `n_groups` fixed,
#'   distinct group means estimated by their own empirical mean (proved in
#'   `dev/optim_exploration/NOTES_math.md`, sec. "Confusion du decalage de
#'   moyenne entre groupes": since Sigma'_theta weighs every replicate
#'   identically, the GLS group-mean estimator collapses exactly to the
#'   plain empirical mean, so the only missing piece versus the true
#'   restricted likelihood is this log-determinant term, which compensates
#'   for the `n_groups` degrees of freedom spent estimating those means).
#'   Requires the `is_replicated` branch (a balanced Group x Sample design);
#'   errors if `n_groups` is supplied for a non-replicated `db`, since the
#'   correction's derivation assumes a well-defined shared p x p Sigma'_theta
#'   reused identically across every replicate.
sum_logGaussian <- function(free, db, prior_mean, kern, prior_cov, pen_diag, cache = NULL,
                            trace_log = NULL, t0 = NULL, n_groups = NULL, prep = NULL) {
  kern <- keRnel::set_free_params(kern, free)
  if (is.null(prep)) prep <- prep_likelihood_data(db)
  db    <- prep$db
  n_dim <- prep$n_dim

  if (n_dim == 1) {
    # -- D = 1: legacy scalar-Input logic, unchanged --------------------------
    unique_inputs <- sort(unique(db$Input))
    p             <- length(unique_inputs)
    is_replicated <- prep$is_replicated

    if (is_replicated) {
      input_mat <- prep$input_mat

      inv <- cached_cov_inv(cache, free, function() {
        cov <- keRnel::evaluate(kern, input_mat, input_mat)
        cov <- cov + resolve_prior_cov(prior_cov, p)
        chol_inv_jitter(cov, pen_diag = pen_diag)
      })

      mean_vec <- if (length(prior_mean) == 1) rep(prior_mean, p) else prior_mean

      log_lik <- replicated_loglik(prep$Y, mean_vec, inv)
      neg_sum_log_likelihood <- -log_lik

      if (!is.null(n_groups)) {
        log_det_sigma <- -as.numeric(determinant(inv, logarithm = TRUE)$modulus)
        neg_sum_log_likelihood <- neg_sum_log_likelihood - (n_groups / 2) * log_det_sigma
      }

    } else {
      if (!is.null(n_groups)) {
        stop(
          "n_groups (REML group correction) requires a balanced replicated ",
          "design (the same features observed for every Group x Sample ",
          "combination); this dataset does not qualify (ragged or ",
          "single-replicate design)."
        )
      }
      input <- as.matrix(db$Input)
      n     <- nrow(input)

      inv <- cached_cov_inv(cache, free, function() {
        cov <- keRnel::evaluate(kern, input, input)
        cov <- cov + resolve_prior_cov(prior_cov, n)
        chol_inv_jitter(cov, pen_diag = pen_diag)
      })

      if (length(prior_mean) == 1) {
        mean_vec <- rep(prior_mean, n)
      } else {
        mean_vec <- prior_mean
        if (length(mean_vec) != n) {
          stop("The length of 'prior_mean' must match the number of rows in db$Input")
        }
      }

      neg_sum_log_likelihood <- -sum(dmnorm(db$Output, mean_vec, inv, log = TRUE))
    }

  } else {
    # -- D > 1: multi-dimensional Input, generalized over the same logic -----
    input_mat     <- prep$input_mat
    p             <- prep$p
    is_replicated <- prep$is_replicated

    if (is_replicated) {
      inv <- cached_cov_inv(cache, free, function() {
        cov <- keRnel::evaluate(kern, input_mat, input_mat)
        cov <- cov + resolve_prior_cov(prior_cov, p)
        chol_inv_jitter(cov, pen_diag = pen_diag)
      })

      mean_vec <- if (length(prior_mean) == 1) rep(prior_mean, p) else prior_mean

      log_lik <- replicated_loglik(prep$Y, mean_vec, inv)
      neg_sum_log_likelihood <- -log_lik

      if (!is.null(n_groups)) {
        log_det_sigma <- -as.numeric(determinant(inv, logarithm = TRUE)$modulus)
        neg_sum_log_likelihood <- neg_sum_log_likelihood - (n_groups / 2) * log_det_sigma
      }

    } else {
      if (!is.null(n_groups)) {
        stop(
          "n_groups (REML group correction) requires a balanced replicated ",
          "design (the same features observed for every Group x Sample ",
          "combination); this dataset does not qualify (ragged or ",
          "single-replicate design)."
        )
      }
      n <- p
      inv <- cached_cov_inv(cache, free, function() {
        cov <- keRnel::evaluate(kern, input_mat, input_mat)
        cov <- cov + resolve_prior_cov(prior_cov, n)
        chol_inv_jitter(cov, pen_diag = pen_diag)
      })

      if (length(prior_mean) == 1) {
        mean_vec <- rep(prior_mean, n)
      } else {
        mean_vec <- prior_mean
        if (length(mean_vec) != n) {
          stop("The length of 'prior_mean' must match the number of rows in db$Input")
        }
      }

      output <- if (is.null(prep$output)) aligned_output(db, rownames(input_mat)) else prep$output
      neg_sum_log_likelihood <- -sum(dmnorm(output, mean_vec, inv, log = TRUE))
    }
  }

  # get_free_params() is deliberately unnamed/positional; label a copy with
  # the corresponding natural-space hyperparameter names (same length, same
  # tree-walk order) purely for a readable trace log -- `free` itself stays
  # untouched, since cached_cov_inv() keys off its exact (unnamed) identity.
  named_free <- free
  names(named_free) <- names(keRnel::get_trainable_params(kern))
  record_trace(trace_log, "fn", named_free, neg_sum_log_likelihood, t0)
  return(neg_sum_log_likelihood)
}

#' @noRd
#'
#' @details Analytic gradient counterpart of `sum_logGaussian()`, in the same
#'   free/unconstrained space: a single `keRnel::kernel_grad_free()` call
#'   returns the covariance derivative with respect to every non-frozen
#'   hyperparameter at once (positional, in `keRnel::get_free_params()`'s
#'   tree-walk order) -- replacing the previous per-hyperparameter
#'   `keRnel::kernel_deriv()` loop entirely. Working positionally in free
#'   space (rather than by natural-space hyperparameter name) is what lets
#'   this stay correct even when `kern` has two sibling sub-kernels sharing a
#'   bare hyperparameter name (e.g. `se_kernel(length_scale=1) +
#'   se_kernel(length_scale=3)`), which `keRnel::kupdate()` cannot address
#'   independently -- see `?keRnel::kernel_grad_free`.
#'
#'   `n_groups`: gradient counterpart of `sum_logGaussian()`'s REML
#'   correction. `d/dtheta_j[-(n_groups/2) * log|Sigma'_theta|] =
#'   -(n_groups/2) * tr(Sigma'^-1 %*% dK/dtheta_j)`, folded into
#'   `common_term` as `+ n_groups * inv` before the existing
#'   `-0.5 * sum(common_term * t(dK))` contraction (so `common_term`'s
#'   sign convention there already accounts for the two minus signs
#'   cancelling) -- see `dev/optim_exploration/11_reml_group_gradient_check.R`
#'   for the finite-difference verification of this term specifically.
gr_sum_logGaussian <- function(free, db, prior_mean, kern, prior_cov, pen_diag, cache = NULL,
                               trace_log = NULL, t0 = NULL, n_groups = NULL, prep = NULL) {
  kern  <- keRnel::set_free_params(kern, free)
  if (is.null(prep)) prep <- prep_likelihood_data(db)
  db    <- prep$db
  n_dim <- prep$n_dim

  if (n_dim == 1) {
    # -- D = 1: legacy scalar-Input logic ------------------------------------
    unique_inputs <- sort(unique(db$Input))
    p             <- length(unique_inputs)
    is_replicated <- prep$is_replicated

    if (is_replicated) {
      input_mat <- prep$input_mat

      inv <- cached_cov_inv(cache, free, function() {
        cov <- keRnel::evaluate(kern, input_mat, input_mat)
        cov <- cov + resolve_prior_cov(prior_cov, p)
        chol_inv_jitter(cov, pen_diag = pen_diag)
      })

      mean_vec <- if (length(prior_mean) == 1) rep(prior_mean, p) else prior_mean
      n_s       <- nrow(prep$Y)
      R         <- sweep(prep$Y, 2, mean_vec) %*% t(inv)   # row s = (inv %*% (y_s - mean))'
      outer_sum <- crossprod(R)
      common_term <- outer_sum - n_s * inv
      if (!is.null(n_groups)) {
        common_term <- common_term + n_groups * inv
      }

      grads <- keRnel::kernel_grad_free(kern, input_mat, input_mat)
      grad  <- vapply(grads, function(dK) -0.5 * sum(common_term * t(dK)), numeric(1))

    } else {
      if (!is.null(n_groups)) {
        stop(
          "n_groups (REML group correction) requires a balanced replicated ",
          "design (the same features observed for every Group x Sample ",
          "combination); this dataset does not qualify (ragged or ",
          "single-replicate design)."
        )
      }
      output <- db$Output
      input  <- as.matrix(db$Input)
      n      <- nrow(input)

      inv <- cached_cov_inv(cache, free, function() {
        cov <- keRnel::evaluate(kern, input, input)
        cov <- cov + resolve_prior_cov(prior_cov, n)
        chol_inv_jitter(cov, pen_diag = pen_diag)
      })

      mean_vec <- if (length(prior_mean) == 1) rep(prior_mean, n) else prior_mean

      prod_inv    <- inv %*% (output - mean_vec)
      common_term <- prod_inv %*% t(prod_inv) - inv

      grads <- keRnel::kernel_grad_free(kern, input, input)
      grad  <- vapply(grads, function(dK) -0.5 * sum(common_term * t(dK)), numeric(1))
    }

  } else {
    # -- D > 1: multi-dimensional Input ---------------------------------------
    input_mat     <- prep$input_mat
    p             <- prep$p
    is_replicated <- prep$is_replicated

    if (is_replicated) {
      inv <- cached_cov_inv(cache, free, function() {
        cov <- keRnel::evaluate(kern, input_mat, input_mat)
        cov <- cov + resolve_prior_cov(prior_cov, p)
        chol_inv_jitter(cov, pen_diag = pen_diag)
      })

      mean_vec <- if (length(prior_mean) == 1) rep(prior_mean, p) else prior_mean
      n_s      <- nrow(prep$Y)

      R         <- sweep(prep$Y, 2, mean_vec) %*% t(inv)
      outer_sum <- crossprod(R)
      common_term <- outer_sum - n_s * inv
      if (!is.null(n_groups)) {
        common_term <- common_term + n_groups * inv
      }

      grads <- keRnel::kernel_grad_free(kern, input_mat, input_mat)
      grad  <- vapply(grads, function(dK) -0.5 * sum(common_term * t(dK)), numeric(1))

    } else {
      if (!is.null(n_groups)) {
        stop(
          "n_groups (REML group correction) requires a balanced replicated ",
          "design (the same features observed for every Group x Sample ",
          "combination); this dataset does not qualify (ragged or ",
          "single-replicate design)."
        )
      }
      n <- p
      inv <- cached_cov_inv(cache, free, function() {
        cov <- keRnel::evaluate(kern, input_mat, input_mat)
        cov <- cov + resolve_prior_cov(prior_cov, n)
        chol_inv_jitter(cov, pen_diag = pen_diag)
      })

      mean_vec <- if (length(prior_mean) == 1) rep(prior_mean, n) else prior_mean
      output   <- if (is.null(prep$output)) aligned_output(db, rownames(input_mat)) else prep$output

      prod_inv    <- inv %*% (output - mean_vec)
      common_term <- prod_inv %*% t(prod_inv) - inv

      grads <- keRnel::kernel_grad_free(kern, input_mat, input_mat)
      grad  <- vapply(grads, function(dK) -0.5 * sum(common_term * t(dK)), numeric(1))
    }
  }

  named_free <- free
  names(named_free) <- names(keRnel::get_trainable_params(kern))
  record_trace(trace_log, "gr", named_free, sqrt(sum(grad^2)), t0)
  return(grad)
}


