# Estimation building blocks for ONE core analysis (one Feature, one Block), working on
# the output of prepare_data(). Likelihood of the paper (Proposition "marginal likelihood
# of the kernel hyperparameters"): the replicates are treated as i.i.d.
#   y_{k,n} | theta ~ N(mu_0, ((lambda_0 + 1) / lambda_0) * Sigma_theta),
# with mu_0 and lambda_0 fixed hyperparameters (default, `reml = FALSE`). With
# `reml = TRUE` the likelihood of the residuals around each group's own mean
# (REML) is used instead: it does not involve mu_0 nor lambda_0.
#
# Internal functions, side by side with the code they will replace (refactor step 2).

#' Prior mean per position: `NULL` (mean of all Output values), a number, or one number per position
#' @return Numeric vector with one value per row of `prep$positions`.
#' @noRd
resolve_mu0 <- function(mu_0, prep) {
  n_pos <- nrow(prep$positions)
  if (is.null(mu_0)) return(rep(mean(prep$data$output), n_pos))
  if (!is.numeric(mu_0) || anyNA(mu_0) || !length(mu_0) %in% c(1, n_pos)) {
    stop("'mu_0' must be NULL, a single number, or one number per position (", n_pos, ").", call. = FALSE)
  }
  rep_len(mu_0, n_pos)
}

#' Scale `c = (lambda_0 + 1) / lambda_0` between the marginal covariance of a replicate and Sigma_theta
#' @noRd
marginal_scale <- function(lambda_0) {
  check_lambda_0(lambda_0)
  (lambda_0 + 1) / lambda_0
}

#' @noRd
check_lambda_0 <- function(lambda_0) {
  if (!is.numeric(lambda_0) || length(lambda_0) != 1 || is.na(lambda_0) || lambda_0 <= 0) {
    stop("'lambda_0' must be a single positive number.", call. = FALSE)
  }
  invisible(lambda_0)
}

#' Input values of the positions as a matrix (rows named by `.id`)
#'
#' One column per input; a single constant column when there is no input
#' (univariate mode), so that a kernel can still be evaluated.
#' @noRd
position_matrix <- function(positions) {
  inputs <- setdiff(names(positions), c(".id", "label"))
  X <- if (length(inputs)) as.matrix(positions[inputs]) else matrix(0, nrow(positions), 1)
  rownames(X) <- positions$.id
  X
}

#' Warn when few replicates (or, for REML, residual degrees of freedom) are available
#' @noRd
check_replicates <- function(n_rep, df_warn, label, pooled, reml = FALSE) {
  if (n_rep < df_warn) warning(replicates_text(n_rep, df_warn, label, pooled, reml), call. = FALSE)
}

#' @noRd
replicates_text <- function(n_rep, df_warn, label, pooled, reml = FALSE) {
  pooling_hint <- if (pooled) "" else ", or pooled = TRUE to share replicates across groups"
  what <- if (reml) " residual degree(s) of freedom (replicates minus groups)" else " replicate(s)"
  paste0("Only ", n_rep, what, " for ", label, " (below df_warn = ", df_warn,
         "): the variance estimate will be imprecise -- consider more replicates", pooling_hint, ".")
}

#' Groups with a single replicate carry no information for REML: error if none has two, message otherwise
#' @param n_per_group Named integer vector: replicates per group.
#' @noRd
check_reml_groups <- function(n_per_group) {
  single <- names(n_per_group)[n_per_group < 2]
  if (length(single) == length(n_per_group)) {
    stop("reml = TRUE needs at least one group with 2 or more replicates.", call. = FALSE)
  }
  if (length(single)) {
    message("Group(s) with a single replicate do not contribute to the REML fit: ",
            paste(single, collapse = ", "), ".")
  }
}

#' Closed-form maximum-likelihood noise variance (diagonal kernel)
#'
#' Maximiser of the paper's likelihood when `Sigma_theta = v * I` (every position
#' independent): `v = lambda_0 / (lambda_0 + 1) * sum (y - mu_0)^2 / N`, N being the
#' number of observations used.
#'
#' @param prep Output of `prepare_data()`.
#' @param mu_0,lambda_0 Fixed prior mean (see `resolve_mu0()`) and prior weight.
#' @param pooled `TRUE`: one variance for all groups (a kernel); `FALSE`: one per
#'   group (a list named by group).
#' @param df_warn Warn below this many replicates (REML: residual degrees of freedom).
#' @param reml `FALSE` (default): likelihood of the paper. `TRUE`: REML, the
#'   likelihood of the residuals around each group's own mean, which uses neither
#'   `mu_0` nor `lambda_0`: `v = sum (y - group mean)^2 / (N_obs - N_cells)`.
#' @return A `keRnel::white_noise_kernel()`, or a named list of them.
#' @noRd
closed_form_noise_kernel <- function(prep, mu_0 = NULL, lambda_0 = 1, pooled = TRUE, df_warn = 8,
                                     reml = FALSE) {
  d    <- prep$data
  cell <- paste(d$group, d$.id, sep = "\r")
  if (reml) {
    resid <- d$output - stats::ave(d$output, cell)
    check_reml_groups(vapply(split(d, d$group), function(x) length(unique(x$sample)), integer(1)))
  } else {
    mu    <- stats::setNames(resolve_mu0(mu_0, prep), prep$positions$.id)
    scale <- 1 / marginal_scale(lambda_0)
    resid <- d$output - mu[d$.id]
  }
  estimate <- function(i, label) {
    n_rep <- nrow(unique(d[i, c("group", "sample")]))
    df    <- if (reml) n_rep - length(unique(d$group[i])) else n_rep
    if (reml && df < 1) {
      stop("REML needs at least 2 replicates in ", label, ".", call. = FALSE)
    }
    check_replicates(df, df_warn, label, pooled, reml)
    # exact test on the values: a deviation that "should" be 0 can be ~1e-34
    if (all(resid[i] == 0)) {
      stop("Zero variance for ", label, ": every 'Output' equals ", if (reml) "its group mean" else "mu_0",
           ", so the noise variance cannot be estimated.", call. = FALSE)
    }
    if (reml) {
      keRnel::white_noise_kernel(noise = sum(resid[i]^2) / (length(i) - length(unique(cell[i]))))
    } else {
      keRnel::white_noise_kernel(noise = scale * sum(resid[i]^2) / length(i))
    }
  }
  if (pooled) return(estimate(seq_along(resid), "all groups"))
  lapply(split(seq_along(resid), d$group), function(i) estimate(i, paste0("group '", d$group[i[1]], "'")))
}

#' Likelihood data: replicate-by-position matrix, position inputs and prior mean
#'
#' @param prep Output of `prepare_data()`.
#' @param groups Groups to use (default: all). With several groups, they must all
#'   have the same positions.
#' @param mu_0 Prior mean (see `resolve_mu0()`).
#' @param reml `FALSE`: raw outputs, reference `mu`. `TRUE`: rows of `Y` are
#'   centred on their own group mean (residuals), `mu` is 0 and `n_eff` is the
#'   number of residual degrees of freedom (replicates minus groups).
#' @return A list: `Y` (one row per replicate = group x sample, one column per
#'   position, in the order of `prep$positions`), `X` (position inputs, one row
#'   per position; a single constant column when there is no input), `mu`
#'   (reference mean, one value per position), `group` (group of each row of
#'   `Y`), `reml` (logical) and `n_eff` (the count multiplying `log|Sigma|`).
#' @noRd
build_likelihood_data <- function(prep, groups = NULL, mu_0 = NULL, reml = FALSE) {
  d   <- prep$data
  pos <- prep$positions
  if (!is.null(groups)) {
    unknown <- setdiff(groups, unique(d$group))
    if (length(unknown)) stop("Unknown group(s): ", paste(unknown, collapse = ", "), ".", call. = FALSE)
    d <- d[d$group %in% groups, , drop = FALSE]
    pos <- pos[pos$.id %in% d$.id, , drop = FALSE]
  }
  by_group <- tapply(d$.id, d$group, function(v) paste(sort(unique(v)), collapse = "\r"))
  if (length(unique(by_group)) > 1) {
    stop("All groups must have the same positions to be fitted together; groups differ in: ",
         paste(names(by_group), collapse = ", "), ".", call. = FALSE)
  }
  mu  <- stats::setNames(resolve_mu0(mu_0, prep), prep$positions$.id)[pos$.id]
  rep <- interaction(d$group, d$sample, drop = TRUE, sep = "\r")
  Y <- matrix(NA_real_, nlevels(rep), nrow(pos), dimnames = list(levels(rep), pos$.id))
  Y[cbind(as.integer(rep), match(d$.id, pos$.id))] <- d$output
  stopifnot(!anyNA(Y))
  X <- position_matrix(pos)
  dimnames(X) <- if (is.null(colnames(X))) NULL else list(NULL, colnames(X))
  grp <- sub("\r.*$", "", levels(rep))
  n_eff <- nrow(Y)
  if (reml) {
    n_per <- table(grp)
    check_reml_groups(stats::setNames(as.integer(n_per), names(n_per)))
    means <- rowsum(Y, grp) / as.vector(n_per[rownames(rowsum(Y, grp))])
    Y     <- Y - means[grp, , drop = FALSE]
    mu    <- rep(0, ncol(Y))
    n_eff <- nrow(Y) - length(n_per)
  }
  list(Y = Y, X = X, mu = unname(mu), group = grp, reml = reml, n_eff = n_eff)
}

#' Scale between the covariance of a row of `ld$Y` and Sigma_theta: `c` (paper) or 1 (REML)
#' @noRd
row_scale <- function(ld, lambda_0) if (isTRUE(ld$reml)) 1 else marginal_scale(lambda_0)

#' Inverse of the row covariance `scale * Sigma_theta` (+ jitter), cached by `free`
#' @noRd
likelihood_cov_inv <- function(free, kern, X, scale, pen_diag, cache) {
  cached_cov_inv(cache, free, function() {
    k <- keRnel::set_free_params(kern, free)
    chol_inv_jitter(scale * keRnel::evaluate(k, X, X), pen_diag = pen_diag)
  })
}

#' Negative log-likelihood, single code path for the paper and for REML
#'
#' Paper (`ld$reml = FALSE`): replicates (rows of `ld$Y`) are i.i.d.
#' `N(ld$mu, c * Sigma_theta)` with `c = (lambda_0 + 1) / lambda_0`.
#' REML (`ld$reml = TRUE`): rows are residuals around the group mean, `n_eff`
#' = replicates - groups independent `N(0, Sigma_theta)` vectors; `lambda_0` and
#' `mu_0` are not used.
#'
#' @param free Free (unconstrained) hyperparameter vector of `kern`.
#' @param ld Output of `build_likelihood_data()`.
#' @param lambda_0 Prior weight (fixed; ignored under REML).
#' @param cache Optional environment shared by `neg_loglik()` and
#'   `grad_neg_loglik()` to avoid inverting the same covariance twice.
#' @noRd
neg_loglik <- function(free, kern, ld, lambda_0 = 1, pen_diag = 1e-6, cache = NULL) {
  inv <- likelihood_cov_inv(free, kern, ld$X, row_scale(ld, lambda_0), pen_diag, cache)
  Z   <- sweep(ld$Y, 2, ld$mu)
  logdet <- -as.numeric(determinant(inv, logarithm = TRUE)$modulus)
  0.5 * (ld$n_eff * (ncol(Z) * log(2 * pi) + logdet) + sum((Z %*% inv) * Z))
}

#' Gradient of `neg_loglik()` with respect to the free hyperparameters
#' @noRd
grad_neg_loglik <- function(free, kern, ld, lambda_0 = 1, pen_diag = 1e-6, cache = NULL) {
  k   <- keRnel::set_free_params(kern, free)
  cc  <- row_scale(ld, lambda_0)
  inv <- likelihood_cov_inv(free, kern, ld$X, cc, pen_diag, cache)
  R      <- sweep(ld$Y, 2, ld$mu) %*% inv
  common <- crossprod(R) - ld$n_eff * inv
  vapply(keRnel::kernel_grad_free(k, ld$X, ld$X), function(dK) -0.5 * cc * sum(common * t(dK)), numeric(1))
}

#' Fit the kernel hyperparameters of ONE analysis (one Feature, one Block)
#'
#' @param prep Output of `prepare_data()`.
#' @inheritParams fit_kernel
#' @return With `kern = NULL`, the closed-form diagonal kernel
#'   (`closed_form_noise_kernel()`): one kernel, or a named list (by group)
#'   when `pooled = FALSE`. With a kernel, the fitted kernel (or a named list of
#'   fitted kernels when `pooled = FALSE`), with attributes `convergence` (0 =
#'   success), `value` (final negative log-likelihood), and, on request,
#'   `trace` (`track_trace = TRUE`) and `optim` (`verbose = TRUE`: the
#'   optimiser's own output).
#' @noRd
fit_kernel_core <- function(prep, kern = NULL, mu_0 = NULL, lambda_0 = 1, reml = FALSE, pooled = TRUE,
                            pen_diag = 1e-6, verbose = FALSE, max_iter = 1000, factr = 1e7,
                            pgtol = 0, track_trace = FALSE, df_warn = 8) {
  check_lambda_0(lambda_0)
  if (is.null(kern)) {
    return(closed_form_noise_kernel(prep, mu_0 = mu_0, lambda_0 = lambda_0, pooled = pooled,
                                    df_warn = df_warn, reml = reml))
  }
  if (!inherits(kern, "kernel")) {
    stop("'kern' must be NULL (closed-form fit) or a kernel object from the keRnel package.", call. = FALSE)
  }

  fit_one <- function(groups, label) {
    ld <- build_likelihood_data(prep, groups = groups, mu_0 = mu_0, reml = reml)
    check_replicates(if (reml) ld$n_eff else nrow(ld$Y), df_warn, label, pooled, reml)
    cache <- new.env(parent = emptyenv())
    # trace_log stays NULL (record_trace() then does nothing) unless requested
    trace_log <- if (track_trace) list2env(list(rows = list()), parent = emptyenv()) else NULL
    t0 <- proc.time()["elapsed"]
    hp_names <- names(keRnel::get_trainable_params(kern))
    named <- function(free) stats::setNames(free, hp_names)

    fn <- function(free) {
      value <- neg_loglik(free, kern, ld, lambda_0, pen_diag, cache)
      record_trace(trace_log, "fn", named(free), value, t0)
      value
    }
    gr <- function(free) {
      grad <- grad_neg_loglik(free, kern, ld, lambda_0, pen_diag, cache)
      record_trace(trace_log, "gr", named(free), sqrt(sum(grad^2)), t0)
      grad
    }
    result <- stats::optim(par = keRnel::get_free_params(kern), fn = fn, gr = gr, method = "L-BFGS-B",
                           control = list(factr = factr, pgtol = pgtol, maxit = max_iter))
    if (result$convergence != 0) {
      warning("L-BFGS-B did not converge (code ", result$convergence, ") for ", label,
              ". Results may be unreliable. Consider increasing max_iter or adjusting pen_diag.",
              call. = FALSE)
    }
    fitted <- keRnel::set_free_params(kern, result$par)
    attr(fitted, "convergence") <- result$convergence
    attr(fitted, "value")       <- result$value
    if (track_trace) attr(fitted, "trace") <- build_trace_df(trace_log)
    if (verbose) attr(fitted, "optim") <- result[c("par", "value", "counts", "convergence", "message")]
    fitted
  }

  if (pooled) return(fit_one(NULL, "all groups"))
  groups <- unique(prep$data$group)
  stats::setNames(lapply(groups, function(g) fit_one(g, paste0("group '", g, "'"))), groups)
}

#' Optimize the Kernel Hyperparameters
#'
#' Fits the hyperparameters of a kernel by maximum likelihood, for one analysis.
#' With the default likelihood (the one of the paper) the replicates are treated as
#' i.i.d. \eqn{N(\mu_0, (\lambda_0+1)/\lambda_0\, \Sigma_\theta)}, with \eqn{\mu_0} and
#' \eqn{\lambda_0} fixed; with \code{reml = TRUE} the likelihood of the residuals around
#' each group's own mean (REML) is used instead, which involves neither \eqn{\mu_0}
#' nor \eqn{\lambda_0}. The result can be passed to \code{\link{posterior_mean}}:
#' \code{posterior_mean(data, kern = fit_kernel(data, kern))} is a two-step pipeline.
#'
#' @details Column names are not case-sensitive; see \code{\link{posterior_mean}} for the
#'   expected columns. With a \code{Feature} column the kernel is fitted separately for every
#'   Feature (an independent analysis each, even with a single Feature) and the result is
#'   indexed by Feature: \code{fit[["gene1"]]} is the kernel of one Feature, \code{fit$table}
#'   the fitted hyperparameters (one row per Feature, one column per hyperparameter, and a
#'   \code{Group} column when \code{pooled = FALSE}) and \code{fit$log} the errors and
#'   warnings met (a Feature that fails is logged and the others are still fitted). The
#'   whole result can be given to \code{\link{posterior_mean}} as \code{kern}. \code{mu_0}
#'   must then be \code{NULL} or one number. Noise is part of the kernel
#'   (e.g. \code{+ keRnel::white_noise_kernel()}).
#'   The construction values of \code{kern} (for example \code{se_kernel(length_scale = 2)})
#'   are the starting point of the optimisation.
#'
#' @param data A data frame, see \code{\link{posterior_mean}}.
#' @param kern \code{NULL} (default): a diagonal kernel fitted in closed form (every
#'   position independent). Otherwise a kernel object from the keRnel package, fitted by
#'   L-BFGS-B.
#' @param mu_0 Prior mean: \code{NULL} (default, the mean of all \code{Output} values), one
#'   number, or one number per position. Not used when \code{reml = TRUE}.
#' @param lambda_0 Prior weight, a positive number (default 1). Not used when
#'   \code{reml = TRUE}.
#' @param reml \code{FALSE} (default): likelihood of the paper; \code{TRUE}: REML (needs at
#'   least one group with two replicates; groups with a single replicate do not contribute).
#' @param pooled \code{TRUE} (default): one kernel fitted on all groups together (they must
#'   have the same positions). \code{FALSE}: one kernel per group, returned as a list named
#'   by group.
#' @param pen_diag Jitter added to the diagonal of the covariance matrix for numerical
#'   stability.
#' @param verbose If \code{TRUE}, the optimiser's own output (\code{par}, \code{value},
#'   \code{counts}, \code{convergence}, \code{message}) is attached to the fitted kernel as
#'   \code{attr(, "optim")}. Ignored when \code{kern = NULL}.
#' @param max_iter,factr,pgtol Control parameters of \code{L-BFGS-B}
#'   (see \code{\link[stats]{optim}}).
#' @param track_trace If \code{TRUE}, the evaluations of the objective and of the gradient
#'   are attached as \code{attr(, "trace")} (a data frame, one row per evaluation).
#' @param df_warn A warning is issued below this many replicates (residual degrees of
#'   freedom when \code{reml = TRUE}). Default 8.
#' @param incomplete \code{"error"} (default) stops when a replicate lacks some positions of
#'   its group; \code{"drop"} removes those replicates.
#'
#' @return With a \code{Feature} column, an object of class \code{bayesomics_fit_set}: one of
#'   the results below per Feature, with \code{$table} and \code{$log} (see
#'   \code{\link{print.bayesomics_fit_set}}). Otherwise, with \code{kern = NULL}, a diagonal
#'   kernel (or, with \code{pooled = FALSE}, a
#'   named list of them). Otherwise the fitted kernel (or a named list when
#'   \code{pooled = FALSE}) with attributes \code{convergence} (0 = success) and
#'   \code{value} (the final negative log-likelihood), and \code{trace} / \code{optim} when
#'   requested.
#' @export
#'
#' @examples
#' data <- simu_db_kernel(nb_position = 8, nb_group = 2, nb_sample = 6)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1) +
#'   keRnel::white_noise_kernel(noise = 1)
#' fit <- fit_kernel(data, kern)  # `data` has a Feature column: one fit per Feature
#' fit                            # fitted hyperparameters, one row per Feature
#' fit$log
#' posterior_mean(data, kern = fit)
#'
#' # REML, one kernel per group, and the optimiser's own output:
#' fit_kernel(data, kern, reml = TRUE, pooled = FALSE, verbose = TRUE)
#'
#' # Closed-form diagonal kernel (no optimisation):
#' fit_kernel(data)
fit_kernel <- function(data, kern = NULL, mu_0 = NULL, lambda_0 = 1, reml = FALSE, pooled = TRUE,
                       pen_diag = 1e-6, verbose = FALSE, max_iter = 1000, factr = 1e7, pgtol = 0,
                       track_trace = FALSE, df_warn = 8, incomplete = c("error", "drop")) {
  incomplete <- match.arg(incomplete)
  fast <- fit_univariate(data, kern, mu_0, lambda_0, reml, pooled, pen_diag, verbose, max_iter,
                         factr, pgtol, track_trace, df_warn, incomplete)
  if (!is.null(fast)) return(fast)
  cells <- split_by_feature(data)
  if (!is.null(cells)) {
    return(fit_by_feature(cells, count_cells(data), kern, mu_0, lambda_0, reml, pooled, pen_diag,
                          verbose, max_iter, factr, pgtol, track_trace, df_warn, incomplete))
  }
  if (!is.null(split_by_block(data))) {
    return(fit_blocks(data, kern, mu_0, lambda_0, reml, pooled, pen_diag, verbose, max_iter, factr,
                      pgtol, track_trace, df_warn, incomplete))
  }
  prep <- prepare_data(data, incomplete = incomplete)
  fit_kernel_core(prep, kern = kern, mu_0 = mu_0, lambda_0 = lambda_0, reml = reml, pooled = pooled,
                  pen_diag = pen_diag, verbose = verbose, max_iter = max_iter, factr = factr,
                  pgtol = pgtol, track_trace = track_trace, df_warn = df_warn)
}
