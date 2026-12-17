#' Posterior covariance of one group
#'
#' Builds the dense posterior covariance matrix of one group from a posterior returned by
#' [posterior_mean()]: the kernel matrix of the group's positions (shared by reference
#' between groups with the same positions) divided by the group's `scale` (`N + lambda_0`).
#'
#' For a posterior concatenated from Blocks the blocks are independent: the covariance is
#' block-diagonal, each block being its own kernel matrix divided by its own scale (the
#' number of replicates may differ between Blocks), and zero between blocks. Only the
#' matrix asked for is built.
#'
#' @param group_entry One group of a posterior: `posterior$groups[[group]]`, where
#'   `posterior` is one posterior (for data with a `Feature` column, `set[["<Feature>"]]`).
#' @param kernels The kernel matrices of that posterior: `posterior$kernels`.
#' @return A square matrix, named by the positions' internal identifiers (in the order of
#'   `names(group_entry$muk)`; `posterior$positions` gives their labels).
#' @export
#' @examples
#' data <- simu_db(nb_position = 5, nb_group = 2, nb_sample = 6)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 10)
#' posterior <- posterior_mean(data, kern)[["Feature_1"]]
#' get_sigmak(posterior$groups[[1]], posterior$kernels)
get_sigmak <- function(group_entry, kernels) {
  ids <- names(group_entry$muk)
  if (is.null(group_entry$blocks)) {
    sigmak <- kernels[[group_entry$kernel_key]][ids, ids, drop = FALSE] / group_entry$scale
  } else {
    sigmak <- matrix(0, length(ids), length(ids), dimnames = list(ids, ids))
    block_of <- group_entry$blocks[ids]
    for (b in unique(block_of)) {
      sub <- ids[block_of == b]
      sigmak[sub, sub] <- kernels[[group_entry$kernel_key[[b]]]][sub, sub, drop = FALSE] / group_entry$scale[[b]]
    }
  }
  dimnames(sigmak) <- list(ids, ids)
  sigmak
}

#' @noRd
#'
#' @details Resolves the `kern` argument of `posterior_mean_core()`: `NULL`
#'   (diagonal kernel fitted in closed form), one kernel shared by every group,
#'   or a named list with one kernel per group.
resolve_kernels <- function(kern, prep, mu_0, lambda_0, pooled, df_warn, reml) {
  groups <- unique(prep$data$group)
  if (is.null(kern)) {
    return(closed_form_noise_kernel(prep, mu_0 = mu_0, lambda_0 = lambda_0, pooled = pooled,
                                    df_warn = df_warn, reml = reml))
  }
  is_list <- is.list(kern) && !inherits(kern, "kernel") && length(kern) > 0 &&
    all(vapply(kern, inherits, logical(1), "kernel"))
  if (!inherits(kern, "kernel") && !is_list) {
    stop("'kern' must be a kernel object from the keRnel package, or a named list of kernel ",
         "objects (one per group).", call. = FALSE)
  }
  if (is_list) {
    missing_groups <- setdiff(groups, names(kern))
    if (length(missing_groups)) {
      stop("'kern' is a named list but has no entry for group(s): ",
           paste(missing_groups, collapse = ", "), ".", call. = FALSE)
    }
  }
  kern
}

#' Posterior of ONE analysis (one Feature, one Block)
#'
#' @param prep Output of `prepare_data()`.
#' @inheritParams posterior_mean
#' @return A list of class `bayesomics_posterior` with
#'   * `kernels`: named list of kernel matrices, one per distinct set of
#'     positions (named by their `.id`, shared by reference between the groups
#'     that have these positions);
#'   * `groups`: one entry per group with `muk` (posterior mean, named by
#'     `.id`), `kernel_key` (entry of `kernels`), `scale` (`N + lambda_0`) and
#'     `n_obs` (number of replicates `N`);
#'   * `positions`, `prior` (`mu_0` per position, `lambda_0`), `kernel` (the
#'     kernel(s) used), `feature`, `block`, `columns`.
#' @noRd
posterior_mean_core <- function(prep, kern = NULL, mu_0 = NULL, lambda_0 = 1, pooled = TRUE,
                                df_warn = 8, reml = FALSE) {
  check_lambda_0(lambda_0)
  d    <- prep$data
  pos  <- prep$positions
  mu   <- stats::setNames(resolve_mu0(mu_0, prep), pos$.id)
  kern <- resolve_kernels(kern, prep, mu_0, lambda_0, pooled, df_warn, reml)
  kern_is_shared <- inherits(kern, "kernel")
  X <- position_matrix(pos)

  # Kernel matrices are cached by their set of positions: two groups with the
  # same positions share the same matrix object (no duplication). With one
  # kernel per group, the group name is part of the key so that groups never
  # share a matrix (and a metric that requires a shared kernel refuses them).
  # The key is hashed because it is used as an R symbol name (10,000-byte limit).
  cache <- new.env(hash = TRUE, parent = emptyenv())

  groups <- unique(d$group)
  entries <- lapply(groups, function(g) {
    dg   <- d[d$group == g, , drop = FALSE]
    ids  <- pos$.id[pos$.id %in% dg$.id]            # positions order, only those of the group
    n    <- length(unique(dg$sample))
    sums <- tapply(dg$output, dg$.id, sum)[ids]
    muk  <- (lambda_0 * mu[ids] + sums) / (n + lambda_0)

    key <- rlang::hash(if (kern_is_shared) paste(ids, collapse = ";;") else paste0(g, "\r", paste(ids, collapse = ";;")))
    if (!exists(key, envir = cache, inherits = FALSE)) {
      kern_g <- if (kern_is_shared) kern else kern[[g]]
      mat <- keRnel::evaluate(kern_g, X[ids, , drop = FALSE], X[ids, , drop = FALSE])
      dimnames(mat) <- list(ids, ids)
      assign(key, mat, envir = cache)
    }
    list(muk = stats::setNames(as.numeric(muk), ids), kernel_key = key, scale = n + lambda_0,
         n_obs = as.integer(n))
  })
  names(entries) <- groups

  structure(
    list(kernels = as.list(cache), groups = entries, positions = pos,
         prior = list(mu_0 = mu, lambda_0 = lambda_0), kernel = kern,
         feature = prep$feature, block = prep$block, columns = prep$columns),
    class = "bayesomics_posterior"
  )
}

#' Compute Posterior Means for Different Groups
#'
#' Posterior distribution of the mean of every group, given a kernel:
#'
#' \eqn{p(\mathbf{\mu} \mid y_1, \dots, y_N, \Sigma_{\hat{\theta}}) = \mathcal{N}\left(\mathbf{\mu}; \ \dfrac{\lambda_0 \mu_0 + \sum_{n=1}^{N} y_n}{N + \lambda_0}, \dfrac{1}{N + \lambda_0} \Sigma_{\hat{\theta}}\right)}
#'
#' @details Column names are not case-sensitive. The data must contain \code{Output},
#'   \code{Group} and \code{Sample} (the replicate or individual), and optionally
#'   \code{Input} (one input) or \code{Input_<name>} (one column per input); with no
#'   input column the function runs in **univariate mode** (a warning is issued): each
#'   group is a single position. Each (group, sample) must be observed at every position of
#'   its group. The positions are identified internally; the user never supplies an identifier.
#'
#'   **Several Features.** When the data has a \code{Feature} column, every Feature is an
#'   independent analysis and the function loops over them (even with a single Feature). The
#'   result is then indexed by Feature: \code{post[["gene1"]]} is an ordinary posterior,
#'   \code{post$log} records the errors and warnings met in the loop (a Feature that fails is
#'   logged and the others are still computed; warnings are recorded there instead of being
#'   printed) and \code{post$prior} gives the prior used for each Feature. \code{mu_0} must
#'   then be \code{NULL} (the mean of each Feature) or one number; \code{kern} may be the
#'   result of \code{\link{fit_kernel}} on the same data (one kernel per Feature).
#'
#'   With \code{kern = NULL} a diagonal kernel (every position independent) is fitted in
#'   closed form: with the likelihood of the paper (the default) the noise variance is
#'   \eqn{\lambda_0/(\lambda_0+1) \sum (y-\mu_0)^2 / N}; with \code{reml = TRUE} it is the
#'   REML estimate from the residuals around each group's own mean, which uses neither
#'   \eqn{\mu_0} nor \eqn{\lambda_0}.
#'
#' @importFrom stats setNames
#' @param data A data frame, see Details.
#' @param kern A kernel object (from the keRnel package) used to compute pairwise
#'   covariances, or a named list of kernel objects (one per group) to give each group its
#'   own kernel; metrics that require a shared kernel cannot then compare the groups.
#'   Defaults to \code{NULL}: a diagonal kernel fitted in closed form (see Details).
#'   Noise is part of the kernel (e.g. \code{+ keRnel::white_noise_kernel()}).
#' @param mu_0 Prior mean: \code{NULL} (default, the mean of all \code{Output} values), one
#'   number, or one number per position.
#' @param lambda_0 Prior weight, a positive number (default 1).
#' @param pooled Only used when \code{kern = NULL}. If \code{TRUE} (default), one noise
#'   variance is shared by every group; if \code{FALSE}, each group gets its own, and the
#'   groups then never share a kernel.
#' @param df_warn Only used when \code{kern = NULL}. A warning is issued below this many
#'   replicates (residual degrees of freedom when \code{reml = TRUE}). Default 8.
#' @param reml Only used when \code{kern = NULL}. \code{FALSE} (default): likelihood of the
#'   paper; \code{TRUE}: REML.
#' @param incomplete \code{"error"} (default) stops when a replicate lacks some positions of
#'   its group; \code{"drop"} removes those replicates.
#' @return Without a \code{Feature} column, a list of class \code{bayesomics_posterior} (see
#'   below); with one, a list of class \code{bayesomics_posterior_set}, one such posterior
#'   per Feature (named by Feature), with \code{$log} and \code{$prior}
#'   (see \code{\link{print.bayesomics_posterior_set}}). A posterior has \code{kernels} (kernel matrices
#'   named by position, shared by reference between groups with the same positions),
#'   \code{groups} (per group: \code{muk}, the posterior mean named by position;
#'   \code{kernel_key}; \code{scale}, the divisor \eqn{N + \lambda_0} applied to the kernel
#'   matrix to get the posterior covariance; \code{n_obs}), \code{positions} (table of the
#'   positions with a readable \code{label}), \code{prior} (\code{mu_0}, \code{lambda_0}) and
#'   \code{kernel}. \code{\link{get_sigmak}()} rebuilds the covariance of a group.
#' @export
#'
#' @examples
#' data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
#' posterior <- posterior_mean(data, kern)  # `data` has a Feature column: one analysis per Feature
#' posterior                                 # one row per Feature, then the log
#' posterior[["Feature_1"]]$groups[["1"]]$muk
#' posterior$log
#'
#' # Without a Feature column the result is a single posterior:
#' posterior_mean(data[data$Feature == "Feature_1", names(data) != "Feature"], kern)
#'
#' # Univariate mode (a single position): no input column, no kernel needed --
#' # a warning is issued and the noise variance is estimated in closed form:
#' cpg <- data.frame(
#'   Group  = rep(c("A", "B"), each = 5),
#'   Sample = rep(1:5, 2),
#'   Output = c(rnorm(5, 0, 1), rnorm(5, 3, 1))
#' )
#' uni_posterior <- posterior_mean(cpg)
posterior_mean <- function(data, kern = NULL, mu_0 = NULL, lambda_0 = 1, pooled = TRUE,
                           df_warn = 8, reml = FALSE, incomplete = c("error", "drop")) {
  incomplete <- match.arg(incomplete)
  fast <- posterior_univariate(data, kern, mu_0, lambda_0, pooled, df_warn, reml, incomplete)
  if (!is.null(fast)) return(fast)
  cells <- split_by_feature(data)
  if (!is.null(cells)) {
    return(posterior_by_feature(cells, count_cells(data), kern, mu_0, lambda_0, pooled, df_warn,
                                reml, incomplete))
  }
  if (!is.null(split_by_block(data))) {
    return(posterior_blocks(data, kern, mu_0, lambda_0, pooled, df_warn, reml, incomplete))
  }
  if (inherits(kern, "bayesomics_fit_set")) {
    stop("'kern' comes from a fit on several Features, but 'data' has no Feature column.", call. = FALSE)
  }
  if (inherits(kern, "bayesomics_block_kernels")) {
    stop("no fitted kernel for this Block: 'kern' was fitted per Block but 'data' has no Block column.",
         call. = FALSE)
  }
  prep <- prepare_data(data, incomplete = incomplete)
  posterior_mean_core(prep, kern = kern, mu_0 = mu_0, lambda_0 = lambda_0, pooled = pooled,
                      df_warn = df_warn, reml = reml)
}

#' @noRd
#'
#' @details Short position labels for display only (inputs rounded to `digits`
#'   significant digits, with the user's column names); the exact values stay in
#'   `positions` and in `.id`.
display_labels <- function(positions, columns, digits = 4) {
  inputs <- position_inputs(positions)
  if (!length(inputs)) {
    lab <- if ("block" %in% names(positions)) positions$block else rep("constant", nrow(positions))
    return(stats::setNames(lab, positions$.id))
  }
  parts <- lapply(inputs, function(i) paste0(columns[[i]], "=", signif(positions[[i]], digits)))
  lab <- do.call(paste, c(parts, sep = ", "))
  if ("block" %in% names(positions)) lab <- block_id(positions$block, lab)
  stats::setNames(lab, positions$.id)
}

#' Print a BayesOmics Posterior Object
#'
#' @description
#' Pretty-prints the result of \code{\link{posterior_mean}}: for each group, the posterior
#' mean and the posterior covariance, both truncated to the first \code{max_positions}
#' positions.
#'
#' @param x A list returned by \code{\link{posterior_mean}}.
#' @param digits Number of significant digits used when rounding. Defaults to \code{3}.
#' @param max_positions Number of positions shown (mean and covariance). Defaults to \code{10}.
#' @param ... Unused, included for S3 consistency.
#'
#' @return \code{x}, invisibly.
#' @export
print.bayesomics_posterior <- function(x, digits = 3, max_positions = 10, ...) {
  what <- paste(c(if (!is.null(x$feature)) paste0("Feature ", x$feature),
                  if (!is.null(x$block)) paste0("Block ", x$block),
                  if (!is.null(x$blocks)) paste0(length(x$blocks), " Blocks")), collapse = ", ")
  cat(sprintf("<BayesOmics posterior>%s %d group(s), %d position(s), %d kernel matrix/matrices\n",
              if (nzchar(what)) paste0(" ", what, ":") else "", length(x$groups),
              nrow(x$positions), length(x$kernels)))
  for (g in names(x$groups)) {
    entry  <- x$groups[[g]]
    ids    <- names(entry$muk)
    shown  <- utils::head(ids, max_positions)
    labels <- display_labels(x$positions, x$columns, digits = 4)[match(shown, x$positions$.id)]
    sigmak <- get_sigmak(entry, x$kernels)[shown, shown, drop = FALSE]
    dimnames(sigmak) <- list(labels, labels)
    cat(sprintf("\n-- Group %s (%d position(s), %s replicate(s)) --\n", g, length(ids), fmt_replicates(entry$n_obs)))
    cat("Posterior mean:\n")
    print(round(stats::setNames(entry$muk[shown], labels), digits))
    cat("Posterior covariance:\n")
    print(round(sigmak, digits))
    if (length(ids) > length(shown)) {
      cat(sprintf("... %d more position(s) not shown\n", length(ids) - length(shown)))
    }
  }
  if (!is.null(x$log)) cat("\n", log_line(x$log, "post"), sep = "")
  invisible(x)
}
