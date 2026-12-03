#' @noRd
#'
#' @details Posterior covariance of one group: the kernel matrix of the group's
#'   positions (shared by reference between groups with the same positions, see
#'   `posterior_mean_core()`) divided by `group_entry$scale` (`N + lambda_0`).
#'   Rows and columns are named by the positions' internal identifiers `.id`,
#'   in the order of `names(group_entry$muk)`.
#'
#'   For a posterior concatenated from Blocks (`group_entry$blocks` is then the Block of
#'   each position) the blocks are independent: the covariance is block-diagonal, each block
#'   being its own kernel matrix divided by its own scale (the number of replicates may
#'   differ between Blocks), and zero between blocks. Only the matrix asked for is built.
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
#'   \code{kernel}. The internal \code{get_sigmak()} rebuilds the covariance of a group.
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

## ===========================================================================
## Block wrapper -- split one BayesOmics problem into several independent,
## smaller ones (one per block, or per (Group, block)), each solved by the
## UNCHANGED posterior_mean()/fit_kernel() pipeline above, then consulted as if
## the result were a single block-diagonal covariance. See
## dev/block_wrapper_demo/README.md for the full design discussion; this is
## the "Option B" integration into R/ decided there.
## ===========================================================================

#' Resolve a Partition Strategy into a Block Assignment
#'
#' @description
#' Generic dispatching on the S3 class of \code{strategy} (a
#' \code{partition_strategy} object, e.g. from \code{\link{partition_by_id}}).
#' Not normally called directly -- \code{\link{fit_block_posterior}} calls it
#' internally -- but exported so custom partition strategies can be tested in
#' isolation, or implemented by defining a new \code{resolve_partition.*}
#' method.
#'
#' @param strategy A \code{partition_strategy} object, or \code{NULL} (one
#'   single dense block, see \code{\link{partition_dense}}).
#' @param ids A character vector of all IDs to assign.
#' @param db The full data frame being partitioned (only needed by strategies
#'   that inspect \code{Input}/annotation columns, e.g.
#'   \code{\link{partition_by_range}}).
#' @return A named character vector, \code{block_of_id[id]}, giving each ID's
#'   block label.
#' @export
resolve_partition <- function(strategy, ids, db = NULL) UseMethod("resolve_partition")

#' @export
resolve_partition.default <- function(strategy, ids, db = NULL) {
  if (is.null(strategy)) return(stats::setNames(rep("ALL", length(ids)), ids))
  if (is.character(strategy) && !is.null(names(strategy))) {
    missing_ids <- setdiff(ids, names(strategy))
    if (length(missing_ids) > 0) {
      stop("resolve_partition(): missing block assignment for ID(s): ",
           paste(missing_ids, collapse = ", "))
    }
    return(as.character(strategy[ids]))
  }
  stop("resolve_partition(): unrecognized partition specification (class: ",
       paste(class(strategy), collapse = "/"), ").")
}

## Natural sort of block labels: compares the final numeric suffix as a
## NUMBER rather than character-by-character -- plain sort() would place
## "blk10" before "blk2". Never affects correctness (every consumer below is
## invariant to block order) but avoids a trap for future code that displays
## or groups adjacent blocks in this order.
#' @noRd
natural_sort <- function(x) {
  suffix_num <- suppressWarnings(as.numeric(sub("^.*?([0-9]+)$", "\\1", x)))
  prefix <- sub("[0-9]+$", "", x)
  x[order(prefix, ifelse(is.na(suffix_num), Inf, suffix_num), x)]
}

#' Explicit Manual ID-to-Block Assignment
#'
#' @param assignment A named character (or coercible) vector, \code{assignment[id]}
#'   giving that ID's block label. Must cover every ID being partitioned.
#' @return A \code{partition_strategy} object usable as
#'   \code{\link{fit_block_posterior}}'s \code{partition} argument.
#' @export
partition_by_id <- function(assignment) {
  structure(list(assignment = assignment), class = c("by_id_partition", "partition_strategy"))
}

#' @export
resolve_partition.by_id_partition <- function(strategy, ids, db = NULL) {
  assignment <- strategy$assignment
  missing_ids <- setdiff(ids, names(assignment))
  if (length(missing_ids) > 0) {
    stop("partition_by_id(): missing assignment for ID(s): ", paste(missing_ids, collapse = ", "))
  }
  if (any(is.na(assignment[ids]))) {
    stop("partition_by_id(): NA block label(s) not allowed.")
  }
  stats::setNames(as.character(assignment[ids]), ids)
}

#' Partition IDs by Slicing Input into Ranges
#'
#' @description
#' Cuts \code{Input} values into intervals (via \code{\link[base]{cut}}); IDs
#' whose Input falls in the same interval go into the same block.
#'
#' @param breaks Explicit interval breakpoints, passed to \code{cut()}. If
#'   \code{NULL} (default), \code{n_bins} equal-width bins spanning the
#'   observed range of \code{Input} are used instead.
#' @param n_bins Number of equal-width bins when \code{breaks} is \code{NULL}.
#'   Defaults to \code{3}.
#' @param input_col Name of the Input column to slice. Defaults to
#'   \code{"Input"}.
#' @param input_id When \code{db} has a multi-dimensional Input (an
#'   \code{Input_ID} column with more than one distinct value), which axis to
#'   slice on. Required in that case -- without it, guessing an axis could
#'   silently cut on the wrong one, so \code{\link{resolve_partition}} errors
#'   instead.
#' @return A \code{partition_strategy} object usable as
#'   \code{\link{fit_block_posterior}}'s \code{partition} argument.
#' @export
partition_by_range <- function(breaks = NULL, n_bins = NULL, input_col = "Input", input_id = NULL) {
  structure(list(breaks = breaks, n_bins = n_bins, input_col = input_col, input_id = input_id),
            class = c("by_range_partition", "partition_strategy"))
}

#' @export
resolve_partition.by_range_partition <- function(strategy, ids, db) {
  if (is.null(db)) stop("partition_by_range(): requires 'db' (needs the Input column).")
  db_axis <- db
  if (!is.null(strategy$input_id)) {
    if (!"Input_ID" %in% names(db)) {
      stop("partition_by_range(): 'input_id' was specified but 'db' has no 'Input_ID' column.")
    }
    db_axis <- db[db$Input_ID == strategy$input_id, , drop = FALSE]
  } else if ("Input_ID" %in% names(db) && length(unique(db$Input_ID)) > 1) {
    stop("partition_by_range(): 'db' has more than one Input_ID axis -- specify which one via ",
         "'input_id' (e.g. partition_by_range(n_bins = 3, input_id = 1)); silently guessing an ",
         "axis would risk cutting on the wrong one.")
  }
  pos <- vapply(ids, function(id) db_axis[[strategy$input_col]][match(id, db_axis$ID)], numeric(1))
  breaks <- strategy$breaks
  if (is.null(breaks)) {
    n_bins <- if (is.null(strategy$n_bins)) 3 else strategy$n_bins
    breaks <- seq(min(pos), max(pos), length.out = n_bins + 1)
  }
  bin <- cut(pos, breaks = breaks, include.lowest = TRUE, labels = FALSE)
  if (any(is.na(bin))) stop("partition_by_range(): some Input value(s) fall outside 'breaks'.")
  stats::setNames(paste0("range_", bin), ids)
}

#' Partition IDs from an External Annotation
#'
#' @param mapping Either a data frame with a \code{by} column and a
#'   \code{Block} column, or a named vector (ID -> block label).
#' @param by Name of the ID column in \code{mapping} when it is a data frame.
#'   Defaults to \code{"ID"}.
#' @return A \code{partition_strategy} object usable as
#'   \code{\link{fit_block_posterior}}'s \code{partition} argument.
#' @export
partition_from_annotation <- function(mapping, by = "ID") {
  structure(list(mapping = mapping, by = by), class = c("annotation_partition", "partition_strategy"))
}

#' @export
resolve_partition.annotation_partition <- function(strategy, ids, db = NULL) {
  mapping <- strategy$mapping
  if (is.data.frame(mapping)) {
    idx <- match(ids, mapping[[strategy$by]])
    if (any(is.na(idx))) {
      stop("partition_from_annotation(): no annotation for ID(s): ",
           paste(ids[is.na(idx)], collapse = ", "))
    }
    return(stats::setNames(as.character(mapping$Block[idx]), ids))
  }
  missing_ids <- setdiff(ids, names(mapping))
  if (length(missing_ids) > 0) {
    stop("partition_from_annotation(): missing mapping for ID(s): ", paste(missing_ids, collapse = ", "))
  }
  stats::setNames(as.character(mapping[ids]), ids)
}

#' Partition IDs by Density-Based Clustering (Reserved, Not Implemented)
#'
#' @description
#' Placeholder for an automatic, density-based partition strategy.
#' Constructing this object is allowed (so it can be passed around and
#' inspected), but \code{\link{resolve_partition}} always errors on it --
#' auto-detection is not implemented yet.
#'
#' @param eps Reserved.
#' @param minPts Reserved.
#' @param ... Reserved.
#' @return A \code{partition_strategy} object that always errors when resolved.
#' @export
partition_dbscan <- function(eps, minPts, ...) {
  structure(list(eps = eps, minPts = minPts, ...), class = c("dbscan_partition", "partition_strategy"))
}

#' @export
resolve_partition.dbscan_partition <- function(strategy, ids, db = NULL) {
  stop("partition_dbscan(): auto-detection is not implemented yet.")
}

#' Dense Partition (a Single Block)
#'
#' @description
#' The "no partitioning at all" extreme: every ID goes into one block, so
#' \code{\link{fit_block_posterior}} degrades exactly to a single call to
#' \code{\link{posterior_mean}} on the whole dataset. Equivalent to passing
#' \code{partition = NULL}.
#'
#' @return \code{NULL} (resolved by \code{\link{resolve_partition}()}'s default method).
#' @export
partition_dense <- function() NULL

#' Diagonal Partition (One Block per ID)
#'
#' @description
#' The opposite extreme from \code{\link{partition_dense}}: every ID is its
#' own singleton block, so every block is a \code{nb_id = 1} problem.
#'
#' @param ids Character vector of IDs to assign one-per-block.
#' @return A \code{partition_strategy} object usable as
#'   \code{\link{fit_block_posterior}}'s \code{partition} argument.
#' @export
partition_diagonal <- function(ids) partition_by_id(stats::setNames(ids, ids))

#' Fit Independent Posteriors per Block
#'
#' @description
#' Splits \code{data} according to \code{partition}, then calls the unchanged
#' \code{\link{posterior_mean}}/\code{\link{fit_kernel}} pipeline independently
#' per sub-problem (per block, or per \code{(Group, block)} when
#' \code{pooled = FALSE}), collecting the results into a list consultable via
#' \code{\link{get_sigmak_block}}/\code{\link{get_muk_block}}. No result
#' fusion happens here -- each sub-problem stays a genuine
#' \code{bayesomics_posterior} object, so no numeric primitive is
#' reimplemented.
#'
#' Passing \code{partition = \link{partition_dense}()} (or, equivalently,
#' \code{NULL}) collapses this to a single sub-problem covering the whole
#' dataset -- with the same \code{pooled} default as \code{posterior_mean()}
#' (\code{TRUE}), this reproduces \code{posterior_mean(data)} exactly, so
#' calling \code{fit_block_posterior()} with nothing else specified stays
#' agnostic to the non-partitioned baseline.
#'
#' @param data A data frame, same requirements as \code{\link{posterior_mean}}.
#' @param partition A \code{partition_strategy} object (e.g.
#'   \code{\link{partition_by_id}}, \code{\link{partition_by_range}},
#'   \code{\link{partition_from_annotation}}, \code{\link{partition_diagonal}}),
#'   or \code{NULL} / \code{\link{partition_dense}()} for a single block.
#' @param kern \code{NULL} (closed form, as in \code{posterior_mean()}), or an
#'   UNFITTED kernel object (template) -- in that case \code{fit_kernel()} is
#'   called once per sub-problem before building its posterior (mirroring how
#'   \code{posterior_mean()} never fits \code{kern} itself when it is
#'   supplied, see \code{R/optim_kernel.R}).
#' @param pooled A single parameter threaded to both branches: when
#'   \code{kern = NULL}, passed straight through to
#'   \code{posterior_mean(kern = NULL, pooled = pooled)}; when \code{kern} is
#'   an unfitted template, \code{TRUE} fits one \code{fit_kernel(group_col =
#'   "Group")} shared across every Group within a block, \code{FALSE} fits an
#'   independent \code{fit_kernel()} per \code{(Group, block)}. Defaults to
#'   \code{TRUE}, matching \code{posterior_mean()}'s own default. See also
#'   \code{\link{fit_kernel}}'s own \code{pooled} argument for the same
#'   pooled/non-pooled choice without the block-partitioning machinery.
#' @param mu_0,lambda_0,obs_noise,df_warn Forwarded to \code{posterior_mean()}
#'   on every sub-problem; see its documentation.
#' @param prior_mean,prior_cov,pen_diag Forwarded to \code{fit_kernel()} when
#'   \code{kern} is an unfitted template; see its documentation.
#' @return A \code{block_posterior_fit} object: a list with
#'   \code{block_results} (named list of per-sub-problem
#'   \code{bayesomics_posterior} objects), \code{block_index} (named list per
#'   Group, mapping block label -> \code{block_results} key), \code{block_of_id}
#'   (the resolved ID -> block assignment), \code{blocks} (block labels, in
#'   natural-sort order), and \code{pooled}.
#' @export
#'
#' @examples
#' data <- simu_db(nb_id = 12, nb_group = 2, nb_sample = 5)
#' ids <- unique(data$ID)
#' partition <- partition_by_id(stats::setNames(rep(c("A", "B"), length.out = length(ids)), ids))
#' fit <- fit_block_posterior(data, partition, kern = NULL, pooled = TRUE)
#' fit$blocks
fit_block_posterior <- function(data, partition, kern = NULL, pooled = TRUE,
                                 mu_0 = 1, lambda_0 = 1, obs_noise = 0, df_warn = 8,
                                 prior_mean = 0, prior_cov = 1, pen_diag = 1e-6) {
  ## posterior_mean() forces Group to character but never ID -- setdiff()/
  ## match()/paste() in resolve_partition() implicitly assume textual IDs; an
  ## ID stored as a factor/integer could otherwise behave unpredictably
  ## (silent coercions). Coerced HERE, before anything else, so
  ## resolve_partition() and the split below all see the same textual IDs.
  data$ID <- as.character(data$ID)
  ## Group must be coerced HERE too, for a different reason: posterior_mean()
  ## coerces it internally, so every sub-problem's res$groups is always keyed
  ## by CHARACTER group labels -- but the bookkeeping below (block_index,
  ## `for (g in groups_all) ... res$groups[[g]]`) reads data$Group directly.
  ## With an un-coerced integer/numeric Group (simu_db()'s default), `[[`
  ## silently switches to POSITIONAL indexing instead of name lookup, which
  ## only "works" by accident when group values happen to equal 1, 2, ... in
  ## their natural order, and throws "subscript out of bounds" as soon as a
  ## group's sub-problem has fewer entries than that positional index (caught
  ## by tests/testthat/test-compute_posterior.R's pooled = FALSE regression
  ## test, using simu_db()'s integer Group as-is).
  data$Group <- as.character(data$Group)
  ids_all <- unique(data$ID)
  block_of_id <- resolve_partition(partition, ids_all, data)
  blocks <- natural_sort(unique(block_of_id))
  groups_all <- unique(data$Group)

  block_results <- list()
  block_index <- stats::setNames(vector("list", length(groups_all)), groups_all)
  for (g in groups_all) block_index[[g]] <- stats::setNames(rep(NA_character_, length(blocks)), blocks)

  fit_one <- function(sub, group_col = NULL) {
    if (is.null(kern)) {
      posterior_mean(sub, kern = NULL, mu_0 = mu_0, lambda_0 = lambda_0,
                      obs_noise = obs_noise, pooled = pooled, df_warn = df_warn)
    } else {
      opt <- fit_kernel(kern, sub, prior_mean = if (is.null(group_col)) prior_mean else NULL,
                        prior_cov = prior_cov, pen_diag = pen_diag, verbose = TRUE,
                        group_col = group_col)
      res <- posterior_mean(sub, kern = opt$kern, mu_0 = mu_0, lambda_0 = lambda_0, obs_noise = obs_noise)
      ## posterior_mean()$kernels stores the CACHED kernel matrix, not the
      ## fitted kernel object -- kept as a separate attribute so callers can
      ## inspect the per-block fitted hyperparameters
      ## (keRnel::get_trainable_params(attr(res, "fitted_kern"))).
      attr(res, "fitted_kern") <- opt$kern
      res
    }
  }

  for (b in blocks) {
    ids_b <- names(block_of_id)[block_of_id == b]
    if (pooled) {
      sub <- data[data$ID %in% ids_b, , drop = FALSE]
      key <- b
      block_results[[key]] <- fit_one(sub, group_col = if (is.null(kern)) NULL else "Group")
      for (g in groups_all) if (g %in% unique(sub$Group)) block_index[[g]][b] <- key
    } else {
      for (g in groups_all) {
        sub <- data[data$ID %in% ids_b & data$Group == g, , drop = FALSE]
        if (nrow(sub) == 0) next
        key <- paste(b, g, sep = "__")
        block_results[[key]] <- fit_one(sub, group_col = NULL)
        block_index[[g]][b] <- key
      }
    }
  }

  structure(
    list(block_results = block_results, block_index = block_index,
         block_of_id = block_of_id, blocks = blocks, pooled = pooled),
    class = "block_posterior_fit"
  )
}

#' Reconstruct Per-Block Posterior Covariances for a Group
#'
#' @description
#' Calls the real, unchanged (internal) \code{get_sigmak()} on each of a group's
#' sub-problem results, collecting one (ID-aligned) covariance matrix per
#' block.
#'
#' @param fit A \code{block_posterior_fit} object from
#'   \code{\link{fit_block_posterior}}.
#' @param group Which group's blocks to reconstruct.
#' @return A named list of covariance matrices, one per block that group
#'   participates in.
#' @export
get_sigmak_block <- function(fit, group) {
  Sigma_blocks <- list()
  for (b in fit$blocks) {
    key <- fit$block_index[[group]][b]
    if (is.na(key)) next
    res <- fit$block_results[[key]]
    if (!(group %in% names(res$groups))) next
    Sigma_blocks[[b]] <- get_sigmak(res$groups[[group]], res$kernels)
  }
  Sigma_blocks
}

#' Concatenate Per-Block Posterior Means for a Group
#'
#' @param fit A \code{block_posterior_fit} object from
#'   \code{\link{fit_block_posterior}}.
#' @param group Which group's blocks to concatenate.
#' @return A single named numeric vector (posterior mean per ID), concatenated
#'   across every block that group participates in.
#' @export
get_muk_block <- function(fit, group) {
  mus <- list()
  for (b in fit$blocks) {
    key <- fit$block_index[[group]][b]
    if (is.na(key)) next
    res <- fit$block_results[[key]]
    if (!(group %in% names(res$groups))) next
    mus[[b]] <- res$groups[[group]]$muk
  }
  ## do.call(c, unname(mus)) rather than unlist(mus): unlist() would prefix
  ## each ID name with its block name (named list of named vectors), which
  ## would break ID matching against Sigma_blocks' rownames.
  do.call(c, unname(mus))
}

#' Assemble a Dense Block-Diagonal Covariance Matrix
#'
#' @description
#' Assembles a list of per-block covariance matrices (as returned by
#' \code{\link{get_sigmak_block}}) into one dense block-diagonal matrix --
#' e.g. to feed into the dense \code{\link{evaluate_metric}} family (such as
#' \code{\link{wasserstein_metric}}) when a metric has no block-decoupled
#' shortcut of its own. Off-block-diagonal entries are exactly \code{0}, not
#' merely small.
#'
#' @param sigma_blocks A named list of covariance matrices, e.g. from
#'   \code{\link{get_sigmak_block}}.
#' @return A dense \code{p x p} matrix (\code{p} = total IDs across blocks),
#'   with \code{dimnames} set to the IDs in block order.
#' @export
as_block_diag_matrix <- function(sigma_blocks) {
  sizes <- vapply(sigma_blocks, nrow, integer(1))
  p <- sum(sizes)
  M <- matrix(0, p, p)
  offset <- 0
  all_ids <- character(0)
  for (Sb in sigma_blocks) {
    n_b <- nrow(Sb)
    M[(offset + 1):(offset + n_b), (offset + 1):(offset + n_b)] <- Sb
    all_ids <- c(all_ids, rownames(Sb))
    offset <- offset + n_b
  }
  dimnames(M) <- list(all_ids, all_ids)
  M
}
