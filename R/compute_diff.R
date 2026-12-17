#' @importFrom stats pnorm pchisq
#' @importFrom dplyr %>%
#' @importFrom rlang .data
#' @title Compute the Multivariate Distribution of Group Differences
#'
#' @description
#' For every pair of groups present in \code{draws}, computes the empirical distribution
#' (over posterior draws) of the number of positions at which group 1's draw exceeds
#' group 2's -- a multivariate, uncertainty-aware complement to the scalar returned by
#' \code{\link{group_diff}}.
#'
#' The draws of two groups are paired by their \code{Iter} value (see
#' \code{\link{sample_posterior}}), so the row order of \code{draws} does not matter.
#'
#' @param draws A data frame from \code{\link{sample_posterior}}, with columns
#'   \code{Group}, \code{Iter}, \code{Draw} and the input columns (if any). With a
#'   \code{Feature} column every Feature is analysed on its own.
#'
#' @return A list with elements:
#'   \describe{
#'     \item{\code{Diff_proba}}{A tibble with columns \code{Group1}, \code{Group2},
#'       \code{Nb_position} (from 0 to the number of shared positions), \code{Proba} (the
#'       probability mass at that count) and \code{Cumul_proba} (its cumulative sum).}
#'     \item{\code{Diff_mean}}{A tibble with the input columns (if any), \code{Group}
#'       and \code{Mean}, the posterior mean of each (position, group) pair.}
#'   }
#'   With a \code{Feature} column in \code{draws}, a list named by Feature with one such
#'   list per Feature, and \code{$log} (see \code{\link{print.bayesomics_diff_set}}).
#' @export
#'
#' @examples
#' data <- simu_db(nb_position = 8, nb_group = 3, nb_sample = 5, diff_group = 5)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
#' posterior <- posterior_mean(data, kern)
#' draws <- sample_posterior(posterior, n = 500)
#' multi_diff <- compute_multi_diff(draws)
#' multi_diff$Diff_proba
compute_multi_diff <- function(draws) {
  if (is_univariate_draws(draws)) return(compute_multi_diff_univariate(draws))
  by_feature <- split_draws_by_feature(draws)
  if (!is.null(by_feature)) return(over_features(by_feature, compute_multi_diff_one, "bayesomics_diff_set"))
  compute_multi_diff_one(draws)
}

#' @noRd
compute_multi_diff_one <- function(draws) {
  check_draws_columns(draws)
  groups <- sort(unique(draws$Group))
  if (length(groups) < 2) {
    stop("compute_multi_diff() requires at least two groups in 'draws'.", call. = FALSE)
  }
  mats <- stats::setNames(lapply(groups, function(g) draws_matrix(draws, g)), groups)

  proba_rows <- lapply(utils::combn(groups, 2, simplify = FALSE), function(p) {
    pair     <- paired_draws(draws, p[1], p[2], mats)
    n_pos    <- ncol(pair$m1)
    counts   <- rowSums(pair$m1 > pair$m2)
    proba    <- tabulate(counts + 1, nbins = n_pos + 1) / nrow(pair$m1)
    tibble::tibble(Group1 = p[1], Group2 = p[2], Nb_position = 0:n_pos, Proba = proba,
                   Cumul_proba = cumsum(proba))
  })

  keys <- c(intersect(names(draws), "Feature"), draws_block_col(draws), draws_input_cols(draws), "Group")
  Diff_mean <- draws %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(keys))) %>%
    dplyr::summarise(Mean = mean(.data$Draw), .groups = "drop")

  list(Diff_proba = dplyr::bind_rows(proba_rows), Diff_mean = Diff_mean)
}

#' @noRd
#' @details Whether `draws` can take the univariate shortcut: several Features (a character
#'   column), character groups, no input and no Block column, no missing key. Anything else
#'   goes through `compute_multi_diff_one()`, which also gives the error messages.
is_univariate_draws <- function(draws) {
  if (!is.data.frame(draws) || !nrow(draws) || !all(c("Group", "Iter", "Draw") %in% names(draws))) return(FALSE)
  fc <- names(draws)[tolower(names(draws)) == "feature"]
  length(fc) > 0 && is.character(draws[[fc[1]]]) && is.character(draws$Group) && is.numeric(draws$Draw) &&
    !anyNA(draws[[fc[1]]]) && !anyNA(draws$Group) && !anyNA(draws$Iter) &&
    !length(draws_input_cols(draws)) && is.null(draws_block_col(draws))
}

#' @noRd
#' @details Same result as `compute_multi_diff_one()` on every Feature when each group is a
#'   single position: all the draws are placed once in an `Iter x (Feature, group)` matrix,
#'   the means are its column means and the probabilities come from comparing columns. A
#'   Feature that does not fill the matrix properly (a single group, a missing or repeated
#'   draw, other `Iter` values) is left to `compute_multi_diff_one()`.
compute_multi_diff_univariate <- function(draws) {
  feature  <- draws[[names(draws)[tolower(names(draws)) == "feature"][1]]]
  features <- unique(feature)
  groups   <- sort(unique(draws$Group))
  iters    <- sort(unique(draws$Iter))
  n <- length(iters); n_g <- length(groups); n_f <- length(features)

  # One column per (Feature, group): groups vary first. `cell` is the linear index of a draw.
  column <- (match(feature, features) - 1L) * n_g + match(draws$Group, groups)
  cell   <- (column - 1) * n + match(draws$Iter, iters)
  mat <- matrix(NA_real_, n, n_g * n_f)
  mat[cell] <- draws$Draw
  present  <- matrix(tabulate(column, n_g * n_f) > 0, n_g)
  complete <- colSums(matrix(tabulate(cell, n * n_g * n_f) == 1L, n)) == n & !is.na(colSums(mat))
  regular  <- colSums(present) >= 2 & colSums(present & !matrix(complete, n_g)) == 0

  results <- stats::setNames(vector("list", n_f), features)

  if (any(regular)) {
    means <- colMeans(mat)

    # Probabilities: every pair of groups, for all the Features having both at once.
    pairs <- utils::combn(n_g, 2)
    found <- lapply(seq_len(ncol(pairs)), function(k) {
      a <- pairs[1, k]; b <- pairs[2, k]
      f <- which(regular & present[a, ] & present[b, ])
      above <- colSums(mat[, (f - 1L) * n_g + a, drop = FALSE] > mat[, (f - 1L) * n_g + b, drop = FALSE])
      list(f = f, a = rep(a, length(f)), b = rep(b, length(f)), above = above)
    })
    gather <- function(what) unlist(lapply(found, `[[`, what), use.names = FALSE)
    f <- gather("f")
    o <- order(f)                                   # by Feature, pairs kept in their order
    f <- f[o]; above <- gather("above")[o]
    two <- function(x, y) as.vector(rbind(x, y))    # two rows per pair: 0 then 1 position above
    p0 <- (n - above) / n
    p1 <- above / n
    group1 <- rep(groups[gather("a")[o]], each = 2)
    group2 <- rep(groups[gather("b")[o]], each = 2)
    count  <- rep(0:1, times = length(f))
    proba  <- two(p0, p1)
    cumul  <- two(p0, p0 + p1)
    proba_rows <- split(seq_along(proba), rep(f, each = 2))

    # Means: rows sorted by group as dplyr sorts them (C locale).
    by_name <- order(groups, method = "radix")
    keep <- present[by_name, , drop = FALSE] & rep(regular, each = n_g)
    mean_feature <- col(keep)[keep]
    mean_group <- by_name[row(keep)[keep]]
    mean_value <- means[(mean_feature - 1L) * n_g + mean_group]
    mean_rows <- split(seq_along(mean_value), mean_feature)
    with_feature <- "Feature" %in% names(draws)

    results[regular] <- Map(function(f, i, j) {
      mean_cols <- list(Group = groups[mean_group[j]], Mean = mean_value[j])
      if (with_feature) mean_cols <- c(list(Feature = rep(features[f], length(j))), mean_cols)
      list(Diff_proba = tibble::new_tibble(list(Group1 = group1[i], Group2 = group2[i], Nb_position = count[i],
                                                Proba = proba[i], Cumul_proba = cumul[i]), nrow = length(i)),
           Diff_mean = tibble::new_tibble(mean_cols, nrow = length(j)))
    }, which(regular), proba_rows, mean_rows)
  }

  outs <- list()
  if (!all(regular)) {
    left <- features[!regular]
    rows <- feature %in% left
    cells <- split(draws[rows, ], factor(feature[rows], levels = left))
    outs <- lapply(left, function(name) run_logged(name, function(note) compute_multi_diff_one(cells[[name]])))
    results[!regular] <- lapply(outs, `[[`, "result")
  }

  results <- results[!vapply(results, is.null, logical(1))]
  if (!length(results)) warning("The comparison failed for every Feature: see the log (result$log).", call. = FALSE)
  structure(results, class = "bayesomics_diff_set", log = build_log(outs), features = features)
}
