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
#'   \code{Group}, \code{Iter}, \code{Draw} and the input columns (if any).
#'
#' @return A list with elements:
#'   \describe{
#'     \item{\code{Diff_proba}}{A tibble with columns \code{Group1}, \code{Group2},
#'       \code{Nb_position} (from 0 to the number of shared positions), \code{Proba} (the
#'       probability mass at that count) and \code{Cumul_proba} (its cumulative sum).}
#'     \item{\code{Diff_mean}}{A tibble with the input columns (if any), \code{Group}
#'       and \code{Mean}, the posterior mean of each (position, group) pair.}
#'   }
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
  groups <- sort(unique(draws$Group))
  if (!all(c("Group", "Iter", "Draw") %in% names(draws))) {
    stop("The following columns are missing: ",
         paste(setdiff(c("Group", "Iter", "Draw"), names(draws)), collapse = ", "),
         " (a table of draws comes from sample_posterior()).", call. = FALSE)
  }
  if (length(groups) < 2) {
    stop("compute_multi_diff() requires at least two groups in 'draws'.", call. = FALSE)
  }

  proba_rows <- lapply(utils::combn(groups, 2, simplify = FALSE), function(p) {
    pair     <- paired_draws(draws, p[1], p[2])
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
