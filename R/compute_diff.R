#' @importFrom stats pnorm pchisq
#' @importFrom dplyr %>%
#' @importFrom rlang .data

#' @title Compute Overlapping Coefficient between Groups
#'
#' @description
#' Computes a symmetric matrix of pairwise overlapping coefficients (OVL) between
#' every pair of groups.
#'
#' For two groups sharing the same underlying kernel matrix (same \code{kernel_key},
#' i.e. the same set of Input values), their posterior covariances are
#' \eqn{\Sigma_1 = \Sigma/(\lambda_0+N_1)} and \eqn{\Sigma_2 = \Sigma/(\lambda_0+N_2)} for
#' a shared raw kernel matrix \eqn{\Sigma}, so \eqn{\Sigma_2 = c\,\Sigma_1} with
#' \eqn{c = \mathrm{scale}_1/\mathrm{scale}_2}. Writing
#' \eqn{D^2 = (\mu_2-\mu_1)^\top\Sigma_1^{-1}(\mu_2-\mu_1)} and \eqn{d} the dimension
#' (number of shared IDs), the exact Gaussian overlap is used:
#'
#' \itemize{
#'   \item \eqn{c = 1}: \deqn{OVL = 2 \Phi\!\left(-D/2\right)}
#'   \item \eqn{c \ne 1}, with
#'     \eqn{\lambda_1 = D^2/(1-c)^2}, \eqn{\lambda_2 = cD^2/(1-c)^2},
#'     \eqn{t = (D^2 - d(1-c)\ln c)/(1-c)^2}:
#'     \deqn{OVL = \begin{cases}
#'       F_{\chi^2_d(\lambda_1)}(ct) + 1 - F_{\chi^2_d(\lambda_2)}(t), & 0<c<1 \\
#'       F_{\chi^2_d(\lambda_2)}(t) + 1 - F_{\chi^2_d(\lambda_1)}(ct), & c>1
#'     \end{cases}}
#' }
#'
#' Two groups with different \code{kernel_key} (different sets of Input values) do not
#' share a common raw kernel matrix \eqn{\Sigma}, so this closed-form ratio does not
#' apply; an error is raised in that case.
#'
#' When \eqn{c} is not exactly 1 but very close to it (relative difference below
#' \code{1e-6}), the \eqn{c \ne 1} formula above becomes numerically unstable
#' (it divides by \eqn{(1-c)^2}). In that case a warning is issued and the
#' \eqn{c = 1} formula is used instead, with \eqn{\Sigma_1} taken from whichever
#' group has the smaller scale (i.e. the larger, more conservative posterior
#' covariance).
#'
#' Cost: each pair of groups requires one matrix inversion of size \eqn{d \times d}
#' (\eqn{d} = number of shared IDs), so the total cost is \eqn{O(G^2 d^3)} for
#' \eqn{G} groups -- e.g. 10 groups with 400 shared IDs already means about 45
#' inversions of 400x400 matrices. A warning is issued if this is likely to be
#' slow (see \code{max_groups_warn}/\code{max_dim_warn}).
#'
#' @param results A list, typically from \code{\link{posterior_mean}},
#'   with elements \code{kernels} and \code{groups} (one entry per group,
#'   each with \code{muk}, \code{id_to_input}, \code{kernel_key}, \code{scale}).
#' @param max_groups_warn Emit a warning about the \eqn{O(G^2 d^3)} cost above
#'   (see Description) if the number of groups exceeds this. Defaults to \code{50}.
#' @param max_dim_warn Emit the same warning if the number of shared IDs \eqn{d}
#'   exceeds this. Defaults to \code{500}.
#'
#' @return A symmetric matrix of OVL coefficients in \eqn{[0, 1]}, with 1 on the diagonal.
#' @export
#'
#' @examples
#' data <- simu_db(nb_id = 8, nb_group = 2, nb_sample = 5, diff_group = 5)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
#' posterior <- posterior_mean(data, kern)
#' calculate_group_overlaps(posterior)
calculate_group_overlaps <- function(results, max_groups_warn = 50, max_dim_warn = 500) {
  compute_group_diff(results, ovl_metric(), max_groups_warn = max_groups_warn, max_dim_warn = max_dim_warn)
}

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

  keys <- c(intersect(names(draws), "Feature"), draws_input_cols(draws), "Group")
  Diff_mean <- draws %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(keys))) %>%
    dplyr::summarise(Mean = mean(.data$Draw), .groups = "drop")

  list(Diff_proba = dplyr::bind_rows(proba_rows), Diff_mean = Diff_mean)
}
