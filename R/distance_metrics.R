#' @importFrom stats pnorm pchisq

## Shared (mu1, mu2, Sigma1, Sigma2) helpers used by more than one metric's
## evaluate_metric() method, so they aren't duplicated inside each method.

#' @noRd
.kl_divergence <- function(mu1, mu2, Sigma1, Sigma2) {
  d <- length(mu1)
  inv2 <- chol_inv_jitter(Sigma2, pen_diag = 1e-6)
  delta <- mu2 - mu1
  logdet1 <- as.numeric(determinant(Sigma1, logarithm = TRUE)$modulus)
  logdet2 <- as.numeric(determinant(Sigma2, logarithm = TRUE)$modulus)
  0.5 * (sum(diag(inv2 %*% Sigma1)) + as.numeric(t(delta) %*% inv2 %*% delta) - d + (logdet2 - logdet1))
}

#' @noRd
.matrix_sqrt_sym <- function(M) {
  eig <- eigen(M, symmetric = TRUE)
  eig$vectors %*% diag(sqrt(pmax(eig$values, 0)), nrow = length(eig$values)) %*% t(eig$vectors)
}


## Covariances that are proportional (Sigma2 = c * Sigma1, as for two groups sharing a
## kernel and differing only by their number of replicates) allow a closed form that avoids
## a matrix square root. Returns c, or NA when they are not proportional.
#' @noRd
.proportional_ratio <- function(Sigma1, Sigma2, tol = 1e-8) {
  k <- which.max(abs(Sigma1))
  r <- Sigma2[k] / Sigma1[k]
  if (is.finite(r) && r > 0 && max(abs(Sigma2 - r * Sigma1)) <= tol * max(abs(Sigma2))) r else NA_real_
}

#' @title Group-Difference Metrics for BayesOmics Posteriors
#'
#' @description
#' A \code{distance_metric} is a lightweight S3 object describing *which*
#' pairwise divergence/distance to compute between two groups' Gaussian
#' posteriors, without itself holding any data. Pass one to
#' \code{\link{compute_group_diff}} (or, for draw-based metrics,
#' \code{\link{compute_group_diff_samples}}) to get a full group x group
#' matrix of values.
#'
#' Two S3 generics drive the dispatch, each with a default method so a new
#' metric only needs to implement \code{evaluate_metric}:
#' \describe{
#'   \item{\code{evaluate_metric(metric, mu1, mu2, Sigma1, Sigma2, ...)}}{
#'     Computes the metric's value for one ordered pair of groups. \code{mu1}/\code{mu2}
#'     are the groups' posterior means (aligned by position), \code{Sigma1}/\code{Sigma2}
#'     their posterior covariances (from the internal \code{get_sigmak()} helper).}
#'   \item{\code{is_symmetric_metric(metric)}}{\code{TRUE} if swapping the two
#'     groups never changes the value (\code{\link{kl_metric}} and
#'     \code{\link{mahalanobis_metric}} are not -- the latter is evaluated
#'     under \eqn{\Sigma_1^{-1}} specifically, so it differs from its swapped
#'     counterpart whenever \eqn{\Sigma_1 \neq \Sigma_2}). Defaults to \code{TRUE}.}
#' }
#'
#' @param metric A \code{distance_metric} object.
#' @param mu1,mu2 Named numeric vectors, the two groups' posterior means (same positions).
#' @param Sigma1,Sigma2 The two groups' posterior covariance matrices (same position order as \code{mu1}/\code{mu2}).
#' @param ... Passed through by decorator metrics; unused by concrete metrics.
#'
#' @return \code{evaluate_metric()} returns a single numeric value.
#'   \code{is_symmetric_metric()} returns a single logical.
#' @export
evaluate_metric <- function(metric, mu1, mu2, Sigma1, Sigma2, ...) {
  UseMethod("evaluate_metric")
}

#' @rdname evaluate_metric
#' @export
is_symmetric_metric <- function(metric) {
  UseMethod("is_symmetric_metric")
}

#' @export
is_symmetric_metric.distance_metric <- function(metric) TRUE

# =============================================================================
# Concrete analytic metrics
# =============================================================================

#' @title Mahalanobis Distance Metric
#' @description The Mahalanobis distance between two groups' posterior means
#'   under \eqn{\Sigma_1}: \eqn{D = \sqrt{(\mu_1-\mu_2)^\top\Sigma_1^{-1}(\mu_1-\mu_2)}}.
#'   It is the quantity that determines the Gaussian overlap when the covariances are
#'   equal. Asymmetric
#'   whenever \eqn{\Sigma_1 \neq \Sigma_2} -- swapping the two groups uses
#'   \eqn{\Sigma_2^{-1}} instead, generally a different value -- so
#'   \code{\link{compute_group_diff}} computes both directions separately
#'   rather than mirroring one across the diagonal (see
#'   \code{is_symmetric_metric.mahalanobis_metric} below).
#' @return A \code{distance_metric} object.
#' @export
mahalanobis_metric <- function() {
  structure(list(), class = c("mahalanobis_metric", "distance_metric"))
}

#' @export
is_symmetric_metric.mahalanobis_metric <- function(metric) FALSE

#' @export
evaluate_metric.mahalanobis_metric <- function(metric, mu1, mu2, Sigma1, Sigma2, ...) {
  delta <- mu1 - mu2
  inv1 <- chol_inv_jitter(Sigma1, pen_diag = 1e-6)
  sqrt(as.numeric(t(delta) %*% inv1 %*% delta))
}

#' @title Gaussian Overlapping Coefficient (OVL) Metric
#' @description The overlapping coefficient \eqn{\int\min(f_1,f_2)\,dx} between two
#'   groups' posteriors, in \eqn{[0, 1]} (1 = identical). It is defined for a
#'   **single position** only (univariate analysis, or one position at a time):
#'   the two posteriors are then univariate Gaussians
#'   \eqn{N(\mu_1,\sigma_1^2)} and \eqn{N(\mu_2,\sigma_2^2)} and the overlap is
#'   exact, whatever the variances. With equal variances it is
#'   \eqn{2\Phi(-|\mu_1-\mu_2|/(2\sigma))}; otherwise the two densities cross at the
#'   two roots of a quadratic and the overlap is the sum of the three
#'   corresponding Gaussian probabilities.
#'
#'   With several positions the joint overlap collapses toward 0 as the number
#'   of positions grows (every position must overlap at once), so it is
#'   refused: use \code{\link{marginal_metric}(ovl_metric())} to average the
#'   per-position overlaps, or the default of \code{\link{group_diff}}.
#' @return A \code{distance_metric} object.
#' @export
ovl_metric <- function() {
  structure(list(), class = c("ovl_metric", "distance_metric"))
}

#' @export
evaluate_metric.ovl_metric <- function(metric, mu1, mu2, Sigma1, Sigma2, ...) {
  if (length(mu1) != 1) {
    stop("ovl_metric() is only defined for a single position (", length(mu1), " given): use ",
         "marginal_metric(ovl_metric()) to average the per-position overlaps, or ",
         "normalised_metric(wasserstein_metric(), power = 0.5).", call. = FALSE)
  }
  s1 <- sqrt(as.numeric(Sigma1)); s2 <- sqrt(as.numeric(Sigma2))
  m1 <- as.numeric(mu1);          m2 <- as.numeric(mu2)
  if (isTRUE(all.equal(s1, s2, tolerance = 1e-10))) {
    return(2 * stats::pnorm(-abs(m1 - m2) / (2 * s1)))
  }
  # Roots of f1 = f2:  a x^2 - 2 b x + c = 0
  a <- 1 / s1^2 - 1 / s2^2
  b <- m1 / s1^2 - m2 / s2^2
  c <- m1^2 / s1^2 - m2^2 / s2^2 - 2 * log(s2 / s1)
  disc <- sqrt(max(b^2 - a * c, 0))
  roots <- sort(c((b - disc) / a, (b + disc) / a))
  # Between the roots the narrower density is the larger one; outside, the wider one.
  narrow <- if (s1 < s2) list(m = m1, s = s1) else list(m = m2, s = s2)
  wide   <- if (s1 < s2) list(m = m2, s = s2) else list(m = m1, s = s1)
  inner  <- stats::pnorm(roots[2], wide$m, wide$s) - stats::pnorm(roots[1], wide$m, wide$s)
  outer  <- stats::pnorm(roots[1], narrow$m, narrow$s) + stats::pnorm(roots[2], narrow$m, narrow$s, lower.tail = FALSE)
  min(max(inner + outer, 0), 1)
}

#' @title Kullback-Leibler Divergence Metric
#' @description The (asymmetric) KL divergence between two groups' Gaussian
#'   posteriors, \eqn{\mathrm{KL}(\mathcal N_1\|\mathcal N_2)} (\code{direction = "1to2"})
#'   or \eqn{\mathrm{KL}(\mathcal N_2\|\mathcal N_1)} (\code{"2to1"}).
#' @param direction Which direction of the (asymmetric) divergence to compute.
#' @return A \code{distance_metric} object.
#' @export
kl_metric <- function(direction = c("1to2", "2to1")) {
  direction <- match.arg(direction)
  structure(list(direction = direction), class = c("kl_metric", "distance_metric"))
}

#' @export
is_symmetric_metric.kl_metric <- function(metric) FALSE

#' @export
evaluate_metric.kl_metric <- function(metric, mu1, mu2, Sigma1, Sigma2, ...) {
  if (identical(metric$direction, "2to1")) {
    .kl_divergence(mu2, mu1, Sigma2, Sigma1)
  } else {
    .kl_divergence(mu1, mu2, Sigma1, Sigma2)
  }
}

#' @title Symmetrized Jeffreys Divergence Metric
#' @description \eqn{J = \mathrm{KL}(\mathcal N_1\|\mathcal N_2) + \mathrm{KL}(\mathcal N_2\|\mathcal N_1)},
#'   computed by summing two \code{\link{kl_metric}} evaluations rather than
#'   re-deriving the formula.
#' @return A \code{distance_metric} object.
#' @export
jeffreys_metric <- function() {
  structure(list(), class = c("jeffreys_metric", "distance_metric"))
}

#' @export
evaluate_metric.jeffreys_metric <- function(metric, mu1, mu2, Sigma1, Sigma2, ...) {
  .kl_divergence(mu1, mu2, Sigma1, Sigma2) + .kl_divergence(mu2, mu1, Sigma2, Sigma1)
}

#' @title Bhattacharyya Distance Metric
#' @description The Bhattacharyya distance between two groups' Gaussian posteriors.
#' @return A \code{distance_metric} object.
#' @export
bhattacharyya_metric <- function() {
  structure(list(), class = c("bhattacharyya_metric", "distance_metric"))
}

#' @export
evaluate_metric.bhattacharyya_metric <- function(metric, mu1, mu2, Sigma1, Sigma2, ...) {
  Sigma_avg <- (Sigma1 + Sigma2) / 2
  delta <- mu1 - mu2
  inv_avg <- chol_inv_jitter(Sigma_avg, pen_diag = 1e-6)
  logdet_avg <- as.numeric(determinant(Sigma_avg, logarithm = TRUE)$modulus)
  logdet1 <- as.numeric(determinant(Sigma1, logarithm = TRUE)$modulus)
  logdet2 <- as.numeric(determinant(Sigma2, logarithm = TRUE)$modulus)
  0.125 * as.numeric(t(delta) %*% inv_avg %*% delta) + 0.5 * (logdet_avg - 0.5 * (logdet1 + logdet2))
}

#' @title Hellinger Distance Metric
#' @description \eqn{H = \sqrt{1 - e^{-D_B}}}, derived from the
#'   \code{\link{bhattacharyya_metric}} distance \eqn{D_B}. Bounded in \eqn{[0, 1]}.
#' @return A \code{distance_metric} object.
#' @export
hellinger_metric <- function() {
  structure(list(), class = c("hellinger_metric", "distance_metric"))
}

#' @export
evaluate_metric.hellinger_metric <- function(metric, mu1, mu2, Sigma1, Sigma2, ...) {
  db <- evaluate_metric(bhattacharyya_metric(), mu1, mu2, Sigma1, Sigma2)
  sqrt(1 - exp(-db))
}

#' @title Wasserstein-2 (Frechet) Distance Metric
#' @description The 2-Wasserstein distance between two multivariate Gaussian
#'   posteriors. When the two covariances are proportional (as for groups sharing
#'   a kernel and differing only by their number of replicates), a closed-form
#'   shortcut avoids a matrix square root entirely; the general
#'   eigendecomposition-based formula is used otherwise. Both give the same value.
#' @return A \code{distance_metric} object.
#' @export
wasserstein_metric <- function() {
  structure(list(), class = c("wasserstein_metric", "distance_metric"))
}

#' @export
evaluate_metric.wasserstein_metric <- function(metric, mu1, mu2, Sigma1, Sigma2, ...) {
  mean_term <- sum((mu1 - mu2)^2)
  c_ratio <- .proportional_ratio(Sigma1, Sigma2)
  if (!is.na(c_ratio)) {
    return(sqrt(mean_term + (1 - sqrt(c_ratio))^2 * sum(diag(Sigma1))))
  }
  sqrt1 <- .matrix_sqrt_sym(Sigma1)
  inner <- sqrt1 %*% Sigma2 %*% sqrt1
  sqrt_inner <- .matrix_sqrt_sym(inner)
  sqrt(max(mean_term + sum(diag(Sigma1 + Sigma2 - 2 * sqrt_inner)), 0))
}

#' @title Mean Absolute Difference of Means Metric
#' @description The mean absolute difference between the two groups' posterior
#'   means over shared IDs, evaluated marginally (per ID) and ignoring the
#'   covariance structure entirely: \eqn{\frac{1}{d}\sum_k |\mu_{1k}-\mu_{2k}|}.
#'   \code{Sigma1}/\code{Sigma2} are accepted (for interface consistency with
#'   \code{\link{evaluate_metric}}) but unused.
#' @return A \code{distance_metric} object.
#' @export
mean_diff_metric <- function() {
  structure(list(), class = c("mean_diff_metric", "distance_metric"))
}

#' @export
evaluate_metric.mean_diff_metric <- function(metric, mu1, mu2, Sigma1, Sigma2, ...) {
  mean(abs(mu1 - mu2))
}

# =============================================================================
# Decorators: wrap a base metric to get a variant
# =============================================================================

#' @title Normalised Metric
#' @description Divides a base metric's value by \eqn{d^{power}} (\eqn{d} =
#'   number of positions), turning a joint quantity into a per-feature rate
#'   that stays roughly constant (rather than growing/collapsing) as \eqn{d}
#'   changes under a constant per-feature effect. Forwards
#'   the wrapped metric.
#' @param base A \code{distance_metric} object to normalize.
#' @param power The exponent applied to \eqn{d} (e.g. \code{0.5} for \eqn{\sqrt d}, \code{1} for \eqn{d}).
#' @return A \code{distance_metric} object.
#' @export
normalised_metric <- function(base, power) {
  if (!inherits(base, "distance_metric")) {
    stop("'base' must be a distance_metric object.")
  }
  structure(list(base = base, power = power), class = c("normalised_metric", "distance_metric"))
}

#' @export
is_symmetric_metric.normalised_metric <- function(metric) is_symmetric_metric(metric$base)

#' @export
evaluate_metric.normalised_metric <- function(metric, mu1, mu2, Sigma1, Sigma2, ...) {
  d <- length(mu1)
  base_val <- evaluate_metric(metric$base, mu1, mu2, Sigma1, Sigma2, ...)
  base_val / d^metric$power
}

#' @title Marginal-Averaged Metric
#' @description Averages a base metric's *univariate* value over each shared
#'   ID individually, rather than evaluating it jointly on the full
#'   \eqn{d}-dimensional posterior. This sidesteps metrics like
#'   \code{\link{ovl_metric}} requiring *every* dimension to overlap
#'   simultaneously, at the cost of losing joint (cross-ID correlation)
#'   \code{\link{is_symmetric_metric}} to the wrapped metric.
#' @param base A \code{distance_metric} object to marginalize.
#' @return A \code{distance_metric} object.
#' @export
marginal_metric <- function(base) {
  if (!inherits(base, "distance_metric")) {
    stop("'base' must be a distance_metric object.")
  }
  structure(list(base = base), class = c("marginal_metric", "distance_metric"))
}

#' @export
is_symmetric_metric.marginal_metric <- function(metric) is_symmetric_metric(metric$base)

#' @export
evaluate_metric.marginal_metric <- function(metric, mu1, mu2, Sigma1, Sigma2, ...) {
  ids <- names(mu1)
  vals <- vapply(ids, function(k) {
    evaluate_metric(metric$base, mu1[k], mu2[k], Sigma1[k, k, drop = FALSE], Sigma2[k, k, drop = FALSE],
                    ...)
  }, numeric(1))
  mean(vals)
}

#' @title Total Variation Distance
#' @description Total variation distance between the two groups' posteriors,
#'   \eqn{TV(f,g) = 1 - \int \min(f,g)\,dx}. This is a general identity for
#'   any two densities (not an approximation specific to Gaussians): since
#'   \eqn{\int(f+g)\,dx = 2}, \eqn{\int|f-g|\,dx = 2 - 2\int\min(f,g)\,dx}, so
#'   \eqn{TV = \tfrac12\int|f-g|\,dx = 1 - \int\min(f,g)\,dx} always. Because
#'   \code{\link{ovl_metric}} already computes \eqn{\int\min(f,g)\,dx} in
#'   closed form, TVD is just \code{1 - } that value -- a thin decorator
#'   around it rather than a new closed-form derivation. Forwards
#'   the wrapped metric.
#' @param base A \code{distance_metric} object whose value is an overlap
#'   coefficient (\code{\link{ovl_metric}} by default). Passing anything else
#'   is meaningless (TVD is only defined via an overlap coefficient), but
#'   left as a parameter so a decorated OVL variant (e.g. \code{marginal_metric(ovl_metric())})
#'   can be turned into its own TVD analogue too.
#' @return A \code{distance_metric} object.
#' @export
tvd_metric <- function(base = ovl_metric()) {
  if (!inherits(base, "distance_metric")) {
    stop("'base' must be a distance_metric object.")
  }
  structure(list(base = base), class = c("tvd_metric", "distance_metric"))
}

#' @export
is_symmetric_metric.tvd_metric <- function(metric) is_symmetric_metric(metric$base)

#' @export
evaluate_metric.tvd_metric <- function(metric, mu1, mu2, Sigma1, Sigma2, ...) {
  1 - evaluate_metric(metric$base, mu1, mu2, Sigma1, Sigma2, ...)
}

#' @title Fraction of Individually Significant Features
#' @description For each shared ID, computes the z-score
#'   \eqn{(\mu_{1k}-\mu_{2k})/\sqrt{\Sigma_{1,kk}+\Sigma_{2,kk}}} and returns
#'   the proportion of IDs whose absolute z-score exceeds \code{threshold} --
#'   a nonparametric, per-feature summary that stays a proportion in
#'   \eqn{[0, 1]} regardless of \eqn{d}.
#' @param threshold The absolute z-score threshold above which an ID counts
#'   as individually significant. Defaults to \code{1.96}.
#' @return A \code{distance_metric} object.
#' @export
significant_fraction_metric <- function(threshold = 1.96) {
  structure(list(threshold = threshold), class = c("significant_fraction_metric", "distance_metric"))
}

#' @export
evaluate_metric.significant_fraction_metric <- function(metric, mu1, mu2, Sigma1, Sigma2, ...) {
  ids <- names(mu1)
  var1 <- diag(Sigma1)[ids]
  var2 <- diag(Sigma2)[ids]
  z <- (mu1 - mu2) / sqrt(var1 + var2)
  mean(abs(z) > metric$threshold)
}

# =============================================================================
# Driver
# =============================================================================

## Readable names of positions (from `results$positions` when available).
#' @noRd
.position_labels <- function(results, ids) {
  pos <- results$positions
  if (is.null(pos) || !all(c(".id", "label") %in% names(pos))) return(ids)
  lab <- stats::setNames(pos$label, pos$.id)[ids]
  ifelse(is.na(lab), ids, lab)
}

#' @title Compute a Pairwise Group-Difference Metric
#'
#' @description
#' For every pair of groups in \code{results}, aligns their posterior
#' means/covariances by position and evaluates \code{metric} via
#' \code{\link{evaluate_metric}}. The two groups being compared must cover the same
#' set of positions (an error naming the differing positions is raised otherwise).
#'
#' @param results The object returned by \code{\link{posterior_mean}}.
#' @param metric A \code{distance_metric} object, e.g.
#'   \code{\link{wasserstein_metric}()}, \code{\link{kl_metric}()},
#'   \code{\link{ovl_metric}()} (a single position only).
#' @param max_groups_warn Emit a warning about the \eqn{O(G^2 d^3)} cost of
#'   the underlying matrix operations if the number of groups exceeds this. Defaults to \code{50}.
#' @param max_dim_warn Emit the same warning if the number of positions \eqn{d}
#'   exceeds this. Defaults to \code{500}.
#'
#' @return With a \code{Feature} column in the data (a set of posteriors), a list named by
#'   Feature of the matrices described next, with \code{$log} (see
#'   \code{\link{print.bayesomics_diff_set}}); a group absent from a Feature gives \code{NA}
#'   in its row and column. Otherwise, a square matrix of metric values, one row/column per
#'   group. The
#'   diagonal is each group's self-comparison value (computed via
#'   \code{evaluate_metric}, so it is \code{1} for \code{\link{ovl_metric}}
#'   and \code{0} for distance-like metrics, without special-casing). For
#'   metrics where \code{\link{is_symmetric_metric}} is \code{FALSE} (e.g.
#'   \code{\link{kl_metric}}), the matrix itself is not symmetric.
#' @export
#'
#' @examples
#' data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5, diff_group = 5)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
#' posterior <- posterior_mean(data, kern)
#' compute_group_diff(posterior, mahalanobis_metric())
compute_group_diff <- function(results, metric, max_groups_warn = 50, max_dim_warn = 500) {
  if (inherits(results, "bayesomics_posterior_set")) {
    if (!inherits(metric, "distance_metric")) {
      stop("'metric' must be a distance_metric object (e.g. wasserstein_metric(), kl_metric(), ovl_metric()).",
           call. = FALSE)
    }
    return(compare_posterior_set(results, function(p) compute_group_diff(p, metric, max_groups_warn, max_dim_warn)))
  }
  if (!is.list(results) || !all(c("kernels", "groups") %in% names(results))) {
    stop("'results' must be the object returned by posterior_mean().", call. = FALSE)
  }
  if (!inherits(metric, "distance_metric")) {
    stop("'metric' must be a distance_metric object (e.g. wasserstein_metric(), kl_metric(), ovl_metric()).",
         call. = FALSE)
  }
  groups      <- results$groups
  group_names <- names(groups)
  num_groups  <- length(group_names)

  required_group_fields <- c("muk", "kernel_key", "scale")
  missing_fields <- vapply(groups, function(g) !all(required_group_fields %in% names(g)), logical(1))
  if (any(missing_fields)) {
    stop("Each group in results$groups must contain 'muk', 'kernel_key' and 'scale'; ",
         "missing in group(s): ", paste(group_names[missing_fields], collapse = ", "), ".", call. = FALSE)
  }

  if (num_groups >= 2) {
    d <- length(groups[[1]]$muk)
    if (num_groups > max_groups_warn || d > max_dim_warn) {
      warning(sprintf(
        paste0("compute_group_diff: comparing %d groups with ~%d positions requires up to %d ",
               "matrix operations of size %dx%d (cost is O(G^2 * d^3)); this may be slow."),
        num_groups, d, choose(num_groups, 2), d, d
      ), call. = FALSE)
    }
  }

  diff_matrix <- matrix(0, num_groups, num_groups)
  rownames(diff_matrix) <- colnames(diff_matrix) <- group_names
  if (num_groups == 0) return(diff_matrix)

  for (i in seq_len(num_groups)) {
    g <- groups[[i]]
    ids <- names(g$muk)
    Sigma <- get_sigmak(g, results$kernels)[ids, ids, drop = FALSE]
    diff_matrix[i, i] <- evaluate_metric(metric, g$muk[ids], g$muk[ids], Sigma, Sigma)
  }
  if (num_groups < 2) return(diff_matrix)

  symmetric <- is_symmetric_metric(metric)
  for (i in seq_len(num_groups - 1)) {
    for (j in (i + 1):num_groups) {
      group1 <- groups[[i]]
      group2 <- groups[[j]]
      ids1 <- names(group1$muk)
      ids2 <- names(group2$muk)
      if (!setequal(ids1, ids2)) {
        show <- function(ids) paste(utils::head(.position_labels(results, ids), 5), collapse = "; ")
        stop("Groups '", group_names[i], "' and '", group_names[j], "' do not share the same positions: ",
             "only in '", group_names[i], "': [", show(setdiff(ids1, ids2)), "]; ",
             "only in '", group_names[j], "': [", show(setdiff(ids2, ids1)), "].", call. = FALSE)
      }
      mu1    <- group1$muk[ids1]
      mu2    <- group2$muk[ids1]
      Sigma1 <- get_sigmak(group1, results$kernels)[ids1, ids1, drop = FALSE]
      Sigma2 <- get_sigmak(group2, results$kernels)[ids1, ids1, drop = FALSE]

      val_ij <- evaluate_metric(metric, mu1, mu2, Sigma1, Sigma2)
      diff_matrix[i, j] <- val_ij
      diff_matrix[j, i] <- if (symmetric) val_ij else evaluate_metric(metric, mu2, mu1, Sigma2, Sigma1)
    }
  }
  diff_matrix
}

## ===========================================================================
## group_diff(): convenience wrapper -- sensible default metric, nicer print.
## ===========================================================================

#' @noRd
#'
#' @details Builds a human-readable call-like label for a \code{distance_metric}
#' object from its class name and fields, e.g. \code{ovl_metric()},
#' \code{per_feature_metric(wasserstein_metric(), power = 0.5)},
#' \code{kl_metric(direction = 1to2)}. Generic (works for any current or
#' future metric via introspection) rather than hardcoded per class: a
#' \code{base} field (decorators) is recursed into first, then every other
#' field is rendered as \code{name = value}.
.metric_label <- function(metric) {
  ctor <- class(metric)[1]
  args <- character(0)
  if (!is.null(metric$base)) {
    args <- c(args, .metric_label(metric$base))
  }
  other <- metric[setdiff(names(metric), "base")]
  if (length(other) > 0) {
    args <- c(args, paste0(names(other), " = ", vapply(other, function(v) paste(format(v), collapse = ", "), character(1))))
  }
  paste0(ctor, "(", paste(args, collapse = ", "), ")")
}

#' @title Compare the Groups of a Posterior, with a Sensible Default Metric
#'
#' @description
#' A convenience wrapper around \code{\link{compute_group_diff}}. By default the
#' metric is \code{\link{normalised_metric}(\link{wasserstein_metric}(), power = 0.5)}:
#' a per-position-normalised distance that keeps growing informatively with the
#' number of positions instead of collapsing toward a degenerate value (see the
#' "Choice of metric" article). Supply \code{metric} to use another one; the
#' result then equals \code{\link{compute_group_diff}}.
#'
#' The returned matrix carries the metric used (as a label) and prints it above
#' the matrix, so the default is never silently invisible.
#'
#' @param results The object returned by \code{\link{posterior_mean}}.
#' @param metric A \code{distance_metric} object, or \code{NULL} (default) for the
#'   normalised Wasserstein distance.
#' @param ... Forwarded to \code{\link{compute_group_diff}} (e.g.
#'   \code{max_groups_warn}, \code{max_dim_warn}).
#'
#' @return With a \code{Feature} column in the data, a list named by Feature of the matrices
#'   described next, with the metric label and \code{$log} (see
#'   \code{\link{print.bayesomics_diff_set}}). Otherwise, a \code{group_diff_result} object: the same matrix
#'   \code{\link{compute_group_diff}} returns (still usable as a plain
#'   matrix, e.g. \code{result["g1", "g2"]}), with an extra
#'   \code{"metric_label"} attribute and its own \code{print} method.
#' @export
#'
#' @examples
#' data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5, diff_group = 5)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
#' posterior <- posterior_mean(data, kern)
#' group_diff(posterior)                    # normalised Wasserstein distance
#' group_diff(posterior, kl_metric())       # explicit metric
group_diff <- function(results, metric = NULL, ...) {
  if (inherits(results, "bayesomics_posterior_set")) {
    if (is.null(metric)) {
      metric <- normalised_metric(wasserstein_metric(), power = 0.5)
    } else if (!inherits(metric, "distance_metric")) {
      stop("'metric' must be NULL or a distance_metric object (e.g. wasserstein_metric(), kl_metric(), ovl_metric()).",
           call. = FALSE)
    }
    return(compare_posterior_set(results, function(p) compute_group_diff(p, metric, ...), .metric_label(metric)))
  }
  if (!is.list(results) || !all(c("kernels", "groups") %in% names(results)) || length(results$groups) == 0) {
    stop("'results' must be the object returned by posterior_mean().", call. = FALSE)
  }
  if (is.null(metric)) {
    metric <- normalised_metric(wasserstein_metric(), power = 0.5)
  } else if (!inherits(metric, "distance_metric")) {
    stop("'metric' must be NULL or a distance_metric object (e.g. wasserstein_metric(), kl_metric(), ovl_metric()).",
         call. = FALSE)
  }
  mat <- compute_group_diff(results, metric, ...)
  attr(mat, "metric_label") <- .metric_label(metric)
  class(mat) <- c("group_diff_result", class(mat))
  mat
}

#' @title Print a Group-Difference Result
#' @description Prints the metric that was used (see \code{\link{group_diff}}),
#'   then the underlying matrix.
#' @param x A \code{group_diff_result} object, from \code{\link{group_diff}}.
#' @param ... Unused, included for S3 consistency.
#' @return \code{x}, invisibly.
#' @export
print.group_diff_result <- function(x, ...) {
  cat("Metric:", attr(x, "metric_label"), "\n\n")
  plain <- x
  attr(plain, "metric_label") <- NULL
  class(plain) <- setdiff(class(plain), "group_diff_result")
  print(plain, ...)
  invisible(x)
}
