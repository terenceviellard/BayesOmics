# -- compute_group_diff: input validation --------------------------------------

test_that("compute_group_diff errors when top-level structure is wrong", {
  expect_error(compute_group_diff(list(foo = 1), mahalanobis_metric()), "posterior_mean")
})

test_that("compute_group_diff errors when a group is missing required elements", {
  bad <- list(
    kernels = list(),
    groups  = list(
      g1 = list(muk = c(0), kernel_key = "k", scale = 1),
      g2 = list(muk = c(0))
    )
  )
  expect_error(compute_group_diff(bad, mahalanobis_metric()), "muk.*kernel_key|kernel_key.*muk")
})

test_that("compute_group_diff errors when 'metric' is not a distance_metric", {
  res <- make_simple_results(n_groups = 2, n_ids = 1)
  expect_error(compute_group_diff(res, "not a metric"), "distance_metric")
})

# -- compute_group_diff: return structure --------------------------------------

test_that("compute_group_diff returns a square matrix with group dimnames", {
  res <- make_simple_results(n_groups = 3, n_ids = 2)
  mat <- compute_group_diff(res, mahalanobis_metric())
  expect_true(is.matrix(mat))
  expect_equal(dim(mat), c(3, 3))
  expect_equal(rownames(mat), names(res$groups))
  expect_equal(colnames(mat), names(res$groups))
})

test_that("compute_group_diff with a single group returns a 1x1 matrix", {
  res <- make_simple_results(n_groups = 1, n_ids = 2)
  mat <- compute_group_diff(res, mahalanobis_metric())
  expect_equal(dim(mat), c(1, 1))
  expect_equal(mat[1, 1], 0)
})

test_that("distance-like metrics have a diagonal near 0 (self-distance)", {
  res <- make_simple_results(n_groups = 3, n_ids = 2)
  for (m in list(mahalanobis_metric(), kl_metric(), jeffreys_metric(),
                 bhattacharyya_metric(), hellinger_metric(), wasserstein_metric())) {
    mat <- compute_group_diff(res, m)
    expect_true(all(abs(diag(mat)) < 1e-3), info = paste(class(m)[1], "diagonal not near 0"))
  }
})

# -- mahalanobis_metric: hand-verified values ----------------------------------

test_that("mahalanobis_metric matches hand-computed 1D value", {
  res <- make_custom_results(list(
    g1 = list(muk = c(ID_1 = 0), sigma = matrix(1, 1, 1)),
    g2 = list(muk = c(ID_1 = 2), sigma = matrix(1, 1, 1))
  ))
  mat <- compute_group_diff(res, mahalanobis_metric())
  expect_equal(mat["g1", "g2"], 2, tolerance = 1e-5)
})

test_that("mahalanobis_metric happens to be symmetric when Sigma1 == Sigma2", {
  # Coincidence of this specific case (both groups share the same
  # covariance), not a general property -- see the next test for the
  # general (asymmetric) case.
  res <- make_custom_results(list(
    g1 = list(muk = c(ID_1 = 1, ID_2 = -2), sigma = diag(c(2, 3))),
    g2 = list(muk = c(ID_1 = -1, ID_2 = 1), sigma = diag(c(2, 3)))
  ))
  mat <- compute_group_diff(res, mahalanobis_metric())
  expect_equal(mat["g1", "g2"], mat["g2", "g1"])
})

test_that("mahalanobis_metric is NOT symmetric when Sigma1 != Sigma2, and is_symmetric_metric() reflects that", {
  # Regression test for the bug found by dev/multi_agent_audit: the metric
  # is evaluated under Sigma1^-1 specifically (D = sqrt(delta' Sigma1^-1
  # delta)), so swapping the two groups uses Sigma2^-1 instead and
  # generally gives a different value. Without
  # is_symmetric_metric.mahalanobis_metric() -> FALSE, compute_group_diff()
  # used to silently mirror the [g1,g2] value into [g2,g1] instead of
  # computing the true, distinct [g2,g1] value.
  expect_false(is_symmetric_metric(mahalanobis_metric()))
  res <- make_custom_results(list(
    g1 = list(muk = c(ID_1 = 0), sigma = matrix(1, 1, 1)),
    g2 = list(muk = c(ID_1 = 2), sigma = matrix(4, 1, 1))
  ))
  mat <- compute_group_diff(res, mahalanobis_metric())
  # D_12 = sqrt((0-2)^2 / 1) = 2 (under Sigma1 = 1); D_21 = sqrt((2-0)^2 / 4) = 1 (under Sigma2 = 4).
  expect_equal(mat["g1", "g2"], 2, tolerance = 1e-5)
  expect_equal(mat["g2", "g1"], 1, tolerance = 1e-5)
})

# -- kl_metric: hand-verified, asymmetric ---------------------------------------

test_that("kl_metric matches hand-computed 1D values in both directions", {
  res <- make_custom_results(list(
    g1 = list(muk = c(ID_1 = 0), sigma = matrix(1, 1, 1)),
    g2 = list(muk = c(ID_1 = 2), sigma = matrix(4, 1, 1))
  ))
  mat12 <- compute_group_diff(res, kl_metric("1to2"))
  mat21 <- compute_group_diff(res, kl_metric("2to1"))
  expect_equal(mat12["g1", "g2"], 0.8181472, tolerance = 1e-5)
  expect_equal(mat21["g1", "g2"], 2.806853, tolerance = 1e-5)
})

test_that("kl_metric is not symmetric and is_symmetric_metric() reflects that", {
  expect_false(is_symmetric_metric(kl_metric()))
  res <- make_custom_results(list(
    g1 = list(muk = c(ID_1 = 0), sigma = matrix(1, 1, 1)),
    g2 = list(muk = c(ID_1 = 2), sigma = matrix(4, 1, 1))
  ))
  mat <- compute_group_diff(res, kl_metric("1to2"))
  expect_false(isTRUE(all.equal(mat["g1", "g2"], mat["g2", "g1"])))
})

test_that("kl_metric() only accepts its documented directions", {
  expect_error(kl_metric("bogus"))
})

# -- jeffreys_metric: sum of both KL directions --------------------------------

test_that("jeffreys_metric equals KL(1to2) + KL(2to1)", {
  res <- make_custom_results(list(
    g1 = list(muk = c(ID_1 = 0), sigma = matrix(1, 1, 1)),
    g2 = list(muk = c(ID_1 = 2), sigma = matrix(4, 1, 1))
  ))
  jef  <- compute_group_diff(res, jeffreys_metric())["g1", "g2"]
  kl12 <- compute_group_diff(res, kl_metric("1to2"))["g1", "g2"]
  kl21 <- compute_group_diff(res, kl_metric("2to1"))["g1", "g2"]
  expect_equal(jef, kl12 + kl21, tolerance = 1e-8)
  expect_equal(jef, 3.625, tolerance = 1e-5)
})

test_that("jeffreys_metric is symmetric", {
  expect_true(is_symmetric_metric(jeffreys_metric()))
})

# -- bhattacharyya_metric / hellinger_metric: hand-verified, bounded -----------

test_that("bhattacharyya_metric and hellinger_metric match hand-computed 1D values", {
  res <- make_custom_results(list(
    g1 = list(muk = c(ID_1 = 0), sigma = matrix(1, 1, 1)),
    g2 = list(muk = c(ID_1 = 2), sigma = matrix(4, 1, 1))
  ))
  db <- compute_group_diff(res, bhattacharyya_metric())["g1", "g2"]
  h  <- compute_group_diff(res, hellinger_metric())["g1", "g2"]
  expect_equal(db, 0.3115718, tolerance = 1e-5)
  expect_equal(h, 0.5174021, tolerance = 1e-5)
  expect_equal(h, sqrt(1 - exp(-db)), tolerance = 1e-8)
})

test_that("hellinger_metric stays in [0, 1] for well-separated groups", {
  res <- make_custom_results(list(
    g1 = list(muk = c(ID_1 = -100), sigma = matrix(0.01, 1, 1)),
    g2 = list(muk = c(ID_1 =  100), sigma = matrix(0.01, 1, 1))
  ))
  h <- compute_group_diff(res, hellinger_metric())["g1", "g2"]
  expect_true(h >= 0 && h <= 1)
})

# -- wasserstein_metric: shortcut path and general path agree ------------------

test_that("wasserstein_metric general-path (different kernel_key) matches hand-computed value", {
  res <- make_custom_results(list(
    g1 = list(muk = c(ID_1 = 0), sigma = matrix(1, 1, 1)),
    g2 = list(muk = c(ID_1 = 2), sigma = matrix(4, 1, 1))
  ))
  w2 <- compute_group_diff(res, wasserstein_metric())["g1", "g2"]
  expect_equal(w2, 2.236068, tolerance = 1e-6)
})

test_that("wasserstein_metric shortcut path (shared kernel_key, different scale) matches the general-path value", {
  res <- make_custom_results(list(
    g1 = list(muk = c(ID_1 = 0), sigma = matrix(4, 1, 1), scale = 1),
    g2 = list(muk = c(ID_1 = 2), sigma = matrix(4, 1, 1), scale = 4)
  ))
  w2 <- compute_group_diff(res, wasserstein_metric())["g1", "g2"]
  expect_equal(w2, 2.236068, tolerance = 1e-6)
})

test_that("wasserstein_metric is symmetric", {
  expect_true(is_symmetric_metric(wasserstein_metric()))
})

# -- marginal_metric: exact averaging identity ---------------------------------

test_that("marginal_metric equals the mean of the base metric evaluated per shared ID", {
  res <- make_custom_results(list(
    g1 = list(muk = c(ID_1 = 0, ID_2 = 0), sigma = diag(c(1, 4))),
    g2 = list(muk = c(ID_1 = 1, ID_2 = 3), sigma = diag(c(1, 4)))
  ))
  marg <- compute_group_diff(res, marginal_metric(mahalanobis_metric()))["g1", "g2"]

  d1 <- evaluate_metric(mahalanobis_metric(), c(ID_1 = 0), c(ID_1 = 1), matrix(1, 1, 1), matrix(1, 1, 1))
  d2 <- evaluate_metric(mahalanobis_metric(), c(ID_2 = 0), c(ID_2 = 3), matrix(4, 1, 1), matrix(4, 1, 1))
  expect_equal(marg, mean(c(d1, d2)), tolerance = 1e-10)
})

# -- significant_fraction_metric: exact proportion -----------------------------

test_that("significant_fraction_metric returns the exact proportion of IDs exceeding the threshold", {
  # z-scores: (0-1)/sqrt(1+1) = -0.707 (below threshold), (0-5)/sqrt(1+1) = -3.54 (above)
  res <- make_custom_results(list(
    g1 = list(muk = c(ID_1 = 0, ID_2 = 0), sigma = diag(c(1, 1))),
    g2 = list(muk = c(ID_1 = 1, ID_2 = 5), sigma = diag(c(1, 1)))
  ))
  frac <- compute_group_diff(res, significant_fraction_metric(threshold = 1.96))["g1", "g2"]
  expect_equal(frac, 0.5, tolerance = 1e-10)
})

test_that("significant_fraction_metric stays in [0, 1]", {
  res <- make_simple_results(n_groups = 2, n_ids = 5)
  frac <- compute_group_diff(res, significant_fraction_metric())["g1", "g2"]
  expect_true(frac >= 0 && frac <= 1)
})
# -- ovl_metric: exact, single position only --------------------------------------

ovl_1d <- function(m1, s1sq, m2, s2sq) {
  res <- make_custom_results(list(
    g1 = list(muk = c(p = m1), sigma = matrix(s1sq, 1, 1)),
    g2 = list(muk = c(p = m2), sigma = matrix(s2sq, 1, 1))
  ))
  compute_group_diff(res, ovl_metric())["g1", "g2"]
}

test_that("ovl_metric diagonal is 1 and the matrix is symmetric with a single position", {
  res <- make_simple_results(n_groups = 3, n_ids = 1)
  mat <- compute_group_diff(res, ovl_metric())
  expect_equal(unname(diag(mat)), rep(1, 3))
  expect_equal(mat, t(mat))
})

test_that("ovl_metric with equal variances is 2 * Phi(-|delta| / (2 sigma))", {
  expect_equal(ovl_1d(0, 4, 3, 4), 2 * pnorm(-3 / (2 * 2)))
  expect_equal(ovl_1d(1, 1, 1, 1), 1)
})

test_that("ovl_metric with unequal variances matches numerical integration", {
  cases <- list(c(0, 1, 0, 2), c(0, 1, 1, 4), c(2, 0.5, -1, 3), c(0, 4, 0.5, 0.25), c(0, 1, 6, 9))
  for (p in cases) {
    truth <- integrate(function(x) pmin(dnorm(x, p[1], sqrt(p[2])), dnorm(x, p[3], sqrt(p[4]))), -60, 60,
                       subdivisions = 2000, rel.tol = 1e-10)$value
    expect_equal(ovl_1d(p[1], p[2], p[3], p[4]), truth, tolerance = 1e-6, info = paste(p, collapse = ","))
  }
})

test_that("ovl_metric is symmetric, in [0, 1], and decreases as the means separate", {
  expect_equal(ovl_1d(0, 1, 2, 3), ovl_1d(2, 3, 0, 1))
  v <- vapply(c(0, 1, 2, 4, 8), function(d) ovl_1d(0, 1, d, 2), numeric(1))
  expect_true(all(v >= 0 & v <= 1))
  expect_true(all(diff(v) < 0))
})

test_that("ovl_metric stays continuous as the variances become equal (no instability near c = 1)", {
  expect_equal(ovl_1d(0, 1, 1, 1 + 1e-9), ovl_1d(0, 1, 1, 1), tolerance = 1e-6)
  expect_equal(ovl_1d(0, 1, 1, 1 + 1e-4), ovl_1d(0, 1, 1, 1), tolerance = 1e-3)
})

test_that("ovl_metric refuses several positions and points to the alternatives", {
  res <- make_simple_results(n_groups = 2, n_ids = 3)
  expect_error(compute_group_diff(res, ovl_metric()), "single position.*marginal_metric")
  expect_error(compute_group_diff(res, tvd_metric()), "single position")
})

test_that("tvd_metric is one minus the overlap", {
  res <- make_simple_results(n_groups = 2, n_ids = 1)
  expect_equal(compute_group_diff(res, tvd_metric())["g1", "g2"], 1 - compute_group_diff(res, ovl_metric())["g1", "g2"])
})

test_that("marginal_metric(ovl_metric()) averages the per-position overlaps, and works with several positions", {
  res <- make_custom_results(list(
    g1 = list(muk = c(a = 0, b = 0), sigma = diag(c(1, 4))),
    g2 = list(muk = c(a = 1, b = 3), sigma = diag(c(2, 4)))
  ))
  marg <- compute_group_diff(res, marginal_metric(ovl_metric()))["g1", "g2"]
  expect_equal(marg, mean(c(ovl_1d(0, 1, 1, 2), ovl_1d(0, 4, 3, 4))), tolerance = 1e-10)
})

test_that("marginal_metric(ovl_metric()) works for groups with different kernels (pooled = FALSE)", {
  set.seed(8)
  cpg <- data.frame(Group = rep(c("A", "B"), each = 6), Sample = rep(1:6, 2),
                    Output = c(rnorm(6, 0, 1), rnorm(6, 3, 4)))
  post <- suppressWarnings(posterior_mean(cpg, pooled = FALSE))
  val <- compute_group_diff(post, ovl_metric())["A", "B"]
  expect_true(val >= 0 && val <= 1)
})

test_that("marginal_metric forwards is_symmetric_metric to its base", {
  expect_true(is_symmetric_metric(marginal_metric(ovl_metric())))
  expect_false(is_symmetric_metric(marginal_metric(kl_metric())))
})

test_that("marginal overlap resists the collapse of the joint metrics as positions increase", {
  set.seed(42)
  data <- simu_db(nb_position = 10, nb_group = 2, nb_sample = 5, diff_group = 3)
  posterior <- posterior_mean(data, keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1))[[1]]
  marginal <- compute_group_diff(posterior, marginal_metric(ovl_metric()))["1", "2"]
  expect_true(marginal > 0 && marginal <= 1)
})

# -- normalised_metric: exact division identity -------------------------------------

test_that("normalised_metric divides the base metric's value by d^power exactly", {
  res <- make_simple_results(n_groups = 2, n_ids = 4)
  base_mat <- compute_group_diff(res, mahalanobis_metric())
  norm_mat <- compute_group_diff(res, normalised_metric(mahalanobis_metric(), power = 0.5))
  expect_equal(norm_mat["g1", "g2"], base_mat["g1", "g2"] / 4^0.5, tolerance = 1e-10)
})

test_that("normalised_metric forwards is_symmetric_metric to its base and rejects a non-metric", {
  expect_false(is_symmetric_metric(normalised_metric(kl_metric(), power = 1)))
  expect_true(is_symmetric_metric(normalised_metric(wasserstein_metric(), power = 1)))
  expect_error(normalised_metric("not a metric", power = 1), "distance_metric")
  expect_false(exists("per_feature_metric"))
  expect_false(exists("requires_shared_kernel"))
  expect_false(exists("calculate_group_overlaps"))
})

# -- wasserstein: shortcut (proportional covariances) equals the general formula ---------

test_that("wasserstein shortcut for proportional covariances equals the general formula", {
  S1 <- matrix(c(2, 0.5, 0.5, 1), 2); S2 <- 3 * S1
  mu1 <- c(a = 0, b = 1); mu2 <- c(a = 1, b = -1)
  short <- evaluate_metric(wasserstein_metric(), mu1, mu2, S1, S2)
  r1 <- BayesOmics:::.matrix_sqrt_sym(S1)
  general <- sqrt(sum((mu1 - mu2)^2) + sum(diag(S1 + S2 - 2 * BayesOmics:::.matrix_sqrt_sym(r1 %*% S2 %*% r1))))
  expect_equal(short, general, tolerance = 1e-8)
  expect_true(is.na(BayesOmics:::.proportional_ratio(S1, diag(2))))
  expect_equal(BayesOmics:::.proportional_ratio(S1, S2), 3)
})

# -- group_diff(): default metric and print ------------------------------------------------

test_that("group_diff() uses the normalised Wasserstein distance by default, whatever the number of positions", {
  for (n_ids in c(1, 4, 8)) {
    res <- make_simple_results(n_groups = 2, n_ids = n_ids)
    nm <- normalised_metric(wasserstein_metric(), power = 0.5)
    mat <- group_diff(res)
    expect_equal(attr(mat, "metric_label"), BayesOmics:::.metric_label(nm))
    expect_equal(unclass(mat), compute_group_diff(res, nm), ignore_attr = TRUE)
  }
})

test_that("group_diff() has no id_threshold argument any more", {
  expect_false("id_threshold" %in% names(formals(group_diff)))
})

test_that("group_diff() with an explicit metric behaves like compute_group_diff()", {
  res <- make_simple_results(n_groups = 2, n_ids = 8)
  mat <- group_diff(res, metric = mahalanobis_metric())
  expect_equal(attr(mat, "metric_label"), BayesOmics:::.metric_label(mahalanobis_metric()))
  expect_equal(unclass(mat), compute_group_diff(res, mahalanobis_metric()), ignore_attr = TRUE)
})

test_that("group_diff() result stays usable as a plain matrix (indexing, dim)", {
  mat <- group_diff(make_simple_results(n_groups = 3, n_ids = 4))
  expect_true(inherits(mat, "matrix"))
  expect_equal(dim(mat), c(3, 3))
  expect_true(is.numeric(mat["g1", "g2"]))
})

test_that("group_diff() errors on malformed 'results' or a non-distance_metric 'metric'", {
  expect_error(group_diff(list(foo = 1)), "posterior_mean")
  res <- make_simple_results(n_groups = 2, n_ids = 4)
  expect_error(group_diff(res, metric = "not a metric"), "distance_metric")
})

test_that("print.group_diff_result() shows the metric label and the matrix, without leaking the attribute", {
  out <- capture.output(print(group_diff(make_simple_results(n_groups = 2, n_ids = 4))))
  expect_true(any(grepl("^Metric: normalised_metric", out)))
  expect_false(any(grepl("metric_label", out)))
})

# -- positions: alignment by name, readable errors ---------------------------------------------

test_that("positions are aligned by name: reordering a group's positions does not change the value", {
  r1 <- make_custom_results(list(
    A = list(muk = c(a = 0, b = 5), sigma = diag(c(1, 2))),
    B = list(muk = c(a = 1, b = 3), sigma = diag(c(1, 2)))
  ))
  r2 <- make_custom_results(list(
    A = list(muk = c(a = 0, b = 5), sigma = diag(c(1, 2))),
    B = list(muk = c(b = 3, a = 1), sigma = diag(c(2, 1)))
  ))
  expect_equal(compute_group_diff(r1, mahalanobis_metric())["A", "B"], compute_group_diff(r2, mahalanobis_metric())["A", "B"])
})

test_that("mismatched positions raise an error naming them with their readable labels", {
  post <- make_new_post_missing_position()
  expect_error(compute_group_diff(post, mahalanobis_metric()), "do not share the same positions.*Input=9")
})

test_that("mismatched position names (same count, different names) raise a clear error", {
  res <- make_custom_results(list(
    A = list(muk = c(ID_1 = 0, ID_2 = 5), sigma = diag(2)),
    B = list(muk = c(ID_3 = 0, ID_4 = 5), sigma = diag(2))
  ))
  expect_error(compute_group_diff(res, mahalanobis_metric()), "do not share the same positions")
})

test_that("compute_group_diff does not crash with near-singular Sigma", {
  res <- make_custom_results(list(
    g1 = list(muk = c(ID_1 = 0), sigma = matrix(1e-8, 1, 1)),
    g2 = list(muk = c(ID_1 = 0), sigma = matrix(1e-8, 1, 1))
  ))
  for (m in list(mahalanobis_metric(), kl_metric(), bhattacharyya_metric(), wasserstein_metric())) {
    expect_no_error(mat <- compute_group_diff(res, m))
    expect_true(is.finite(mat["g1", "g2"]), info = class(m)[1])
  }
})

test_that("compute_group_diff is deterministic (no randomness) for analytic metrics", {
  res <- make_simple_results(n_groups = 3, n_ids = 2)
  mat1 <- compute_group_diff(res, wasserstein_metric())
  mat2 <- compute_group_diff(res, wasserstein_metric())
  expect_equal(mat1, mat2)
})

test_that("compute_group_diff warns when the number of groups exceeds max_groups_warn", {
  res <- make_simple_results(n_groups = 5, n_ids = 1)
  expect_warning(compute_group_diff(res, mahalanobis_metric(), max_groups_warn = 4), "O\\(G\\^2")
})
