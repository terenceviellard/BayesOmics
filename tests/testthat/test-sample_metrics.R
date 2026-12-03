# -- compute_group_diff_samples: input validation ------------------------------

test_that("compute_group_diff_samples errors when draws lacks required columns", {
  expect_error(compute_group_diff_samples(data.frame(x = 1:10), energy_metric()), "following columns are missing")
})

test_that("compute_group_diff_samples errors when 'metric' is not a sample_metric", {
  expect_error(compute_group_diff_samples(make_draws(), mahalanobis_metric()), "sample_metric")
})

test_that("compute_group_diff_samples errors when two groups don't share the same positions", {
  dr <- rbind(draws_from_matrix("G1", matrix(1:8, nrow = 4)), draws_from_matrix("G2", matrix(1:8, nrow = 4)))
  dr$Input[dr$Group == "G2" & dr$Input == 2] <- 3
  expect_error(compute_group_diff_samples(dr, energy_metric()), "do not share the same positions")
})

# -- compute_group_diff_samples: return structure -------------------------------

test_that("compute_group_diff_samples returns a square, symmetric matrix with group dimnames", {
  mat <- compute_group_diff_samples(make_draws(c("G1", "G2", "G3")), energy_metric())
  expect_true(is.matrix(mat))
  expect_equal(dim(mat), c(3, 3))
  expect_equal(rownames(mat), c("G1", "G2", "G3"))
  expect_equal(mat, t(mat))
})

test_that("compute_group_diff_samples with a single group returns a 1x1 zero matrix", {
  mat <- compute_group_diff_samples(make_draws("G1", n_pos = 1, n = 50), energy_metric())
  expect_equal(dim(mat), c(1, 1))
  expect_equal(mat[1, 1], 0)
})

test_that("compute_group_diff_samples fixes the diagonal at exactly 0 for all sample_metrics", {
  dr <- make_draws(n = 80)
  for (m in list(energy_metric(), mmd_metric(), sliced_wasserstein_metric(n_projections = 10))) {
    expect_equal(unname(diag(compute_group_diff_samples(dr, m))), c(0, 0), info = class(m)[1])
  }
})

# -- energy_metric / mmd_metric: separated groups score higher than close ones --

test_that("energy_metric is larger for well-separated groups than for nearly identical ones", {
  close <- compute_group_diff_samples(make_draws(n_pos = 1, n = 300, means = c(0, 0.1)), energy_metric())["G1", "G2"]
  far   <- compute_group_diff_samples(make_draws(n_pos = 1, n = 300, means = c(0, 50)), energy_metric())["G1", "G2"]
  expect_gt(far, close)
})

test_that("energy_metric is near 0 for two samples drawn from the same distribution", {
  e <- compute_group_diff_samples(make_draws(n_pos = 1, n = 500, means = c(0, 0), seed = 7), energy_metric())["G1", "G2"]
  expect_true(abs(e) < 0.5)
})

test_that("mmd_metric is larger for well-separated groups than for identical-distribution groups", {
  same <- compute_group_diff_samples(make_draws(n_pos = 1, n = 300, means = c(0, 0), seed = 3), mmd_metric())["G1", "G2"]
  far  <- compute_group_diff_samples(make_draws(n_pos = 1, n = 300, means = c(0, 20), seed = 3), mmd_metric())["G1", "G2"]
  expect_gt(far, same)
})

test_that("mmd_metric accepts an explicit bandwidth", {
  mat <- compute_group_diff_samples(make_draws(n_pos = 1), mmd_metric(bandwidth = 2))
  expect_true(is.finite(mat["G1", "G2"]))
})

# -- sliced_wasserstein_metric ---------------------------------------------------

test_that("sliced_wasserstein_metric is larger for well-separated groups than for close ones", {
  m <- sliced_wasserstein_metric(n_projections = 30)
  set.seed(99); close <- compute_group_diff_samples(make_draws(n_pos = 1, n = 300, means = c(0, 0.1)), m)["G1", "G2"]
  set.seed(99); far   <- compute_group_diff_samples(make_draws(n_pos = 1, n = 300, means = c(0, 20)), m)["G1", "G2"]
  expect_gt(far, close)
})

test_that("sliced_wasserstein_metric is reproducible given the same random seed", {
  dr <- make_draws(n = 100)
  m <- sliced_wasserstein_metric(n_projections = 10)
  set.seed(123); a <- compute_group_diff_samples(dr, m)
  set.seed(123); b <- compute_group_diff_samples(dr, m)
  expect_equal(a, b)
})

test_that("sliced_wasserstein_metric with a single position matches the direct 1D Wasserstein distance", {
  set.seed(5)
  n <- 200
  x <- stats::rnorm(n, mean = 0); y <- stats::rnorm(n, mean = 3)
  dr <- rbind(draws_from_matrix("G1", matrix(x)), draws_from_matrix("G2", matrix(y)))
  sw <- compute_group_diff_samples(dr, sliced_wasserstein_metric(n_projections = 5))["G1", "G2"]
  qx <- stats::quantile(x, probs = seq(0, 1, length.out = n + 1), type = 7, names = FALSE)
  qy <- stats::quantile(y, probs = seq(0, 1, length.out = n + 1), type = 7, names = FALSE)
  expect_equal(sw, mean(abs(qx - qy)), tolerance = 1e-8)
})
