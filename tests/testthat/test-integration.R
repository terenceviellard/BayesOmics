# Full pipeline: simu_db -> fit_kernel -> posterior_mean -> sample_posterior
#               -> group_diff / compute_multi_diff

kern_i <- function() make_kernel() + keRnel::white_noise_kernel(noise = 0.5)

test_that("full pipeline runs without error and gives draws in the Iter/Draw format", {
  set.seed(1)
  data <- simu_db(nb_position = 5, nb_group = 2, nb_sample = 3)
  fit  <- fit_kernel(data, kern_i())
  res  <- posterior_mean(data, fit)
  long <- sample_posterior(res, 200)
  expect_s3_class(long, "data.frame")
  expect_named(long, c("Feature", "Group", "Input", "Iter", "Draw"))
  expect_equal(nrow(long), 200 * 5 * 2)
})

test_that("group_diff and compute_multi_diff work on the pipeline's output", {
  set.seed(3)
  res <- make_posteriors(nb_id = 5, nb_group = 3)
  gd  <- group_diff(res)
  expect_equal(dim(gd), c(3, 3))
  expect_equal(unname(diag(gd)), c(0, 0, 0))
  expect_equal(unclass(gd), t(unclass(gd)), ignore_attr = TRUE)
  md <- compute_multi_diff(sample_posterior(res, 100))
  expect_equal(nrow(md$Diff_proba), 3 * 6)
})

test_that("pipeline is reproducible end-to-end with set.seed", {
  run_pipeline <- function(seed) {
    set.seed(seed)
    data <- simu_db(nb_position = 5, nb_group = 2, nb_sample = 4)
    res  <- posterior_mean(data, kern_i())
    sample_posterior(res, 100)
  }
  expect_equal(run_pipeline(7), run_pipeline(7))
})

test_that("pipeline handles nb_sample > 1 correctly in posterior", {
  set.seed(10)
  data <- simu_db(nb_position = 6, nb_group = 2, nb_sample = 5)
  res  <- posterior_mean(data, kern_i())
  long <- sample_posterior(res, 100)
  expect_equal(length(unique(long$Input)), 6)
})

test_that("the fitted kernel has a lower negative log-likelihood than the starting one", {
  set.seed(42)
  data <- simu_db_kernel(nb_position = 10, nb_group = 2, nb_sample = 8, kernel = make_kernel(c(2, 3)))
  k0  <- make_kernel(c(0.1, 0.1)) + keRnel::white_noise_kernel(noise = 0.1)
  fit <- fit_kernel(data, k0)
  ld  <- build_likelihood_data(prepare_data(data))
  expect_lt(neg_loglik(keRnel::get_free_params(fit), fit, ld), neg_loglik(keRnel::get_free_params(k0), k0, ld))
})

test_that("group_diff works end-to-end on simu_db_kernel() output (shared kernel across groups)", {
  set.seed(5)
  kern <- make_kernel()
  data <- simu_db_kernel(nb_position = 5, nb_group = 3, nb_sample = 4, kernel = kern)
  res  <- posterior_mean(data, kern + keRnel::white_noise_kernel(noise = 0.5))
  expect_length(res$kernels, 1)
  mat <- group_diff(res)
  expect_equal(dim(mat), c(3, 3))
})

test_that("a univariate analysis goes all the way to an overlap and to draws", {
  set.seed(6)
  cpg <- data.frame(Group = rep(c("A", "B"), each = 8), Sample = rep(1:8, 2), Output = c(rnorm(8), rnorm(8, 2)))
  post <- suppressWarnings(posterior_mean(cpg))
  ovl <- compute_group_diff(post, ovl_metric())
  expect_true(ovl["A", "B"] > 0 && ovl["A", "B"] < 1)
  expect_equal(unname(diag(ovl)), c(1, 1))
  expect_named(sample_posterior(post, 50), c("Group", "Iter", "Draw"))
})

test_that("plot_distrib dispatches to a pairwise grid for more than two groups", {
  skip("etape 5: graphiques")
})
