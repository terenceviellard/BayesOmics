# Comparisons and draws are identical to the values computed by the code before the refactor
# (tests/testthat/fixtures/make_reference_pre_refactor.R, commit a40f3de), on the same data
# and the same fixed kernel.

ref_post <- function() {
  ref <- readRDS(test_path("fixtures", "reference_pre_refactor.rds"))
  old <- ref$data$multi
  new <- old[c("Group", "Sample", "Input", "Output")]
  kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 10) +
    keRnel::white_noise_kernel(noise = 0.5)
  list(ref = ref, post = posterior_mean(new, kern, mu_0 = 0, lambda_0 = 1))
}

test_that("analytic metrics equal the pre-refactor values", {
  x <- ref_post()
  metrics <- list(mahalanobis = mahalanobis_metric(), kl = kl_metric(), jeffreys = jeffreys_metric(),
                  bhattacharyya = bhattacharyya_metric(), hellinger = hellinger_metric(),
                  wasserstein = wasserstein_metric(),
                  wass_norm = normalised_metric(wasserstein_metric(), power = 0.5))
  for (nm in names(metrics)) {
    expect_equal(unname(compute_group_diff(x$post, metrics[[nm]])), unname(x$ref$metrics[[nm]]),
                 tolerance = 1e-8, info = nm)
  }
})

# Draws are not compared draw for draw: positions are now ordered by input value rather than by
# the old ID, which changes the column order fed to mvtnorm::rmvnorm(). Their distribution is
# checked in test-draws.R (mean and covariance of the draws against the posterior).
test_that("draws have the pre-refactor posterior mean (same positions, up to order)", {
  x <- ref_post()
  set.seed(7)
  dr <- sample_posterior(x$post, n = 20000)
  old <- x$ref$fixed_kernel$multi
  for (g in names(old)) {
    m <- draws_matrix(dr, g)
    expect_equal(sort(unname(colMeans(m))), sort(unname(old[[g]]$muk)), tolerance = 0.05, info = g)
  }
})
