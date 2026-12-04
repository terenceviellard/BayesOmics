make_fit_data <- function(n = 8, p = 5, groups = c("A", "B"), seed = 1, shift = 3) {
  set.seed(seed)
  d <- expand.grid(Input = seq(0, 10, length.out = p), Sample = paste0("s", seq_len(n)), Group = groups,
                   stringsAsFactors = FALSE)
  d$Output <- rnorm(nrow(d), mean = ifelse(d$Group == groups[1], 0, shift), sd = 1.2)
  d
}
noise_kern <- function(v = 1) keRnel::white_noise_kernel(noise = v)
se_noise_kern <- function() make_kernel(c(1, 3)) + keRnel::white_noise_kernel(noise = 1)
hp <- function(k) unname(keRnel::get_trainable_params(k))

# -- kern = NULL: closed form -----------------------------------------------------

test_that("kern = NULL returns the closed-form diagonal kernel (pooled: one, unpooled: one per group)", {
  d <- make_fit_data()
  k <- suppressWarnings(fit_kernel(d))
  expect_equal(hp(k), hp(suppressWarnings(closed_form_noise_kernel(prepare_data(d)))))
  kl <- suppressWarnings(fit_kernel(d, pooled = FALSE, reml = TRUE))
  expect_named(kl, c("A", "B"))
})

# -- real kernel: agreement with the closed form ---------------------------------------

test_that("optimising a white-noise kernel recovers the closed-form variance (paper and REML)", {
  d <- make_fit_data(n = 10)
  for (reml in c(FALSE, TRUE)) {
    fit <- fit_kernel(d, noise_kern(0.3), reml = reml)
    cf  <- closed_form_noise_kernel(prepare_data(d), reml = reml)
    expect_equal(hp(fit), hp(cf), tolerance = 1e-4)
    expect_identical(attr(fit, "convergence"), 0L)
  }
})

test_that("the paper's fit depends on mu_0 and lambda_0, REML does not", {
  d <- make_fit_data()
  a <- hp(fit_kernel(d, noise_kern(), mu_0 = 0))
  b <- hp(fit_kernel(d, noise_kern(), mu_0 = 20))
  expect_gt(abs(a - b), 1)
  expect_gt(abs(hp(fit_kernel(d, noise_kern(), lambda_0 = 1)) - hp(fit_kernel(d, noise_kern(), lambda_0 = 4))), 0.1)
  r1 <- hp(fit_kernel(d, noise_kern(), reml = TRUE, mu_0 = 0, lambda_0 = 1))
  r2 <- hp(fit_kernel(d, noise_kern(), reml = TRUE, mu_0 = 20, lambda_0 = 4))
  expect_equal(r1, r2)
})

test_that("a structured kernel is fitted: finite value, convergence, gradient near zero", {
  d <- make_fit_data(n = 12, p = 6)
  k0 <- se_noise_kern()
  fit <- fit_kernel(d, k0)
  expect_identical(attr(fit, "convergence"), 0L)
  expect_true(is.finite(attr(fit, "value")))
  ld <- build_likelihood_data(prepare_data(d))
  g <- grad_neg_loglik(keRnel::get_free_params(fit), fit, ld)
  expect_lt(max(abs(g)), 1e-2 * max(1, abs(attr(fit, "value"))))
  expect_lt(attr(fit, "value"), neg_loglik(keRnel::get_free_params(k0), k0, ld))
})

test_that("the fitted kernel recovers the generating hyperparameters (replicated data, known kernel)", {
  set.seed(3)
  truth <- keRnel::variance_kernel(variance = 4) * keRnel::se_kernel(length_scale = 3) +
    keRnel::white_noise_kernel(noise = 0.5)
  d <- simu_db_kernel(nb_position = 8, nb_group = 3, nb_sample = 30, kernel = keRnel::variance_kernel(variance = 4) *
                        keRnel::se_kernel(length_scale = 3), var_sample = 0.5, diff_group = 0,
                      range_input = c(0, 20), mu_0 = 0)
  fit <- fit_kernel(d, se_noise_kern(), reml = TRUE)[[1]]
  expect_equal(hp(fit)[1] * 0 + sum(hp(fit)[c(1, 3)]), 4.5, tolerance = 0.5)  # signal + noise variance
})

# -- groups ---------------------------------------------------------------------------

test_that("pooled = FALSE gives one fit per group, each on its own replicates", {
  d <- make_fit_data(n = 8, shift = 0)
  d$Output[d$Group == "B"] <- d$Output[d$Group == "B"] * 3
  fits <- fit_kernel(d, noise_kern(), pooled = FALSE, reml = TRUE, df_warn = 0)
  expect_named(fits, c("A", "B"))
  expect_gt(hp(fits$B), 4 * hp(fits$A))
  pooled <- fit_kernel(d, noise_kern(), reml = TRUE)
  expect_gt(hp(pooled), hp(fits$A))
  expect_lt(hp(pooled), hp(fits$B))
})

test_that("pooled = TRUE needs the same positions in every group", {
  d <- make_fit_data()
  d <- d[!(d$Group == "B" & d$Input == max(d$Input)), ]
  expect_error(fit_kernel(d, noise_kern()), "same positions")
  expect_no_error(fit_kernel(d, noise_kern(), pooled = FALSE))
})

test_that("reml with single-replicate groups: error if none has two, message otherwise", {
  d <- make_fit_data(n = 4)
  one <- d[d$Sample == "s1", ]
  expect_error(fit_kernel(one, noise_kern(), reml = TRUE), "at least one group")
  d2 <- d[!(d$Group == "B" & d$Sample != "s1"), ]
  expect_message(fit_kernel(d2, noise_kern(), reml = TRUE, df_warn = 0), "single replicate")
})

# -- return value, trace, verbose ----------------------------------------------------------

test_that("the fitted kernel carries convergence and value attributes, nothing more by default", {
  fit <- fit_kernel(make_fit_data(), noise_kern())
  expect_s3_class(fit, "kernel")
  expect_named(attributes(fit)[c("convergence", "value")], c("convergence", "value"))
  expect_null(attr(fit, "trace"))
  expect_null(attr(fit, "optim"))
})

test_that("track_trace = TRUE attaches one row per evaluation", {
  fit <- fit_kernel(make_fit_data(), se_noise_kern(), track_trace = TRUE)
  tr <- attr(fit, "trace")
  expect_s3_class(tr, "data.frame")
  expect_true(all(c("eval_type", "eval_index", "value", "elapsed_sec") %in% names(tr)))
  expect_setequal(unique(tr$eval_type), c("fn", "gr"))
  expect_equal(tr$eval_index, seq_len(nrow(tr)))
})

test_that("verbose = TRUE attaches the optimiser's own output", {
  fit <- fit_kernel(make_fit_data(), se_noise_kern(), verbose = TRUE)
  o <- attr(fit, "optim")
  expect_named(o, c("par", "value", "counts", "convergence", "message"))
  expect_equal(o$value, attr(fit, "value"))
  expect_equal(o$par, keRnel::get_free_params(fit))
})

test_that("non-convergence warns", {
  expect_warning(fit_kernel(make_fit_data(), se_noise_kern(), max_iter = 1), "did not converge")
})

test_that("the small-sample warning applies to a real kernel too, counted in replicates (REML: degrees of freedom)", {
  d <- make_fit_data(n = 3)   # 6 replicates, 4 degrees of freedom
  expect_warning(fit_kernel(d, noise_kern()), "Only 6 replicate")
  expect_warning(fit_kernel(d, noise_kern(), reml = TRUE), "residual degree")
  expect_no_warning(fit_kernel(d, noise_kern(), df_warn = 6))
})

# -- validation ---------------------------------------------------------------------------------

test_that("fit_kernel validates kern, lambda_0 and the data", {
  d <- make_fit_data()
  expect_error(fit_kernel(d, "k"), "keRnel")
  expect_error(fit_kernel(d, noise_kern(), lambda_0 = 0), "lambda_0")
  expect_error(fit_kernel(d[names(d) != "Group"], noise_kern()), "Group")
  d2 <- d; d2$Output[1] <- NA
  expect_error(fit_kernel(d2, noise_kern()), "Missing values")
})

test_that("univariate mode: a real kernel is fitted on a constant input", {
  set.seed(2)
  cpg <- data.frame(Group = rep(c("A", "B"), each = 12), Sample = rep(1:12, 2), Output = rnorm(24, 0, 2))
  fit <- suppressWarnings(fit_kernel(cpg, noise_kern(), mu_0 = 0))
  expect_equal(hp(fit), 0.5 * sum(cpg$Output^2) / 24, tolerance = 1e-4)
})

# -- pipeline ---------------------------------------------------------------------------------

test_that("posterior_mean(data, kern = fit_kernel(...)) works for one kernel and a list of kernels", {
  d <- make_fit_data(n = 10)
  post <- posterior_mean(d, kern = fit_kernel(d, se_noise_kern()))
  expect_s3_class(post, "bayesomics_posterior")
  expect_length(post$kernels, 1)
  post2 <- posterior_mean(d, kern = fit_kernel(d, se_noise_kern(), pooled = FALSE))
  expect_length(post2$kernels, 2)
})

test_that("two inputs: a kernel on both columns is fitted", {
  set.seed(7)
  d <- expand.grid(Input_day = c(0, 7, 14), Input_pos = c(1, 5), Sample = paste0("s", 1:10), Group = c("A", "B"),
                   stringsAsFactors = FALSE)
  d$Output <- rnorm(nrow(d))
  k0 <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 3) + keRnel::white_noise_kernel(noise = 1)
  fit <- fit_kernel(d, k0, reml = TRUE)
  expect_true(is.finite(attr(fit, "value")))
})
