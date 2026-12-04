make_prep <- function(n = 6, p = 4, groups = c("A", "B"), seed = 1, sd = 1.5, inputs = TRUE) {
  set.seed(seed)
  d <- expand.grid(Input = seq(0, 9, length.out = p), Sample = paste0("s", seq_len(n)), Group = groups,
                   stringsAsFactors = FALSE)
  d$Output <- rnorm(nrow(d), mean = ifelse(d$Group == "A", 2, 5) + d$Input / 3, sd = sd)
  if (!inputs) d$Input <- NULL
  suppressWarnings(prepare_data(d))
}
se_noise <- function() {
  keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 3) + keRnel::white_noise_kernel(noise = 1)
}
noise_of <- function(k) unname(keRnel::get_trainable_params(k))

# ---- resolve_mu0() / marginal_scale() ------------------------------------------

test_that("resolve_mu0() defaults to the mean of all outputs, and accepts a number or one per position", {
  prep <- make_prep()
  expect_equal(resolve_mu0(NULL, prep), rep(mean(prep$data$output), 4))
  expect_equal(resolve_mu0(2, prep), rep(2, 4))
  expect_equal(resolve_mu0(1:4, prep), 1:4)
  expect_error(resolve_mu0(1:3, prep), "one number per position")
  expect_error(resolve_mu0(NA_real_, prep), "'mu_0'")
})

test_that("marginal_scale() is (lambda_0 + 1) / lambda_0 and rejects invalid lambda_0", {
  expect_equal(marginal_scale(1), 2)
  expect_equal(marginal_scale(0.25), 5)
  expect_error(marginal_scale(0), "positive")
  expect_error(marginal_scale(c(1, 2)), "single")
})

# ---- closed_form_noise_kernel() ----------------------------------------------

test_that("pooled closed form is lambda_0/(lambda_0 + 1) * sum (y - mu_0)^2 / N", {
  prep <- make_prep()
  d <- prep$data
  for (lam in c(1, 0.25)) {
    expected <- lam / (lam + 1) * sum((d$output - 1.5)^2) / nrow(d)
    expect_equal(noise_of(closed_form_noise_kernel(prep, mu_0 = 1.5, lambda_0 = lam, df_warn = 0)), expected)
  }
})

test_that("default mu_0 is the mean of the outputs", {
  prep <- make_prep()
  d <- prep$data
  expect_equal(noise_of(closed_form_noise_kernel(prep, df_warn = 0)),
               0.5 * sum((d$output - mean(d$output))^2) / nrow(d))
})

test_that("pooled = FALSE gives one kernel per group, each on its own observations", {
  prep <- make_prep()
  d <- prep$data
  k <- closed_form_noise_kernel(prep, mu_0 = 3, pooled = FALSE, df_warn = 0)
  expect_named(k, c("A", "B"))
  for (g in c("A", "B")) {
    r <- d$output[d$group == g] - 3
    expect_equal(noise_of(k[[g]]), 0.5 * sum(r^2) / length(r))
  }
})

test_that("closed form is the exact maximiser: the likelihood gradient vanishes there", {
  # pen_diag = 0: the default 1e-6 jitter shifts the optimum slightly
  for (lam in c(1, 0.4)) {
    prep <- make_prep(n = 8, p = 3)
    k  <- closed_form_noise_kernel(prep, mu_0 = 2, lambda_0 = lam, df_warn = 0)
    ld <- build_likelihood_data(prep, mu_0 = 2)
    g  <- grad_neg_loglik(keRnel::get_free_params(k), k, ld, lambda_0 = lam, pen_diag = 0)
    expect_lt(max(abs(g)), 1e-8)
  }
})

test_that("closed form is recovered by numerical optimisation, with a per-position mu_0", {
  prep <- make_prep(n = 8, p = 3)
  mu <- c(1, 2, 3)
  ld <- build_likelihood_data(prep, mu_0 = mu)
  k0 <- keRnel::white_noise_kernel(noise = 1)
  opt <- stats::optim(keRnel::get_free_params(k0), neg_loglik, grad_neg_loglik, kern = k0, ld = ld, pen_diag = 0,
                      method = "BFGS", control = list(reltol = 1e-12))
  expect_equal(noise_of(keRnel::set_free_params(k0, opt$par)),
               noise_of(closed_form_noise_kernel(prep, mu_0 = mu, df_warn = 0)), tolerance = 1e-5)
})

test_that("closed form works in univariate mode (one constant position)", {
  d <- data.frame(Output = c(1, 3, 10, 14), Group = rep(c("A", "B"), each = 2), Sample = rep(c("p1", "p2"), 2))
  prep <- suppressWarnings(prepare_data(d))
  expect_equal(noise_of(suppressWarnings(closed_form_noise_kernel(prep, mu_0 = 0))), 0.5 * (1 + 9 + 100 + 196) / 4)
})

test_that("a single replicate per cell is enough to estimate the variance", {
  d <- data.frame(Output = c(1, 2), Group = c("A", "B"), Sample = "s", Input = 1)
  expect_no_error(suppressWarnings(closed_form_noise_kernel(prepare_data(d), mu_0 = 0)))
})

test_that("outputs all equal to mu_0 give a clear zero-variance error", {
  d <- data.frame(Output = rep(0.4, 10), Group = rep(c("A", "B"), each = 5), Sample = rep(paste0("s", 1:5), 2), Input = 1)
  expect_error(closed_form_noise_kernel(prepare_data(d), mu_0 = 0.4, df_warn = 0), "Zero variance for all groups")
})

test_that("few replicates warn, without mentioning bias", {
  prep <- make_prep(n = 2)   # 4 replicates
  expect_warning(closed_form_noise_kernel(prep, df_warn = 8), "Only 4 replicate")
  w <- tryCatch(closed_form_noise_kernel(prep, df_warn = 8), warning = conditionMessage)
  expect_false(grepl("bias", w, ignore.case = TRUE))
  expect_no_warning(closed_form_noise_kernel(prep, df_warn = 4))
})

# ---- build_likelihood_data() ---------------------------------------------------

test_that("build_likelihood_data() builds the replicate-by-position matrix and the prior mean", {
  prep <- make_prep(n = 5, p = 3, groups = c("A", "B", "C"))
  ld <- build_likelihood_data(prep, mu_0 = 7)
  expect_equal(dim(ld$Y), c(15, 3))
  expect_equal(dim(ld$X), c(3, 1))
  expect_equal(ld$mu, rep(7, 3))
  expect_identical(colnames(ld$Y), prep$positions$.id)
  expect_identical(sort(unique(ld$group)), c("A", "B", "C"))
  d <- prep$data
  expect_equal(ld$Y[paste("B", "s2", sep = "\r"), prep$positions$.id[2]],
               d$output[d$group == "B" & d$sample == "s2" & d$.id == prep$positions$.id[2]])
})

test_that("raw outputs are kept: there is no centring", {
  prep <- make_prep()
  ld <- build_likelihood_data(prep)
  expect_equal(sort(as.vector(ld$Y)), sort(prep$data$output))
})

test_that("groups = restricts the fit to some groups", {
  prep <- make_prep(groups = c("A", "B", "C"))
  ld <- build_likelihood_data(prep, groups = "B")
  expect_equal(nrow(ld$Y), 6)
  expect_identical(unique(ld$group), "B")
  expect_error(build_likelihood_data(prep, groups = "Z"), "Unknown group")
})

test_that("build_likelihood_data() is invariant to row order", {
  prep <- make_prep()
  shuffled <- prep; set.seed(4); shuffled$data <- prep$data[sample(nrow(prep$data)), ]
  a <- build_likelihood_data(prep); b <- build_likelihood_data(shuffled)
  expect_equal(a$Y[order(rownames(a$Y)), ], b$Y[order(rownames(b$Y)), ])
})

test_that("with two inputs, X has one column per input in alphabetical order", {
  d <- expand.grid(Input_pos = c(100, 400), input_Day = c(0, 30), Sample = c("a", "b"), Group = c("A", "B"),
                   stringsAsFactors = FALSE)
  d$Output <- seq_len(nrow(d))
  ld <- build_likelihood_data(prepare_data(d))
  expect_equal(dim(ld$X), c(4, 2))
  expect_equal(colnames(ld$X), c("input_day", "input_pos"))
})

test_that("with no input, X is a single constant column", {
  d <- data.frame(Output = c(1, 3, 10, 14), Group = rep(c("A", "B"), each = 2), Sample = rep(c("p1", "p2"), 2))
  ld <- suppressWarnings(build_likelihood_data(prepare_data(d)))
  expect_equal(ld$X, matrix(0, 1, 1))
})

test_that("build_likelihood_data() errors when fitted groups have different positions", {
  d <- expand.grid(Input = 1:3, Sample = c("a", "b"), Group = c("A", "B"), stringsAsFactors = FALSE)
  d$Output <- seq_len(nrow(d))
  d <- d[!(d$Group == "B" & d$Input == 3), ]
  prep <- prepare_data(d)
  expect_error(build_likelihood_data(prep), "same positions")
  expect_no_error(build_likelihood_data(prep, groups = "B"))
})

# ---- neg_loglik() / grad_neg_loglik() ----------------------------------------

test_that("neg_loglik() equals the sum of i.i.d. N(mu_0, (lambda_0 + 1)/lambda_0 * Sigma) log-densities", {
  prep <- make_prep(n = 4, p = 3, seed = 2)
  ld <- build_likelihood_data(prep, mu_0 = 0.5)
  k <- se_noise(); free <- keRnel::get_free_params(k) + c(0.3, -0.2, 0.1)
  for (lam in c(1, 0.4)) {
    S <- keRnel::evaluate(keRnel::set_free_params(k, free), ld$X, ld$X)
    expected <- -sum(mvtnorm::dmvnorm(ld$Y, mean = rep(0.5, 3), sigma = (lam + 1) / lam * S, log = TRUE))
    expect_equal(neg_loglik(free, k, ld, lambda_0 = lam, pen_diag = 0), expected, tolerance = 1e-8)
  }
})

test_that("with one replicate per group, the likelihood is the exact marginal likelihood of the hierarchical model", {
  set.seed(9)
  d <- data.frame(Input = c(1, 2, 4), Group = "A", Sample = "s", Output = rnorm(3))
  prep <- prepare_data(d)
  ld <- build_likelihood_data(prep, mu_0 = 0)
  k <- se_noise(); free <- keRnel::get_free_params(k); lam <- 0.7
  S <- keRnel::evaluate(k, ld$X, ld$X)
  # one replicate: N = 1, covariance (1 + 1/lambda_0) Sigma, i.e. the Kronecker form (I_N + 11'/lambda_0) x Sigma
  exact <- -mvtnorm::dmvnorm(d$Output, rep(0, 3), kronecker(1 + 1 / lam, S), log = TRUE)
  expect_equal(neg_loglik(free, k, ld, lambda_0 = lam, pen_diag = 0), exact, tolerance = 1e-8)
})

test_that("grad_neg_loglik() agrees with central finite differences", {
  for (lam in c(1, 0.3)) {
    prep <- make_prep(n = 5, p = 4, seed = 3)
    ld <- build_likelihood_data(prep, mu_0 = 1)
    k <- se_noise(); free <- keRnel::get_free_params(k) + c(0.2, 0.1, -0.3)
    num <- vapply(seq_along(free), function(j) {
      h <- 1e-6; e <- replace(numeric(length(free)), j, h)
      (neg_loglik(free + e, k, ld, lam) - neg_loglik(free - e, k, ld, lam)) / (2 * h)
    }, numeric(1))
    expect_equal(grad_neg_loglik(free, k, ld, lam), num, tolerance = 1e-5)
  }
})

test_that("the covariance cache does not change values", {
  prep <- make_prep(); ld <- build_likelihood_data(prep)
  k <- se_noise(); free <- keRnel::get_free_params(k)
  cache <- new.env()
  expect_identical(neg_loglik(free, k, ld, cache = cache), neg_loglik(free, k, ld))
  expect_identical(grad_neg_loglik(free, k, ld, cache = cache), grad_neg_loglik(free, k, ld))
})

test_that("fitting per group uses only that group's replicates", {
  prep <- make_prep(groups = c("A", "B"))
  k <- se_noise(); free <- keRnel::get_free_params(k)
  ldA <- build_likelihood_data(prep, groups = "A"); ldAB <- build_likelihood_data(prep)
  expect_false(isTRUE(all.equal(neg_loglik(free, k, ldA), neg_loglik(free, k, ldAB))))
  expect_equal(nrow(ldA$Y), 6)
})

# ---- REML option ---------------------------------------------------------------

test_that("reml closed form is sum of squared residuals around the group-position mean / (N_obs - N_cells)", {
  prep <- make_prep(n = 6, p = 3)
  d <- prep$data
  res <- d$output - ave(d$output, d$group, d$.id)
  expected <- sum(res^2) / (nrow(d) - 2 * 3)
  expect_equal(noise_of(closed_form_noise_kernel(prep, reml = TRUE, df_warn = 0)), expected)
})

test_that("reml ignores mu_0 and lambda_0 (closed form and likelihood)", {
  prep <- make_prep(n = 5, p = 3)
  expect_equal(noise_of(closed_form_noise_kernel(prep, mu_0 = 100, lambda_0 = 0.1, reml = TRUE, df_warn = 0)),
               noise_of(closed_form_noise_kernel(prep, reml = TRUE, df_warn = 0)))
  k <- se_noise(); free <- keRnel::get_free_params(k)
  a <- neg_loglik(free, k, build_likelihood_data(prep, mu_0 = 0, reml = TRUE), lambda_0 = 1)
  b <- neg_loglik(free, k, build_likelihood_data(prep, mu_0 = 50, reml = TRUE), lambda_0 = 7)
  expect_identical(a, b)
})

test_that("reml closed form is the exact maximiser: gradient vanishes there", {
  prep <- make_prep(n = 8, p = 3)
  k  <- closed_form_noise_kernel(prep, reml = TRUE, df_warn = 0)
  ld <- build_likelihood_data(prep, reml = TRUE)
  g  <- grad_neg_loglik(keRnel::get_free_params(k), k, ld, pen_diag = 0)
  expect_lt(max(abs(g)), 1e-8)
})

test_that("reml likelihood is that of the residual scatter: n_eff = replicates - groups", {
  prep <- make_prep(n = 4, p = 3, groups = c("A", "B", "C"))
  ld <- build_likelihood_data(prep, reml = TRUE)
  expect_equal(ld$n_eff, 12 - 3)
  expect_equal(unname(rowsum(ld$Y, ld$group)), matrix(0, 3, 3), tolerance = 1e-12)
  expect_equal(ld$mu, rep(0, 3))
  k <- se_noise(); free <- keRnel::get_free_params(k) + 0.2
  S <- keRnel::evaluate(keRnel::set_free_params(k, free), ld$X, ld$X)
  W <- crossprod(ld$Y)
  expected <- 0.5 * (9 * (3 * log(2 * pi) + as.numeric(determinant(S)$modulus)) + sum(solve(S) * W))
  expect_equal(neg_loglik(free, k, ld, pen_diag = 0), expected, tolerance = 1e-8)
})

test_that("reml gradient agrees with finite differences", {
  prep <- make_prep(n = 5, p = 4, seed = 3)
  ld <- build_likelihood_data(prep, reml = TRUE)
  k <- se_noise(); free <- keRnel::get_free_params(k) + c(0.2, 0.1, -0.3)
  num <- vapply(seq_along(free), function(j) {
    h <- 1e-6; e <- replace(numeric(length(free)), j, h)
    (neg_loglik(free + e, k, ld) - neg_loglik(free - e, k, ld)) / (2 * h)
  }, numeric(1))
  expect_equal(grad_neg_loglik(free, k, ld), num, tolerance = 1e-5)
})

test_that("reml does not change the paper default", {
  prep <- make_prep()
  expect_identical(build_likelihood_data(prep)$reml, FALSE)
  expect_equal(build_likelihood_data(prep)$n_eff, 12)
})

test_that("reml: df warning counts residual degrees of freedom", {
  prep <- make_prep(n = 3)   # 6 replicates, 2 groups -> 4 df
  expect_warning(closed_form_noise_kernel(prep, reml = TRUE, df_warn = 5), "residual degree")
  expect_no_warning(closed_form_noise_kernel(prep, reml = TRUE, df_warn = 4))
})

test_that("reml: groups with a single replicate are ignored with a message, all-single errors", {
  d <- expand.grid(Input = 1:3, Sample = c("a", "b", "c"), Group = c("A", "B"), stringsAsFactors = FALSE)
  d$Output <- seq_len(nrow(d)) + rnorm(nrow(d))
  d <- d[!(d$Group == "B" & d$Sample != "a"), ]
  prep <- prepare_data(d)
  expect_message(k <- closed_form_noise_kernel(prep, reml = TRUE, df_warn = 0), "single replicate")
  expect_message(ld <- build_likelihood_data(prep, reml = TRUE), "single replicate")
  expect_equal(ld$n_eff, 4 - 2 + 0)   # 3 replicates in A + 1 in B, 2 groups
  expect_error(suppressMessages(closed_form_noise_kernel(prep, pooled = FALSE, reml = TRUE, df_warn = 0)),
               "at least 2 replicates in group 'B'")
  one <- d[d$Sample == "a", ]
  expect_error(closed_form_noise_kernel(prepare_data(one), reml = TRUE, df_warn = 0), "at least one group")
})

test_that("reml per group uses only that group's residuals", {
  prep <- make_prep(n = 6, p = 3)
  d <- prep$data
  k <- closed_form_noise_kernel(prep, pooled = FALSE, reml = TRUE, df_warn = 0)
  for (g in c("A", "B")) {
    x <- d[d$group == g, ]
    r <- x$output - ave(x$output, x$.id)
    expect_equal(noise_of(k[[g]]), sum(r^2) / (nrow(x) - 3))
  }
})
