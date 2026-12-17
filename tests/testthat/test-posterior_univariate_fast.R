# The fast path of posterior_mean() (R/univariate_fast.R) must return what the Feature loop
# returns, log and errors included.

loop_posterior <- function(data, kern = NULL, mu_0 = NULL, lambda_0 = 1, pooled = TRUE, df_warn = 8,
                           reml = FALSE) {
  posterior_by_feature(split_by_feature(data), count_cells(data), kern, mu_0, lambda_0, pooled,
                       df_warn, reml, "error")
}

# univariate_data() plus Features that fail for other reasons than a zero variance
fast_path_data <- function() {
  d <- univariate_data()
  extra <- function(feature, group, sample, output) {
    data.frame(Feature = feature, Group = group, Sample = sample, Output = output,
               stringsAsFactors = FALSE)
  }
  rbind(d,
        extra("duplicate_row", "A", c(1, 1, 2), c(1, 2, 3)),
        extra("missing_output", "A", 1:3, c(1, NA, 3)),
        extra("infinite_output", "A", 1:3, c(1, Inf, 3)),
        extra("one_group_constant", rep(c("A", "B"), each = 3), c(1:3, 1:3), c(1, 1, 1, 2, 5, 9)),
        # two groups first seen as B then A, few replicates in each
        extra("reversed", rep(c("B", "A"), each = 3), c(1:3, 1:3), c(4, 6, 5, 1, 3, 2)))
}

expect_same_posterior <- function(data, ...) {
  fast <- suppressMessages(suppressWarnings(
    posterior_univariate(data, ...)))
  args <- list(...)
  names(args) <- c("kern", "mu_0", "lambda_0", "pooled", "df_warn", "reml", "incomplete")
  args$incomplete <- NULL
  loop <- suppressMessages(suppressWarnings(do.call(loop_posterior, c(list(data), args))))
  expect_false(is.null(fast))
  expect_identical(plain_result(fast), plain_result(loop))
}

test_that("the fast path returns what the Feature loop returns with kern = NULL", {
  d <- fast_path_data()
  expect_same_posterior(d, NULL, NULL, 1, TRUE, 8, FALSE, "error")
  expect_same_posterior(d, NULL, NULL, 1, FALSE, 8, FALSE, "error")
  expect_same_posterior(d, NULL, 0.3, 2, TRUE, 4, FALSE, "error")
  expect_same_posterior(d, NULL, NULL, 1, TRUE, 8, TRUE, "error")
  expect_same_posterior(d, NULL, NULL, 1, FALSE, 8, TRUE, "error")
})

test_that("the fast path returns what the Feature loop returns with white noise kernels", {
  d <- fast_path_data()
  quiet <- function(expr) suppressMessages(suppressWarnings(expr))
  expect_same_posterior(d, quiet(fit_kernel(d)), NULL, 1, TRUE, 8, FALSE, "error")
  expect_same_posterior(d, quiet(fit_kernel(d, pooled = FALSE)), NULL, 1, TRUE, 8, FALSE, "error")
  expect_same_posterior(d, quiet(fit_kernel(d, reml = TRUE)), 0.3, 2, TRUE, 8, FALSE, "error")
  expect_same_posterior(d, keRnel::white_noise_kernel(noise = 0.5), NULL, 1, TRUE, 8, FALSE, "error")
  per_group <- lapply(c(A = 0.5, B = 1), function(v) keRnel::white_noise_kernel(noise = v))
  expect_same_posterior(d, per_group, NULL, 1, TRUE, 8, FALSE, "error")   # no kernel for group C
  frozen <- keRnel::freeze(keRnel::white_noise_kernel(noise = 0.5), "noise")
  expect_same_posterior(d, frozen, NULL, 1, TRUE, 8, FALSE, "error")
})

test_that("the fast path accepts factors, integers, any column case and numeric group names", {
  d <- data.frame(feature = factor(rep(c("q", "p"), each = 6)), GROUP = rep(c(2, 2, 2, 1, 1, 1), 2),
                  sample = factor(rep(1:3, 4)), output = c(1:6, 6:1 * 3L))
  expect_same_posterior(d, NULL, NULL, 1, FALSE, 8, FALSE, "error")
  expect_same_posterior(d, NULL, NULL, 1, TRUE, 8, FALSE, "error")
})

test_that("the fast path leaves other data to the Feature loop", {
  d <- univariate_data()
  expect_null(posterior_univariate(d, keRnel::se_kernel(length_scale = 1), NULL, 1, TRUE, 8, FALSE, "error"))
  d$Input <- 1
  expect_null(posterior_univariate(d, NULL, NULL, 1, TRUE, 8, FALSE, "error"))
  expect_null(posterior_univariate(univariate_block_data(), NULL, NULL, 1, TRUE, 8, FALSE, "error"))
})

test_that("the fast path of fit_kernel() returns what the Feature loop returns", {
  d <- fast_path_data()
  quiet <- function(expr) suppressMessages(suppressWarnings(expr))
  cases <- list(list(), list(pooled = FALSE), list(mu_0 = 0.3, lambda_0 = 2, df_warn = 4),
                list(reml = TRUE), list(reml = TRUE, pooled = FALSE))
  defaults <- alist(kern = NULL, mu_0 = NULL, lambda_0 = 1, reml = FALSE, pooled = TRUE,
                    pen_diag = 1e-6, verbose = FALSE, max_iter = 1000, factr = 1e7, pgtol = 0,
                    track_trace = FALSE, df_warn = 8, incomplete = "error")
  for (case in cases) {
    a <- defaults
    a[names(case)] <- case
    fast <- quiet(do.call(fit_univariate, c(list(d), a)))
    loop <- quiet(do.call(fit_by_feature, c(list(split_by_feature(d), count_cells(d)), a)))
    expect_false(is.null(fast))
    expect_identical(plain_result(fast), plain_result(loop))
  }
})

test_that("the fast path of fit_kernel() leaves a given kernel to the Feature loop", {
  expect_null(fit_univariate(univariate_data(), keRnel::white_noise_kernel(noise = 1), NULL, 1, FALSE,
                             TRUE, 1e-6, FALSE, 1000, 1e7, 0, FALSE, 8, "error"))
})

test_that("an empty group name fails its Feature and an empty Feature name stops the call", {
  quiet <- function(expr) suppressMessages(suppressWarnings(expr))
  d <- data.frame(Feature = rep(c("f", "g"), each = 6), Group = rep(rep(c("A", "B"), each = 3), 2),
                  Sample = rep(1:3, 4), Output = c(1, 3, 2, 5, 9, 6, 2, 4, 3, 8, 6, 7))
  e <- d
  e$Group[7:9] <- ""
  for (res in list(quiet(posterior_mean(e)), quiet(fit_kernel(e)))) {
    expect_identical(names(res), "f")
    expect_identical(res$log$Feature[res$log$type == "error"], "g")
    expect_match(res$log$message[res$log$type == "error"], "Empty names in: Group")
  }
  e <- d
  e$Feature[7:12] <- ""
  expect_error(posterior_mean(e), "Empty names in: Feature")
  expect_error(fit_kernel(e), "Empty names in: Feature")
  expect_error(quiet(posterior_mean(e[1:6, c("Group", "Sample", "Output")] |> transform(Group = ""))),
               "Empty names in: Group")
})
