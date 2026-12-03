# -- chol_inv_jitter -----------------------------------------------------------

test_that("chol_inv_jitter returns inverse for PD matrix", {
  mat <- matrix(c(4, 2, 2, 3), nrow = 2)
  inv <- BayesOmics:::chol_inv_jitter(mat, pen_diag = 1e-6)
  expect_true(is.matrix(inv))
  expect_equal(dim(inv), c(2, 2))
  # A %*% A^-1 ~ I
  expect_equal(mat %*% inv, diag(2), tolerance = 1e-6)
})

test_that("chol_inv_jitter handles near-singular matrix via jitter", {
  mat <- matrix(c(1, 1, 1, 1), nrow = 2)  # singular
  expect_no_error(BayesOmics:::chol_inv_jitter(mat, pen_diag = 1e-6))
})

test_that("chol_inv_jitter result is symmetric", {
  mat <- matrix(c(4, 1, 1, 3), nrow = 2)
  inv <- BayesOmics:::chol_inv_jitter(mat, pen_diag = 1e-6)
  expect_equal(inv, t(inv), tolerance = 1e-10)
})

test_that("chol_inv_jitter works for 1x1 matrix", {
  mat <- matrix(4.0, 1, 1)
  inv <- BayesOmics:::chol_inv_jitter(mat, pen_diag = 1e-6)
  expect_equal(inv[1, 1], 1 / 4, tolerance = 1e-6)
})

test_that("chol_inv_jitter warns when a large jitter (relative to pen_diag) was needed", {
  mat <- diag(c(-50, 5, 5))  # one large negative eigenvalue forces many jitter doublings
  expect_warning(
    BayesOmics:::chol_inv_jitter(mat, pen_diag = 1e-6),
    "ill-conditioned"
  )
})

test_that("chol_inv_jitter does not warn when no/little jitter was needed", {
  mat <- diag(c(4, 3, 2))  # already positive-definite
  expect_warning(BayesOmics:::chol_inv_jitter(mat, pen_diag = 1e-6), NA)
})

test_that("chol_inv_jitter stops with an informative error instead of recursing forever", {
  # A matrix containing NaN can never become positive-definite via diagonal jitter;
  # this must not crash with a C stack overflow.
  mat <- matrix(NaN, 2, 2)
  expect_error(
    BayesOmics:::chol_inv_jitter(mat, pen_diag = 1e-6, max_tries = 5),
    "could not be made positive-definite"
  )
})

# -- cached_cov_inv -------------------------------------------------------------

test_that("cached_cov_inv calls compute() fresh every time when cache is NULL", {
  calls <- 0
  compute <- function() { calls <<- calls + 1; calls }
  v1 <- BayesOmics:::cached_cov_inv(NULL, c(1, 2), compute)
  v2 <- BayesOmics:::cached_cov_inv(NULL, c(1, 2), compute)
  expect_equal(c(v1, v2), c(1, 2))
})

test_that("cached_cov_inv reuses the cached result for an identical hp", {
  cache <- new.env()
  calls <- 0
  compute <- function() { calls <<- calls + 1; "result" }
  BayesOmics:::cached_cov_inv(cache, c(1, 2), compute)
  BayesOmics:::cached_cov_inv(cache, c(1, 2), compute)
  expect_equal(calls, 1)
})

test_that("cached_cov_inv recomputes when hp changes", {
  cache <- new.env()
  calls <- 0
  compute <- function() { calls <<- calls + 1; calls }
  BayesOmics:::cached_cov_inv(cache, c(1, 2), compute)
  BayesOmics:::cached_cov_inv(cache, c(3, 4), compute)
  expect_equal(calls, 2)
})

# -- sum_logGaussian -----------------------------------------------------------
