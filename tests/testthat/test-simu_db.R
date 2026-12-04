# -- simu_db: format ---------------------------------------------------------

test_that("simu_db returns a data.frame with the expected columns, in order", {
  d <- simu_db()
  expect_s3_class(d, "data.frame")
  expect_named(d, c("Feature", "Group", "Sample", "Input", "Output"))
})

test_that("simu_db row count = nb_feature * nb_group * nb_sample * nb_position", {
  d <- simu_db(nb_feature = 3, nb_position = 4, nb_group = 2, nb_sample = 5)
  expect_equal(nrow(d), 3 * 4 * 2 * 5)
  expect_equal(length(unique(d$Feature)), 3)
  expect_equal(length(unique(d$Group)), 2)
  expect_equal(length(unique(d$Sample)), 5)
})

test_that("simu_db: several inputs give columns Input_1, Input_2, ... (no ID, no Input_ID)", {
  d <- simu_db(nb_input = 2, nb_position = 3)
  expect_named(d, c("Feature", "Group", "Sample", "Input_1", "Input_2", "Output"))
  expect_false(any(c("ID", "Input_ID") %in% names(d)))
})

test_that("simu_db: Input and Output are numeric, with no NA", {
  d <- simu_db(nb_feature = 2, nb_input = 2)
  expect_true(all(vapply(d[c("Input_1", "Input_2", "Output")], is.numeric, logical(1))))
  expect_false(anyNA(d))
})

test_that("simu_db: positions are shared by every feature, group and sample", {
  d <- simu_db(nb_feature = 3, nb_position = 4)
  sets <- split(d$Input, interaction(d$Feature, d$Group, d$Sample))
  expect_equal(length(unique(lapply(sets, sort))), 1)
  expect_equal(length(unique(d$Input)), 4)
})

test_that("simu_db: Input stays within range_input, one range per input", {
  d <- simu_db(nb_input = 2, nb_position = 20, range_input = list(c(0, 1), c(100, 200)))
  expect_true(all(d$Input_1 >= 0 & d$Input_1 <= 1))
  expect_true(all(d$Input_2 >= 100 & d$Input_2 <= 200))
  d1 <- simu_db(nb_position = 20, range_input = c(5, 6))
  expect_true(all(d1$Input >= 5 & d1$Input <= 6))
})

test_that("simu_db: univariate mode has no input, one position per feature", {
  d <- simu_db(univariate = TRUE)
  expect_named(d, c("Feature", "Group", "Sample", "Output"))
  expect_equal(nrow(d), 2 * 5)
  d0 <- simu_db(nb_input = 0)
  expect_named(d0, c("Feature", "Group", "Sample", "Output"))
})

test_that("simu_db: univariate = TRUE refuses several positions or inputs", {
  expect_error(simu_db(univariate = TRUE, nb_position = 3), "nb_position = 1")
  expect_error(simu_db(univariate = TRUE, nb_input = 2), "nb_input")
})

# -- simu_db: model -----------------------------------------------------------

test_that("simu_db: group effect is diff_group per group level", {
  set.seed(1)
  d <- simu_db(nb_feature = 20, nb_position = 10, nb_group = 3, nb_sample = 50, diff_group = 5, var_sample = 1)
  m <- tapply(d$Output, d$Group, mean)
  expect_equal(as.vector(diff(m)), c(5, 5), tolerance = 0.2)
})

test_that("simu_db: diff_group = 0 removes systematic group difference", {
  set.seed(2)
  d <- simu_db(nb_feature = 20, nb_position = 10, nb_sample = 50, diff_group = 0, var_sample = 1)
  m <- tapply(d$Output, d$Group, mean)
  expect_equal(unname(m[1]), unname(m[2]), tolerance = 0.2)
})

test_that("simu_db: negative diff_group decreases output across groups", {
  set.seed(3)
  d <- simu_db(nb_feature = 10, nb_position = 10, nb_sample = 30, diff_group = -5, var_sample = 1)
  m <- tapply(d$Output, d$Group, mean)
  expect_lt(m[["2"]], m[["1"]])
})

test_that("simu_db: var_sample is a variance (sd = sqrt(var_sample))", {
  set.seed(4)
  d <- simu_db(nb_feature = 1, nb_position = 1, nb_input = 1, nb_group = 1, nb_sample = 20000,
               var_sample = 4)
  expect_equal(stats::var(d$Output), 4, tolerance = 0.2)
})

test_that("simu_db: var_sample = 0 produces no noise", {
  d <- simu_db(nb_sample = 3, var_sample = 0)
  r <- tapply(d$Output, list(d$Group, d$Input, d$Feature), function(x) length(unique(x)))
  expect_true(all(r == 1))
})

test_that("simu_db is reproducible with set.seed", {
  set.seed(7); a <- simu_db(nb_feature = 2, nb_input = 2)
  set.seed(7); b <- simu_db(nb_feature = 2, nb_input = 2)
  expect_identical(a, b)
})

test_that("simu_db works with every size equal to 1 and with large sizes", {
  expect_equal(nrow(simu_db(nb_position = 1, nb_group = 1, nb_sample = 1)), 1)
  expect_no_error(simu_db(nb_feature = 5, nb_position = 200, nb_group = 3, nb_sample = 4))
})

test_that("simu_db validates its arguments", {
  expect_error(simu_db(nb_feature = 0), "nb_feature")
  expect_error(simu_db(nb_position = 1.5), "nb_position")
  expect_error(simu_db(nb_group = 0), "nb_group")
  expect_error(simu_db(nb_sample = -1), "nb_sample")
  expect_error(simu_db(nb_input = -1), "nb_input")
  expect_error(simu_db(range_input = c(2, 1)), "range_input")
  expect_error(simu_db(range_input = list(c(0, 1)), nb_input = 2), "one element per input")
  expect_error(simu_db(range_output = c(2, 1)), "range_output")
  expect_error(simu_db(diff_group = c(1, 2)), "diff_group")
  expect_error(simu_db(var_sample = -1), "var_sample")
  expect_error(simu_db(univariate = NA), "univariate")
  expect_no_error(simu_db(var_sample = 0))
})

# -- simu_db_kernel: format ---------------------------------------------------

test_that("simu_db_kernel returns the expected columns and row count", {
  d <- simu_db_kernel(nb_feature = 2, nb_position = 4, nb_group = 3, nb_sample = 5)
  expect_named(d, c("Feature", "Group", "Sample", "Input", "Output"))
  expect_equal(nrow(d), 2 * 4 * 3 * 5)
  expect_false(anyNA(d))
})

test_that("simu_db_kernel: several inputs", {
  d <- simu_db_kernel(nb_input = 2, nb_position = 4, range_input = list(c(0, 10), c(0, 100)))
  expect_named(d, c("Feature", "Group", "Sample", "Input_1", "Input_2", "Output"))
  expect_true(all(d$Input_1 <= 10) && all(d$Input_2 <= 100))
})

test_that("simu_db_kernel: positions are shared by every feature, group and sample", {
  d <- simu_db_kernel(nb_feature = 2, nb_position = 5, nb_group = 2, nb_sample = 3)
  sets <- split(d$Input, interaction(d$Feature, d$Group, d$Sample))
  expect_equal(length(unique(lapply(sets, sort))), 1)
})

test_that("simu_db_kernel requires at least one input", {
  expect_error(simu_db_kernel(nb_input = 0), "at least 1")
})

test_that("simu_db_kernel is reproducible with set.seed", {
  set.seed(5); a <- simu_db_kernel(nb_feature = 2)
  set.seed(5); b <- simu_db_kernel(nb_feature = 2)
  expect_identical(a, b)
})

# -- simu_db_kernel: ground truth ---------------------------------------------

test_that("simu_db_kernel exposes mu_true and base_input as data frames", {
  d <- simu_db_kernel(nb_feature = 2, nb_position = 4, nb_input = 2, nb_group = 3, kernel = make_kernel())
  mu <- attr(d, "mu_true"); bi <- attr(d, "base_input")
  expect_s3_class(mu, "data.frame")
  expect_named(mu, c("Feature", "Group", "Input_1", "Input_2", "mu"))
  expect_equal(nrow(mu), 2 * 3 * 4)
  expect_s3_class(bi, "data.frame")
  expect_equal(dim(bi), c(4, 2))
  expect_named(bi, c("Input_1", "Input_2"))
})

test_that("simu_db_kernel: group effect is diff_group per group level (mu_true)", {
  d <- simu_db_kernel(nb_group = 3, diff_group = 4, nb_position = 3)
  mu <- attr(d, "mu_true")
  m <- tapply(mu$mu, mu$Group, mean)
  expect_equal(as.vector(diff(m)), c(4, 4))
})

test_that("simu_db_kernel: diff_group vector sets per-group offsets", {
  d <- simu_db_kernel(nb_group = 3, diff_group = c(0, 5, 5), mu_0 = 10, nb_position = 3)
  mu <- attr(d, "mu_true")
  expect_equal(as.vector(tapply(mu$mu, mu$Group, mean)), c(10, 15, 15))
})

test_that("simu_db_kernel: mu_random = TRUE draws a different mean per position, feature and group", {
  set.seed(13)
  d <- simu_db_kernel(nb_feature = 2, nb_position = 5, nb_group = 1, nb_sample = 1,
                      kernel = make_kernel(), mu_random = TRUE, mu_0 = 10, lambda_0 = 1)
  mu <- attr(d, "mu_true")
  expect_equal(length(unique(mu$mu)), 10)
})

test_that("simu_db_kernel: mu_random = FALSE (default) gives a constant baseline per group", {
  d <- simu_db_kernel(nb_feature = 2, nb_position = 4, mu_0 = 7, diff_group = 0)
  expect_equal(unique(attr(d, "mu_true")$mu), 7)
})

test_that("simu_db_kernel: replicates are independent draws (variance matches kernel + var_sample)", {
  set.seed(1)
  ker  <- make_kernel(hp = c(4, 5))
  data <- simu_db_kernel(nb_position = 1, nb_group = 1, nb_sample = 5000, var_sample = 2, kernel = ker)
  expect_equal(stats::var(data$Output), 4 + 2, tolerance = 0.5)
})

test_that("simu_db_kernel: positions closer together are more correlated across positions", {
  set.seed(4)
  ker <- keRnel::variance_kernel(variance = 5) * keRnel::se_kernel(length_scale = 10)
  input_mat <- matrix(c(0, 1, 100), ncol = 1)
  K <- keRnel::evaluate(ker, input_mat, input_mat)
  expect_gt(K[1, 2], K[1, 3])
})

test_that("simu_db_kernel: features are independent replicates of the same model", {
  set.seed(8)
  d <- simu_db_kernel(nb_feature = 2, nb_position = 3, nb_group = 1, nb_sample = 4000,
                      kernel = make_kernel(), var_sample = 1)
  w <- tapply(d$Output, list(paste(d$Sample, d$Input), d$Feature), sum)
  expect_lt(abs(stats::cor(w[, 1], w[, 2])), 0.1)
})

test_that("simu_db_kernel works with every size equal to 1 and with large sizes", {
  d <- simu_db_kernel(nb_position = 1, nb_group = 1, nb_sample = 1, kernel = make_kernel())
  expect_equal(nrow(d), 1)
  expect_named(d, c("Feature", "Group", "Sample", "Input", "Output"))
  expect_no_error(simu_db_kernel(nb_feature = 2, nb_position = 50, nb_group = 3, nb_sample = 10,
                                 kernel = make_kernel()))
})

test_that("simu_db_kernel uses a default SE(1,1) kernel when kernel = NULL", {
  expect_no_error(simu_db_kernel())
})

# -- simu_db_kernel: validation -----------------------------------------------

test_that("simu_db_kernel validates its arguments", {
  expect_error(simu_db_kernel(nb_feature = 0), "nb_feature")
  expect_error(simu_db_kernel(nb_position = 0), "nb_position")
  expect_error(simu_db_kernel(nb_group = 0), "nb_group")
  expect_error(simu_db_kernel(range_input = c(2, 1)), "range_input")
  expect_error(simu_db_kernel(range_output = c(2, 1)), "range_output")
  expect_error(simu_db_kernel(diff_group = c(1, 2, 3)), "diff_group")
  expect_error(simu_db_kernel(var_sample = 0), "var_sample")
  expect_error(simu_db_kernel(pen_diag = -1), "pen_diag")
  expect_error(simu_db_kernel(kernel = "not a kernel"), "kernel")
})

test_that("simu_db_kernel: mu_random and lambda_0 are validated", {
  expect_error(simu_db_kernel(mu_random = "yes"), "mu_random")
  expect_error(simu_db_kernel(mu_random = TRUE, lambda_0 = 0), "lambda_0")
  expect_error(simu_db_kernel(mu_random = TRUE, lambda_0 = c(1, 2)), "lambda_0")
})

# -- chol_inv_jitter_diag ------------------------------------------------------

test_that("chol_inv_jitter_diag produces a valid, symmetric, PD matrix from a constant raw matrix", {
  ker <- make_kernel(hp = c(4, 5))
  input_mat <- matrix(rep(10, 4), ncol = 1)
  raw_cov <- 3 * keRnel::evaluate(ker, input_mat, input_mat)
  jittered_cov <- BayesOmics:::chol_inv_jitter_diag(raw_cov, 1e-6)
  expect_equal(dim(jittered_cov), c(4, 4))
  expect_true(isSymmetric(jittered_cov))
  expect_no_error(chol(jittered_cov))
  expect_equal(unname(raw_cov[1, 1]), 3 * 4, tolerance = 1e-8)
})

test_that("chol_inv_jitter_diag warns when a large jitter (relative to pen_diag) was needed", {
  mat <- diag(c(-50, 5, 5))
  expect_warning(BayesOmics:::chol_inv_jitter_diag(mat, pen_diag = 1e-6), "ill-conditioned")
})

test_that("chol_inv_jitter_diag does not warn when no/little jitter was needed", {
  mat <- diag(c(4, 3, 2))
  expect_warning(BayesOmics:::chol_inv_jitter_diag(mat, pen_diag = 1e-6), NA)
})

test_that("chol_inv_jitter_diag stops with an informative error instead of recursing forever", {
  mat <- matrix(NaN, 2, 2)
  expect_error(BayesOmics:::chol_inv_jitter_diag(mat, pen_diag = 1e-6, max_tries = 5),
               "could not be made positive-definite")
})

test_that("chol_inv_jitter_diag returns the matrix unchanged when pen_diag = 0 and already PD", {
  mat <- diag(2) * 4
  expect_equal(BayesOmics:::chol_inv_jitter_diag(mat, pen_diag = 0), mat)
})

# -- simu_db_kernel: nb_sample, labels, integer inputs -------------------------

test_that("simu_db_kernel: scalar nb_sample expands to all groups", {
  d <- simu_db_kernel(nb_group = 3, nb_sample = 4, nb_position = 2, kernel = make_kernel())
  expect_equal(as.vector(table(d$Group)), rep(4 * 2, 3))
})

test_that("simu_db_kernel: vector nb_sample sets per-group replicate counts", {
  d <- simu_db_kernel(nb_group = 2, nb_sample = c(3, 15), nb_position = 2, kernel = make_kernel())
  n <- tapply(d$Sample, d$Group, function(s) length(unique(s)))
  expect_equal(as.vector(n), c(3, 15))
})

test_that("simu_db_kernel: nb_sample vector of wrong length or non-integer errors", {
  expect_error(simu_db_kernel(nb_group = 2, nb_sample = c(1, 2, 3)), "length 'nb_group'")
  expect_error(simu_db_kernel(nb_group = 2, nb_sample = c(1.5, 2)), "positive integer")
})

test_that("simu_db_kernel: group_labels sets Group column values and the mu_true labels", {
  d <- simu_db_kernel(nb_group = 2, group_labels = c("Control", "Treatment"))
  expect_setequal(unique(d$Group), c("Control", "Treatment"))
  expect_setequal(unique(attr(d, "mu_true")$Group), c("Control", "Treatment"))
})

test_that("simu_db_kernel: group_labels of wrong length or duplicated errors", {
  expect_error(simu_db_kernel(nb_group = 2, group_labels = "A"), "length 'nb_group'")
  expect_error(simu_db_kernel(nb_group = 2, group_labels = c("A", "A")), "unique")
})

test_that("simu_db_kernel: integer_input = TRUE produces distinct integer-valued Input", {
  d <- simu_db_kernel(nb_position = 6, integer_input = TRUE, range_input = c(0, 20))
  expect_equal(d$Input, round(d$Input))
  expect_equal(length(unique(d$Input)), 6)
})

test_that("simu_db_kernel: input_grid = TRUE produces a regular integer grid, per input", {
  d <- simu_db_kernel(nb_position = 5, integer_input = TRUE, input_grid = TRUE, range_input = c(0, 100))
  expect_equal(sort(unique(d$Input)), c(0, 25, 50, 75, 100))
  d2 <- simu_db_kernel(nb_position = 3, nb_input = 2, integer_input = TRUE, input_grid = TRUE,
                       range_input = list(c(0, 10), c(0, 100)))
  expect_equal(sort(unique(d2$Input_1)), c(0, 5, 10))
  expect_equal(sort(unique(d2$Input_2)), c(0, 50, 100))
})

test_that("simu_db_kernel: integer_input errors when range too small", {
  expect_error(simu_db_kernel(nb_position = 10, integer_input = TRUE, range_input = c(0, 3)), "distinct")
  expect_error(simu_db_kernel(nb_position = 10, integer_input = TRUE, input_grid = TRUE,
                              range_input = c(0, 3)), "regular grid")
})

test_that("simu_db_kernel validates integer_input and input_grid", {
  expect_error(simu_db_kernel(integer_input = NA), "integer_input")
  expect_error(simu_db_kernel(input_grid = "a"), "input_grid")
})
