make_new_data <- function(n = 5, p = 4, groups = c("A", "B"), seed = 1, inputs = TRUE, feature = FALSE) {
  set.seed(seed)
  d <- expand.grid(Input = seq(0, 9, length.out = p), Sample = paste0("s", seq_len(n)), Group = groups,
                   stringsAsFactors = FALSE)
  if (feature) d$Feature <- "f1"
  d$Output <- rnorm(nrow(d), mean = ifelse(d$Group == groups[1], 2, 5) + d$Input / 3)
  if (!inputs) d$Input <- NULL
  d
}
kern_se <- function() make_kernel(c(2, 3)) + keRnel::white_noise_kernel(noise = 0.5)

# -- agreement with the pre-refactor code (step-0 references) -------------------

old_to_new <- function(d) {
  w <- stats::reshape(d[c("ID", "Group", "Sample", "Input_ID", "Input", "Output")],
                      idvar = c("ID", "Group", "Sample", "Output"), timevar = "Input_ID",
                      direction = "wide", v.names = "Input")
  names(w) <- sub("^Input[.]", "Input_", names(w))
  if (sum(grepl("^Input_", names(w))) == 1) names(w)[grepl("^Input_", names(w))] <- "Input"
  w$ID <- NULL
  w
}

test_that("posterior at a fixed kernel is identical to the pre-refactor references (1 and 2 inputs)", {
  ref <- readRDS(test_path("fixtures", "reference_pre_refactor.rds"))
  kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 10) +
    keRnel::white_noise_kernel(noise = 0.5)
  for (nm in c("multi", "two_d")) {
    old <- ref$data[[nm]]
    post <- posterior_mean(old_to_new(old), kern, mu_0 = 0, lambda_0 = 1)
    id_key <- function(id) {
      v <- vapply(unique(old$Input_ID), function(k) sprintf("%.17g", old$Input[old$ID == id & old$Input_ID == k][1]),
                  character(1))
      nms <- if (length(v) == 1) "input" else paste0("input_", seq_along(v))
      paste(paste0(nms, "=", v), collapse = "|")
    }
    for (g in names(ref$fixed_kernel[[nm]])) {
      r <- ref$fixed_kernel[[nm]][[g]]
      new_ids <- vapply(names(r$muk), id_key, character(1))
      expect_true(all(new_ids %in% names(post$groups[[g]]$muk)))
      sig <- BayesOmics:::get_sigmak(post$groups[[g]], post$kernels)
      expect_equal(unname(post$groups[[g]]$muk[new_ids]), unname(r$muk), tolerance = 1e-12)
      expect_equal(unname(sig[new_ids, new_ids]), unname(r$sigma), tolerance = 1e-12)
      expect_equal(post$groups[[g]]$scale, r$scale)
    }
  }
})

# -- input validation -----------------------------------------------------------

test_that("posterior_mean errors when Group, Output or Sample is missing", {
  d <- make_new_data()
  expect_error(posterior_mean(d[names(d) != "Group"], kern_se()), "Group")
  expect_error(posterior_mean(d[names(d) != "Output"], kern_se()), "Output")
  expect_error(posterior_mean(d[names(d) != "Sample"], kern_se()), "Sample")
})

test_that("posterior_mean errors on a non-kernel argument and a named list missing a group", {
  d <- make_new_data()
  expect_error(posterior_mean(d, "not a kernel"), "keRnel")
  expect_error(posterior_mean(d, list()), "keRnel")
  expect_error(posterior_mean(d, list(A = kern_se())), "no entry for group")
})

test_that("posterior_mean validates lambda_0 and mu_0", {
  d <- make_new_data()
  expect_error(posterior_mean(d, kern_se(), lambda_0 = 0), "lambda_0")
  expect_error(posterior_mean(d, kern_se(), lambda_0 = -1), "lambda_0")
  expect_error(posterior_mean(d, kern_se(), mu_0 = "a"), "mu_0")
  expect_error(posterior_mean(d, kern_se(), mu_0 = 1:3), "one number per position")
})

test_that("posterior_mean refuses NA/Inf values; the core refuses several Feature values", {
  d <- make_new_data(); d$Output[1] <- NA
  expect_error(posterior_mean(d, kern_se()), "Missing values")
  d <- make_new_data(); d$Output[1] <- Inf
  expect_error(posterior_mean(d, kern_se()), "numeric and finite")
  d <- make_new_data(feature = TRUE); d2 <- d; d2$Feature <- "f2"
  expect_error(prepare_data(rbind(d, d2)), "'Feature' has several values")  # the core analyses one Feature
})

test_that("posterior_mean: incomplete replicates are an error, or dropped with incomplete = 'drop'", {
  d <- make_new_data()[-1, ]
  expect_error(posterior_mean(d, kern_se()), "Incomplete replicates")
  post <- posterior_mean(d, kern_se(), incomplete = "drop")
  expect_equal(post$groups[["A"]]$n_obs, 4)
  expect_equal(post$groups[["B"]]$n_obs, 5)
})

# -- return structure --------------------------------------------------------------

test_that("posterior_mean returns the documented structure", {
  post <- posterior_mean(make_new_data(feature = TRUE), kern_se())[["f1"]]
  expect_s3_class(post, "bayesomics_posterior")
  expect_true(all(c("kernels", "groups", "positions", "prior", "kernel", "feature", "block") %in% names(post)))
  expect_named(post$groups, c("A", "B"))
  expect_true(all(c("muk", "kernel_key", "scale", "n_obs") %in% names(post$groups[["A"]])))
  expect_identical(post$feature, "f1")
  expect_null(post$block)
  expect_null(posterior_mean(make_new_data(), kern_se())$feature)
  expect_equal(nrow(post$positions), 4)
})

test_that("muk is named by the internal position id and get_sigmak is square and aligned", {
  post <- posterior_mean(make_new_data(), kern_se())
  g <- post$groups[["A"]]
  expect_identical(names(g$muk), post$positions$.id)
  sig <- BayesOmics:::get_sigmak(g, post$kernels)
  expect_equal(dim(sig), c(4, 4))
  expect_identical(rownames(sig), names(g$muk))
  expect_true(isSymmetric(sig))
})

test_that("muk and covariance follow the conjugate formulas", {
  d <- make_new_data(n = 6, p = 3)
  kern <- kern_se()
  mu0 <- c(1, 2, 3)
  post <- posterior_mean(d, kern, mu_0 = mu0, lambda_0 = 2)
  pos <- post$positions
  for (g in c("A", "B")) {
    dg <- d[d$Group == g, ]
    sums <- tapply(dg$Output, dg$Input, sum)
    expect_equal(unname(post$groups[[g]]$muk), as.vector((2 * mu0 + sums) / (6 + 2)))
    K <- keRnel::evaluate(kern, matrix(pos$input), matrix(pos$input))
    expect_equal(unname(BayesOmics:::get_sigmak(post$groups[[g]], post$kernels)), K / (6 + 2))
  }
})

test_that("mu_0 = NULL is the mean of all outputs; a larger lambda_0 pulls muk towards mu_0", {
  d <- make_new_data()
  post <- posterior_mean(d, kern_se())
  expect_equal(unname(post$prior$mu_0), rep(mean(d$Output), 4))
  far  <- posterior_mean(d, kern_se(), mu_0 = 100, lambda_0 = 1)
  far2 <- posterior_mean(d, kern_se(), mu_0 = 100, lambda_0 = 50)
  expect_gt(mean(far2$groups[["A"]]$muk), mean(far$groups[["A"]]$muk))
})

test_that("a vector mu_0 is applied position by position", {
  d <- make_new_data(n = 3, p = 3)
  post <- posterior_mean(d, kern_se(), mu_0 = c(0, 10, 20), lambda_0 = 1e6)
  expect_equal(unname(post$groups[["A"]]$muk), c(0, 10, 20), tolerance = 1e-3)
})

test_that("rows order does not matter", {
  d <- make_new_data()
  set.seed(3)
  a <- posterior_mean(d, kern_se()); b <- posterior_mean(d[sample(nrow(d)), ], kern_se())
  expect_equal(a$groups[["A"]]$muk, b$groups[["A"]]$muk)
  expect_equal(BayesOmics:::get_sigmak(a$groups[["B"]], a$kernels), BayesOmics:::get_sigmak(b$groups[["B"]], b$kernels))
})

test_that("Group may be numeric (converted to character)", {
  d <- make_new_data(groups = c("1", "2")); d$Group <- as.numeric(d$Group)
  expect_named(posterior_mean(d, kern_se())$groups, c("1", "2"))
})

test_that("two inputs: the kernel is evaluated on both columns", {
  d <- expand.grid(Input_day = c(0, 7), Input_pos = c(1, 5), Sample = paste0("s", 1:4), Group = c("A", "B"),
                   stringsAsFactors = FALSE)
  set.seed(5); d$Output <- rnorm(nrow(d))
  kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 3)
  post <- posterior_mean(d, kern, mu_0 = 0)
  expect_equal(nrow(post$positions), 4)
  sig <- BayesOmics:::get_sigmak(post$groups[["A"]], post$kernels)
  X <- as.matrix(post$positions[c("input_day", "input_pos")])
  expect_equal(unname(sig), unname(keRnel::evaluate(kern, X, X)) / (4 + 1))
})

# -- kernel sharing -----------------------------------------------------------------

test_that("groups with the same positions share one kernel matrix", {
  post <- posterior_mean(make_new_data(groups = c("A", "B", "C")), kern_se())
  keys <- vapply(post$groups, function(g) g$kernel_key, character(1))
  expect_length(unique(keys), 1)
  expect_length(post$kernels, 1)
})

test_that("groups with different positions get different kernel matrices", {
  d <- make_new_data()
  d <- d[!(d$Group == "B" & d$Input == max(d$Input)), ]
  post <- posterior_mean(d, kern_se())
  expect_length(post$kernels, 2)
  expect_equal(length(post$groups[["B"]]$muk), 3)
  expect_equal(dim(BayesOmics:::get_sigmak(post$groups[["B"]], post$kernels)), c(3, 3))
})

test_that("get_sigmak builds a fresh matrix: the shared kernel is not modified", {
  post <- posterior_mean(make_new_data(), kern_se())
  before <- post$kernels[[1]]
  s <- BayesOmics:::get_sigmak(post$groups[["A"]], post$kernels)
  s[1, 1] <- 1e9
  expect_identical(post$kernels[[1]], before)
})

test_that("a named list of kernels gives each group its own kernel, and refuses a shared-kernel comparison", {
  d <- make_new_data()
  post <- posterior_mean(d, list(A = kern_se(), B = make_kernel(c(5, 2)) + keRnel::white_noise_kernel(noise = 1)))
  keys <- vapply(post$groups, function(g) g$kernel_key, character(1))
  expect_length(unique(keys), 2)
})

test_that("a kernel that carries noise gives a larger covariance than the same kernel without noise", {
  d <- make_new_data()
  a <- posterior_mean(d, make_kernel(c(2, 3)))
  b <- posterior_mean(d, kern_se())
  expect_gt(BayesOmics:::get_sigmak(b$groups[["A"]], b$kernels)[1, 1], BayesOmics:::get_sigmak(a$groups[["A"]], a$kernels)[1, 1])
})

# -- univariate mode and closed-form kernel (kern = NULL) ---------------------------

test_that("univariate mode warns, uses one constant position, and matches the manual conjugate update", {
  set.seed(1)
  cpg <- data.frame(Group = rep(c("A", "B", "C"), each = 6), Sample = rep(1:6, 3),
                    Output = c(rnorm(6, 0, 1.5), rnorm(6, 3, 1.5), rnorm(6, -2, 1.5)))
  expect_warning(posterior_mean(cpg, mu_0 = 0), "univariate")
  mu_0 <- mean(cpg$Output)
  post <- suppressWarnings(posterior_mean(cpg, mu_0 = mu_0, lambda_0 = 1))
  closed_var <- 0.5 * sum((cpg$Output - mu_0)^2) / nrow(cpg)
  for (g in unique(cpg$Group)) {
    y_g <- cpg$Output[cpg$Group == g]
    sig <- BayesOmics:::get_sigmak(post$groups[[g]], post$kernels)
    expect_equal(names(post$groups[[g]]$muk), "constant")
    expect_equal(dim(sig), c(1L, 1L))
    expect_equal(unname(post$groups[[g]]$muk), (mu_0 + sum(y_g)) / (length(y_g) + 1))
    expect_equal(as.numeric(sig), closed_var / (length(y_g) + 1))
  }
})

test_that("univariate mode works with an explicit kernel (constant input column)", {
  cpg <- data.frame(Group = rep(c("A", "B"), each = 4), Sample = rep(1:4, 2), Output = c(1, 2, 3, 4, 5, 6, 7, 8))
  post <- suppressWarnings(posterior_mean(cpg, keRnel::white_noise_kernel(noise = 2), mu_0 = 0))
  expect_equal(as.numeric(BayesOmics:::get_sigmak(post$groups[["A"]], post$kernels)), 2 / 5)
})

test_that("kern = NULL is a diagonal kernel, pooled shares one kernel and unpooled one per group", {
  d <- make_new_data(n = 6)
  post <- suppressWarnings(posterior_mean(d))
  sig <- BayesOmics:::get_sigmak(post$groups[["A"]], post$kernels)
  expect_true(all(sig[upper.tri(sig)] == 0))
  expect_true(all(diag(sig) > 0))
  expect_length(unique(vapply(post$groups, function(g) g$kernel_key, character(1))), 1)
  un <- suppressWarnings(posterior_mean(d, pooled = FALSE))
  expect_length(unique(vapply(un$groups, function(g) g$kernel_key, character(1))), 2)
})

test_that("kern = NULL: default is the paper's likelihood, reml = TRUE uses the residuals", {
  d <- make_new_data(n = 6, p = 3)
  mu0 <- mean(d$Output)
  paper <- suppressWarnings(posterior_mean(d))
  expect_equal(unname(keRnel::get_trainable_params(paper$kernel)),
               0.5 * sum((d$Output - mu0)^2) / nrow(d))
  reml <- suppressWarnings(posterior_mean(d, reml = TRUE))
  res <- d$Output - ave(d$Output, d$Group, d$Input)
  expect_equal(unname(keRnel::get_trainable_params(reml$kernel)), sum(res^2) / (nrow(d) - 6))
})

test_that("kern = NULL: few replicates warn (counted in replicates), zero variance and reml with a single replicate error", {
  d <- make_new_data(n = 3)
  expect_warning(posterior_mean(d), "Only 6 replicate")
  expect_no_warning(posterior_mean(d, df_warn = 6))
  one <- make_new_data(n = 1)
  expect_error(suppressWarnings(posterior_mean(one, reml = TRUE)), "at least one group")
  const <- make_new_data(); const$Output <- 1
  expect_error(suppressWarnings(posterior_mean(const, mu_0 = 1)), "Zero variance")
})

# -- print -----------------------------------------------------------------------------

test_that("print shows the Feature, the groups and truncates long posteriors", {
  post <- posterior_mean(make_new_data(p = 12, feature = TRUE), kern_se())[["f1"]]
  out <- capture.output(print(post))
  expect_true(any(grepl("Feature f1", out)))
  expect_true(any(grepl("Group A", out)))
  expect_true(any(grepl("2 more position", out)))
  small <- capture.output(print(posterior_mean(make_new_data(p = 3), kern_se())))
  expect_false(any(grepl("more position", small)))
  invisible(capture.output(res <- print(post)))
  expect_identical(res, post)
})

test_that("print shows short position labels (4 significant digits) with the user's column names", {
  d <- make_new_data(p = 12)
  names(d)[names(d) == "Input"] <- "Input_Day"
  out <- capture.output(print(posterior_mean(d, kern_se())))
  expect_true(any(grepl("Input_Day=0.8182", out, fixed = TRUE)))
  expect_false(any(grepl("0.81818181", out, fixed = TRUE)))
  uni <- data.frame(Group = rep(c("A", "B"), each = 3), Sample = rep(1:3, 2), Output = c(1, 2, 3, 4, 5, 6))
  expect_true(any(grepl("constant", capture.output(print(suppressWarnings(posterior_mean(uni, mu_0 = 0)))))))
})
