# Fixes from the ultrareview of the Feature / Block refactor.

kern_r <- function() keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 10) +
  keRnel::white_noise_kernel(noise = 1)

make_set <- function(nb_group = 3, nb_feature = 2) {
  set.seed(3)
  posterior_mean(simu_db(nb_feature = nb_feature, nb_position = 6, nb_group = nb_group, nb_sample = 6,
                         diff_group = 2), kern_r())
}

test_that("get_sigmak() is exported and returns the covariance of a group", {
  expect_true("get_sigmak" %in% getNamespaceExports("BayesOmics"))
  p <- make_set(2)[["Feature_1"]]
  S <- get_sigmak(p$groups[[1]], p$kernels)
  expect_equal(dim(S), c(6, 6))
  expect_equal(S, t(S))
})

test_that("the Balance of a pair of identical groups is 1 for an even number of positions", {
  d <- 6
  db <- data.frame(Group1 = "A", Group2 = "B", Nb_position = 0:d, Proba = dbinom(0:d, d, 0.5))
  db$Cumul_proba <- cumsum(db$Proba)
  gg <- build_multi_diff_heatmap(list(Diff_proba = db), c("A", "B"))
  expect_equal(gg$data$Balance[gg$data$Group1 == "A" & gg$data$Group2 == "B"], 1)
  # odd number of positions: unchanged behaviour
  d <- 5
  db <- data.frame(Group1 = "A", Group2 = "B", Nb_position = 0:d, Proba = dbinom(0:d, d, 0.5))
  db$Cumul_proba <- cumsum(db$Proba)
  gg <- build_multi_diff_heatmap(list(Diff_proba = db), c("A", "B"))
  expect_equal(gg$data$Balance[gg$data$Group1 == "A" & gg$data$Group2 == "B"], 1)
  # one-sided stays 0
  db <- data.frame(Group1 = "A", Group2 = "B", Nb_position = 0:6, Proba = c(1, rep(0, 6)))
  db$Cumul_proba <- cumsum(db$Proba)
  gg <- build_multi_diff_heatmap(list(Diff_proba = db), c("A", "B"))
  expect_equal(gg$data$Balance[gg$data$Group1 == "A" & gg$data$Group2 == "B"], 0)
})

test_that("fit_kernel stops at once on a kern that cannot be fitted, with or without a Feature column", {
  d <- simu_db(nb_feature = 2, nb_position = 5, nb_sample = 6)
  k <- kern_r()
  expect_error(fit_kernel(d, list(A = k, B = k)), "cannot be fitted again")
  fit <- fit_kernel(d, k)
  expect_error(fit_kernel(d, fit), "cannot be fitted again")
  expect_error(fit_kernel(d[d$Feature == "Feature_1", names(d) != "Feature"], list(A = k)), "'kern' must be NULL")
  d$Block <- rep(c("a", "b", "a", "b", "a")[seq_len(5)], length.out = nrow(d))
  expect_error(fit_kernel(d[names(d) != "Feature"], fit), "cannot be fitted again")
  # posterior_mean still accepts fitted kernels and per-group lists
  expect_no_error(posterior_mean(simu_db(nb_feature = 2, nb_position = 5, nb_sample = 6), fit))
})

test_that("compute_group_diff_samples checks the metric before the Feature loop", {
  set.seed(4)
  dr <- sample_posterior(make_set(2), 30)
  expect_true("Feature" %in% names(dr))
  expect_error(compute_group_diff_samples(dr, wasserstein_metric()), "sample_metric")
  expect_error(compute_group_diff_samples(dr[dr$Feature == "Feature_1", ], "x"), "sample_metric")
})

test_that("repeated log messages are kept once, with their number", {
  lg <- build_log(list(run_logged("f", function(note) {
    for (i in 1:50) note("warning", paste0("jitter of ", i * 1e-5, " needed"))
    note("warning", "something else")
    note("error", "boom", "blk")
    1
  })))
  expect_equal(nrow(lg), 3)
  expect_equal(lg$message[1], "jitter of 1e-05 needed [50 times]")
  expect_identical(lg$type, c("warning", "warning", "error"))
  expect_identical(lg$Block[3], "blk")
  expect_identical(lg$Feature, rep("f", 3))
  expect_equal(nrow(build_log(list(run_logged("f", function(note) 1)))), 0)
  # warnings raised by the code itself go through the same path
  r <- run_logged("g", function(note) { for (i in 1:20) warning(paste("w", i)); 2 })
  log <- build_log(list(r))
  expect_equal(nrow(log), 1)
  expect_match(log$message, "\\[20 times\\]")
  expect_equal(r$result, 2)
})

test_that("paired_draws gives the same matrices from precomputed ones", {
  set.seed(5)
  dr <- sample_posterior(make_set(3, 1)[["Feature_1"]], 20)
  mats <- stats::setNames(lapply(c("1", "2", "3"), function(g) draws_matrix(dr, g)), c("1", "2", "3"))
  expect_equal(paired_draws(dr, "1", "3", mats), paired_draws(dr, "1", "3"))
  # the error still names the positions
  dr2 <- dr[!(dr$Group == "3" & dr$Input == min(dr$Input)), ]
  expect_error(paired_draws(dr2, "1", "3"), "do not share the same positions")
})

test_that("the draws columns are checked by one helper", {
  expect_error(check_draws_columns(data.frame(Group = "a")), "Iter, Draw.*sample_posterior")
  expect_invisible(check_draws_columns(data.frame(Group = "a", Iter = 1, Draw = 0)))
  expect_error(compute_multi_diff(data.frame(Group = "a")), "sample_posterior")
  expect_error(compute_group_diff_samples(data.frame(Group = "a"), energy_metric()), "sample_posterior")
})
