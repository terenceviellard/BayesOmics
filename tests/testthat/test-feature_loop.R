kern_f <- function() make_kernel() + keRnel::white_noise_kernel(noise = 0.5)

feats <- function(nb_feature = 3, nb_group = 2, nb_sample = 6, nb_position = 5, seed = 1) {
  set.seed(seed)
  simu_db(nb_feature = nb_feature, nb_position = nb_position, nb_group = nb_group, nb_sample = nb_sample)
}
one <- function(d, f) {
  x <- d[d$Feature == f, ]
  x$Feature <- NULL
  x
}

blocked_for_loop <- function() {
  d <- feats(nb_feature = 2, nb_sample = 5)
  d$Block <- NA_character_
  for (f in unique(d$Feature)) {
    i <- d$Feature == f
    d$Block[i] <- ifelse(d$Input[i] <= sort(unique(d$Input[i]))[3], "exon1", "exon2")
  }
  d
}
# -- the loop is the analyses done one by one ---------------------------------------------------

test_that("with a Feature column posterior_mean returns an object indexed by Feature, even for one value", {
  d <- feats()
  post <- posterior_mean(d, kern_f())
  expect_s3_class(post, "bayesomics_posterior_set")
  expect_named(post, c("Feature_1", "Feature_2", "Feature_3"))
  expect_s3_class(post[["Feature_2"]], "bayesomics_posterior")
  expect_length(posterior_mean(feats(nb_feature = 1), kern_f()), 1)
  expect_s3_class(posterior_mean(feats(nb_feature = 1), kern_f()), "bayesomics_posterior_set")
})

test_that("without a Feature column nothing changes: an ordinary posterior", {
  expect_s3_class(posterior_mean(one(feats(), "Feature_1"), kern_f()), "bayesomics_posterior")
})

test_that("each Feature's posterior equals the analysis of that Feature alone", {
  d <- feats()
  post <- posterior_mean(d, kern_f())
  for (f in c("Feature_1", "Feature_3")) {
    alone <- posterior_mean(one(d, f), kern_f())
    expect_equal(post[[f]]$groups, alone$groups)
    expect_equal(post[[f]]$kernels, alone$kernels)
    expect_identical(post[[f]]$feature, f)
  }
})

test_that("mu_0 = NULL is the mean of each Feature, a number is shared, both reach post$prior", {
  d <- feats()
  post <- posterior_mean(d, kern_f())
  expect_equal(post$prior$mu_0, vapply(c("Feature_1", "Feature_2", "Feature_3"), function(f) mean(d$Output[d$Feature == f]), 0),
               ignore_attr = TRUE)
  expect_equal(post$prior$lambda_0, c(1, 1, 1))
  post5 <- posterior_mean(d, kern_f(), mu_0 = 5, lambda_0 = 2)
  expect_equal(post5$prior$mu_0, c(5, 5, 5))
  expect_equal(post5$prior$lambda_0, c(2, 2, 2))
})

test_that("mu_0 per position is refused with several Features but accepted with one", {
  d <- feats()
  expect_error(posterior_mean(d, kern_f(), mu_0 = rep(1, 5)), "several Features.*mu_0")
  expect_error(fit_kernel(d, kern_f(), mu_0 = rep(1, 5)), "several Features.*mu_0")
  expect_no_error(posterior_mean(feats(nb_feature = 1), kern_f(), mu_0 = rep(1, 5)))
})

test_that("the Feature column is found whatever its case, and kept as the user spells it", {
  d <- feats(); names(d)[names(d) == "Feature"] <- "feature"
  post <- posterior_mean(d, kern_f())
  expect_named(post, c("Feature_1", "Feature_2", "Feature_3"))
  expect_identical(attr(post, "feature_column"), "feature")
})

test_that("a missing Feature value is an error, not a Feature called NA", {
  d <- feats(); d$Feature[1] <- NA
  expect_error(posterior_mean(d, kern_f()), "Missing values.*Feature")
})

# -- fit_kernel loop -------------------------------------------------------------------------------

test_that("fit_kernel loops over the Features and each kernel equals the fit of that Feature alone", {
  d <- feats()
  fit <- fit_kernel(d, kern_f())
  expect_s3_class(fit, "bayesomics_fit_set")
  expect_named(fit, c("Feature_1", "Feature_2", "Feature_3"))
  alone <- fit_kernel(one(d, "Feature_2"), kern_f())
  expect_equal(keRnel::get_free_params(fit[["Feature_2"]]), keRnel::get_free_params(alone))
})

test_that("fit$table: one row per Feature, one column per hyperparameter, converged; Group when pooled = FALSE", {
  d <- feats()
  tab <- fit_kernel(d, kern_f())$table
  expect_equal(nrow(tab), 3)
  expect_true(all(c("Feature", "variance", "length_scale", "noise", "converged") %in% names(tab)))
  expect_false("Group" %in% names(tab))
  expect_true(all(tab$converged))
  expect_equal(tab$variance[2], unname(keRnel::get_trainable_params(fit_kernel(d, kern_f())[["Feature_2"]])["variance"]))
  tab2 <- fit_kernel(d, kern_f(), pooled = FALSE)$table
  expect_equal(nrow(tab2), 6)
  expect_true("Group" %in% names(tab2))
})

test_that("closed-form fit has a noise column and no convergence flag", {
  tab <- fit_kernel(feats())$table
  expect_named(tab, c("Feature", "Block", "noise", "converged"))
  expect_true(all(is.na(tab$converged)))
})

test_that("posterior_mean(data, fit) uses each Feature's own kernel", {
  d <- feats()
  fit  <- fit_kernel(d, kern_f())
  post <- posterior_mean(d, fit)
  alone <- posterior_mean(one(d, "Feature_3"), fit[["Feature_3"]])
  expect_equal(post[["Feature_3"]]$kernels, alone$kernels)
  expect_false(isTRUE(all.equal(post[["Feature_1"]]$kernels[[1]], post[["Feature_3"]]$kernels[[1]])))
})

test_that("a fit on several Features cannot be used on data without a Feature column", {
  d <- feats()
  expect_error(posterior_mean(one(d, "Feature_1"), fit_kernel(d, kern_f())), "no Feature column")
})

# -- failures and warnings go to the log -------------------------------------------------------

zero_var <- function() {
  d <- feats()
  d$Output[d$Feature == "Feature_2"] <- 3
  d
}

test_that("a failing Feature is logged, absent from the result, and the others are computed", {
  post <- posterior_mean(zero_var())
  expect_named(post, c("Feature_1", "Feature_3"))
  lg <- post$log
  expect_named(lg, c("Feature", "Block", "type", "message"))
  expect_equal(nrow(lg), 1)
  expect_identical(lg$Feature, "Feature_2")
  expect_identical(lg$type, "error")
  expect_match(lg$message, "variance|replicate", ignore.case = TRUE)
  expect_equal(post$features, c("Feature_1", "Feature_2", "Feature_3"))
  expect_equal(nrow(post$prior), 2)
})

test_that("a Feature with incomplete replicates fails in the loop (error) or is trimmed (drop)", {
  d <- feats()
  d <- d[!(d$Feature == "Feature_1" & d$Group == "1" & d$Sample == 1 & d$Input == sort(unique(d$Input[d$Feature == "Feature_1"]))[1]), ]
  post <- posterior_mean(d, kern_f())
  expect_named(post, c("Feature_2", "Feature_3"))
  expect_match(post$log$message, "Incomplete replicates")
  dropped <- posterior_mean(d, kern_f(), incomplete = "drop")
  expect_length(dropped, 3)
  expect_match(dropped$log$message, "1 incomplete replicate\\(s\\) dropped")
  expect_identical(dropped$log$type, "warning")
})

test_that("warnings of the core are recorded in the log instead of being printed", {
  d <- feats(nb_sample = 3)
  expect_no_warning(post <- posterior_mean(d))
  expect_equal(sum(post$log$type == "warning"), 3)
  expect_match(post$log$message[1], "replicates")
  expect_no_warning(fit <- fit_kernel(d))
  expect_equal(sum(fit$log$type == "warning"), 3)
})

test_that("a Feature whose fit failed has no kernel: its posterior fails with a message, others go on", {
  d <- zero_var()
  fit <- fit_kernel(d)
  expect_named(fit, c("Feature_1", "Feature_3"))
  post <- posterior_mean(d, fit)
  expect_named(post, c("Feature_1", "Feature_3"))
  expect_equal(sum(post$log$type == "error"), 1)
  expect_match(post$log$message[post$log$type == "error"], "no fitted kernel")
})

test_that("a wrong argument stops the call before the loop, it is not logged once per Feature", {
  d <- feats()
  expect_error(posterior_mean(d, "not a kernel"), "keRnel")
  expect_error(posterior_mean(d, list()), "keRnel")
  expect_error(posterior_mean(d, kern_f(), lambda_0 = 0), "lambda_0")
  expect_error(posterior_mean(d, kern_f(), mu_0 = "a"), "mu_0")
  expect_error(fit_kernel(d, "not a kernel"), "keRnel")
  expect_error(fit_kernel(d, kern_f(), lambda_0 = -1), "lambda_0")
})

test_that("missing required columns stop the call, they are not a per-Feature failure", {
  d <- feats(); d$Output <- NULL
  expect_error(posterior_mean(d, kern_f()), "Output")
})

test_that("when every Feature fails the result is empty, a warning points to the log", {
  d <- feats(); d$Output <- 1
  expect_warning(post <- posterior_mean(d), "failed for every Feature")
  expect_warning(fit_kernel(d), "failed for every Feature")
  expect_length(post, 0)
  expect_equal(nrow(post$log), 3)
  expect_equal(nrow(post$prior), 0)
  expect_output(print(post), "3 Feature\\(s\\)")
})

# -- access and printing --------------------------------------------------------------------------

test_that("$ gives log, prior and features; [[ always gives the Feature, even one called 'log'", {
  d <- feats(nb_feature = 2); d$Feature[d$Feature == "Feature_2"] <- "log"
  post <- posterior_mean(d, kern_f())
  expect_s3_class(post$log, "data.frame")
  expect_s3_class(post[["log"]], "bayesomics_posterior")
  expect_s3_class(post$Feature_1, "bayesomics_posterior")
})

test_that("print of the posteriors: header, one row per Feature, status, log line", {
  out <- capture.output(res <- print(posterior_mean(zero_var())))
  expect_match(out[1], "3 Feature\\(s\\), 2 group\\(s\\), input: Input")
  expect_true(any(grepl("Feature_2 .*failed", out)))
  expect_true(any(grepl("Feature_1 .* ok", out)))
  expect_match(out[length(out)], "log: 1 error\\(s\\)  ->  post\\$log")
  expect_s3_class(res, "bayesomics_posterior_set")
})

test_that("print of the fit: table without Block, converged, log line", {
  out <- capture.output(print(fit_kernel(feats(), kern_f())))
  expect_match(out[1], "3 of 3 Feature\\(s\\) fitted")
  expect_true(any(grepl("variance", out)))
  expect_false(any(grepl("Block", out)))
  expect_match(out[length(out)], "log: empty")
})

# -- draws of every Feature --------------------------------------------------------------------------

test_that("sample_posterior on a set stacks the draws of every Feature in one table with the Feature column", {
  post <- posterior_mean(feats(), kern_f())
  set.seed(5); dr <- sample_posterior(post, 20)
  expect_named(dr, c("Feature", "Group", "Input", "Iter", "Draw"))
  expect_equal(nrow(dr), 3 * 2 * 5 * 20)
  expect_identical(unique(dr$Feature), c("Feature_1", "Feature_2", "Feature_3"))
  set.seed(5)
  parts <- lapply(c("Feature_1", "Feature_2", "Feature_3"), function(f) sample_posterior(post[[f]], 20))
  expect_equal(dr, do.call(rbind, parts), ignore_attr = TRUE)
})

test_that("sample_posterior refuses an empty set and a wrong object", {
  d <- feats(); d$Output <- 1
  post <- suppressWarnings(posterior_mean(d))
  expect_error(sample_posterior(post), "every Feature failed")
  expect_error(sample_posterior(list()), "posterior_mean")
})

# -- comparisons of every Feature --------------------------------------------------------------------

test_that("group_diff on a set: one matrix per Feature, equal to the single analyses, with the metric", {
  post <- posterior_mean(feats(), kern_f())
  gd <- group_diff(post)
  expect_s3_class(gd, "bayesomics_diff_set")
  expect_named(gd, c("Feature_1", "Feature_2", "Feature_3"))
  for (f in names(gd)) expect_equal(unclass(gd)[[f]], unclass(group_diff(post[[f]])), ignore_attr = TRUE)
  expect_match(gd$metric_label, "normalised_metric")
  expect_s3_class(gd$log, "data.frame")
  expect_equal(gd$features, c("Feature_1", "Feature_2", "Feature_3"))
})

test_that("compute_group_diff on a set with any metric; a bad metric stops the call", {
  post <- posterior_mean(feats(), kern_f())
  m <- compute_group_diff(post, mahalanobis_metric())
  expect_equal(unclass(m)[["Feature_2"]], compute_group_diff(post[["Feature_2"]], mahalanobis_metric()))
  expect_error(compute_group_diff(post, "x"), "distance_metric")
  expect_error(group_diff(post, "x"), "distance_metric")
  expect_equal(unclass(group_diff(post, kl_metric()))[["Feature_1"]], unclass(group_diff(post[["Feature_1"]], kl_metric())),
               ignore_attr = TRUE)
})

test_that("a group absent from a Feature gives NA in its row and column, recorded as skipped", {
  d <- feats(nb_group = 3)
  d <- d[!(d$Feature == "Feature_2" & d$Group == "3"), ]
  gd <- compute_group_diff(posterior_mean(d, kern_f()), wasserstein_metric())
  m <- unclass(gd)[["Feature_2"]]
  expect_equal(rownames(m), c("1", "2", "3"))
  expect_true(all(is.na(m["3", ])) && all(is.na(m[, "3"])))
  expect_false(anyNA(m[c("1", "2"), c("1", "2")]))
  expect_false(anyNA(unclass(gd)[["Feature_1"]]))
  expect_equal(gd$log$type, "skipped")
  expect_match(gd$log$message, "group '3' is absent")
  expect_identical(gd$log$Feature, "Feature_2")
})

test_that("a Feature missing from the posteriors is recorded as skipped in the comparison", {
  post <- posterior_mean(zero_var())
  gd <- group_diff(post)
  expect_named(gd, c("Feature_1", "Feature_3"))
  expect_identical(gd$log$Feature, "Feature_2")
  expect_match(gd$log$message, "no posterior for this Feature")
  expect_equal(gd$features, c("Feature_1", "Feature_3", "Feature_2"))
})

test_that("a Feature whose groups cannot be compared is logged and left out", {
  d <- feats(nb_group = 2)
  rows <- d$Feature == "Feature_1" & d$Group == "2" & d$Input == min(d$Input[d$Feature == "Feature_1" & d$Group == "2"])
  gd <- group_diff(posterior_mean(d[!rows, ], kern_f()))
  expect_named(gd, c("Feature_2", "Feature_3"))
  expect_identical(gd$log$Feature, "Feature_1")
  expect_identical(gd$log$type, "error")
  expect_match(gd$log$message, "do not share the same positions")
})

test_that("printing a set of comparisons: header, metric, first Features, log line", {
  gd <- group_diff(posterior_mean(feats(nb_feature = 5), kern_f()))
  out <- capture.output(res <- print(gd))
  expect_match(out[1], "5 of 5 Feature\\(s\\)")
  expect_match(out[2], "^Metric: ")
  expect_true(any(grepl("-- Feature Feature_3 --", out)))
  expect_false(any(grepl("-- Feature Feature_4 --", out)))
  expect_true(any(grepl("2 more Feature", out)))
  expect_match(out[length(out)], "log: empty")
  expect_identical(res, gd)
})

# -- draw-based comparisons by Feature -------------------------------------------------------------------

test_that("compute_multi_diff: a Feature column gives one result per Feature, even for a single Feature", {
  post <- posterior_mean(feats(), kern_f())
  set.seed(6); dr <- sample_posterior(post, 80)
  md <- compute_multi_diff(dr)
  expect_s3_class(md, "bayesomics_diff_set")
  expect_named(md, c("Feature_1", "Feature_2", "Feature_3"))
  one <- compute_multi_diff(dr[dr$Feature == "Feature_2", ])
  expect_named(one, "Feature_2")
  expect_equal(md[["Feature_2"]]$Diff_proba, one[["Feature_2"]]$Diff_proba)
  expect_equal(md[["Feature_2"]]$Diff_mean$Feature[1], "Feature_2")
})

test_that("without a Feature column the draws-based functions keep their plain results", {
  dr <- make_draws(c("G1", "G2"), n_pos = 3, n = 50)
  expect_named(compute_multi_diff(dr), c("Diff_proba", "Diff_mean"))
  expect_true(is.matrix(compute_group_diff_samples(dr, energy_metric())))
})

test_that("compute_group_diff_samples by Feature: matrices named by Feature; groups absent give NA", {
  post <- posterior_mean(feats(nb_group = 3), kern_f())
  set.seed(7); dr <- sample_posterior(post, 60)
  dr <- dr[!(dr$Feature == "Feature_3" & dr$Group == "3"), ]
  ds <- compute_group_diff_samples(dr, energy_metric())
  expect_s3_class(ds, "bayesomics_diff_set")
  expect_false(anyNA(unclass(ds)[["Feature_1"]]))
  expect_true(all(is.na(unclass(ds)[["Feature_3"]]["3", c("1", "2")])))
  expect_match(ds$log$message, "group '3' is absent")
})

test_that("plot_multi_diff refuses a result with several Features and says how to choose one", {
  post <- posterior_mean(feats(nb_group = 3), kern_f())
  set.seed(8); md <- compute_multi_diff(sample_posterior(post, 60))
  expect_error(plot_multi_diff(md), "one result per Feature.*plot_multi_diff\\(multi_diff\\[\\[\"Feature_1\"\\]\\]\\)")
  expect_no_error(print(plot_multi_diff(md[["Feature_2"]])))
})

test_that("plots take one Feature of a set's draws with feature =", {
  post <- posterior_mean(feats(nb_group = 3), kern_f())
  set.seed(9); dr <- sample_posterior(post, 50)
  expect_error(plot_distrib(dr), "several Features")
  expect_s3_class(plot_distrib(dr, feature = "Feature_2"), "bayesomics_plots")
  expect_s3_class(plot_posterior_mean(dr, feature = "Feature_3"), "ggplot")
})

test_that("the whole pipeline on several Features and Blocks: fit, posterior, draws, comparisons", {
  d <- blocked_for_loop()
  fit <- fit_kernel(d, kern_f())
  post <- posterior_mean(d, fit)
  gd <- group_diff(post)
  expect_named(gd, c("Feature_1", "Feature_2"))
  dr <- sample_posterior(post, 30)
  expect_named(dr, c("Feature", "Block", "Group", "Input", "Iter", "Draw"))
  md <- compute_multi_diff(dr)
  expect_equal(md[["Feature_1"]]$Diff_proba$Nb_position, 0:5)
})

