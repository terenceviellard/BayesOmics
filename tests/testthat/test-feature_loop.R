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

# -- downstream functions refuse a set with a clear message until they accept it ----------------

test_that("a posterior set can be indexed and fed to the downstream functions Feature by Feature", {
  post <- posterior_mean(feats(), kern_f())
  expect_equal(dim(group_diff(post[["Feature_1"]])), c(2, 2))
  expect_s3_class(sample_posterior(post[["Feature_2"]], 20), "data.frame")
})
