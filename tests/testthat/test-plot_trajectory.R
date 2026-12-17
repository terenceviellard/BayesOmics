kern <- function() keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 2) +
  keRnel::white_noise_kernel(noise = 0.5)

two_inputs <- function(groups = c("A", "B"), block = FALSE) {
  set.seed(1)
  d <- expand.grid(Group = groups, Sample = 1:4, Input_time = 1:4, Input_dose = 1:3,
                   stringsAsFactors = FALSE)
  d$Output <- rnorm(nrow(d))
  if (block) d$Block <- ifelse(d$Input_time <= 2, "early", "late")
  d
}

univariate <- function(nb_feature = 3) {
  set.seed(1)
  d <- expand.grid(Feature = paste0("f", seq_len(nb_feature)), Group = c("A", "B"), Sample = 1:5,
                   stringsAsFactors = FALSE)
  d$Output <- rnorm(nrow(d))
  suppressWarnings(posterior_mean(d))
}

built <- function(p) {
  expect_s3_class(p, "ggplot")
  ggplot2::ggplot_build(p)
}

test_that("plot_trajectory() draws one input with its options", {
  set.seed(1)
  data <- simu_db(nb_position = 6, nb_group = 3, nb_sample = 4)
  post <- posterior_mean(data, kern())
  built(plot_trajectory(post))
  p <- plot_trajectory(post, bands = TRUE, draws = 5, data = data, groups = c("1", "3"))
  b <- built(p)
  expect_length(b$data, 5)
  expect_identical(p$labels$title, "Feature Feature_1")
})

test_that("plot_trajectory() draws maps, Blocks and univariate posteriors", {
  post <- posterior_mean(two_inputs(), kern())
  built(plot_trajectory(post))
  expect_error(plot_trajectory(post, bands = TRUE), "one input")
  built(plot_trajectory(posterior_mean(two_inputs(block = TRUE), kern())))

  d <- two_inputs(block = TRUE)
  d <- d[d$Input_dose == 1, names(d) != "Input_dose"]
  built(plot_trajectory(posterior_mean(d, kern()), bands = TRUE, data = d))

  built(plot_trajectory(univariate()))
})

test_that("plot_univariate_comparison() gives the overlap of every position", {
  set.seed(1)
  data <- simu_db(nb_position = 6, nb_group = 2, nb_sample = 4, diff_group = 3)
  post <- posterior_mean(data, kern())
  one <- post[[1]]
  p <- plot_univariate_comparison(post, threshold = 0.2)
  built(p)
  e <- lapply(one$groups, function(g) list(m = g$muk, v = diag(get_sigmak(g, one$kernels))))
  expected <- evaluate_metric(ovl_metric(), e[[1]]$m[1], e[[2]]$m[1],
                              matrix(e[[1]]$v[1]), matrix(e[[2]]$v[1]))
  expect_equal(p$data$value[1], as.numeric(expected))
  prob <- plot_univariate_comparison(post, measure = "probability", threshold = 0.95)
  built(prob)
  expect_true(all(prob$data$value >= 0 & prob$data$value <= 1))
})

test_that("plot_univariate_comparison() asks for pairs beyond two groups", {
  post <- posterior_mean(two_inputs(c("A", "B", "C")), kern())
  expect_error(plot_univariate_comparison(post), "pairs = list")
  expect_error(plot_univariate_comparison(post, pairs = list(c("A", "Z"))), "pairs")
  built(plot_univariate_comparison(post, pairs = list(c("A", "B"), c("A", "C")), threshold = 0.5))
})

test_that("plot_univariate_comparison() puts Features on the x axis without input", {
  post <- univariate()
  p <- plot_univariate_comparison(post)
  built(p)
  expect_false(is.unsorted(p$data$value[order(p$data$x)]))
  built(plot_univariate_comparison(post, feature = "f2"))
})
