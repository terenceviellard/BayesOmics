kern <- function() keRnel::variance_kernel(variance = 4) * keRnel::se_kernel(length_scale = 2) +
  keRnel::white_noise_kernel(noise = 1)

overview_data <- function(block = FALSE) {
  set.seed(1)
  d <- expand.grid(Group = c("A", "B"), Sample = 1:4, Input_time = 1:4, Input_dose = 1:3,
                   stringsAsFactors = FALSE)
  d$Output <- rnorm(nrow(d))
  if (block) d$Block <- ifelse(d$Input_time <= 2, "early", "late")
  d
}

built <- function(p) {
  expect_s3_class(p, "ggplot")
  ggplot2::ggplot_build(p)
}

test_that("plot_data() handles one, two and no input", {
  set.seed(1)
  data <- simu_db(nb_feature = 2, nb_position = 5, nb_group = 2, nb_sample = 4)
  p <- plot_data(data)
  built(p)
  expect_identical(p$labels$title, "Feature Feature_1")
  expect_error(plot_data(data, feature = "nope"), "not found")
  built(plot_data(overview_data()))
  built(plot_data(overview_data(block = TRUE)))
  d <- overview_data()
  built(plot_data(d[names(d) %in% c("Group", "Sample", "Output")], groups = "B"))
  d$Output[1] <- NA
  expect_warning(plot_data(d), "finite")
})

test_that("plot_scores() gives one score per Feature", {
  set.seed(1)
  data <- simu_db(nb_feature = 12, nb_position = 3, nb_group = 2, nb_sample = 4)
  post <- posterior_mean(data, kern())
  p <- plot_scores(post, threshold = 0.5)
  built(p)
  expect_equal(nrow(p$data), 12)
  expect_equal(p$data$score[1], unclass(group_diff(post[[1]]))[1, 2])
  expect_match(p$labels$subtitle, "above 0.5")
  expect_error(plot_scores(post[[1]]), "Feature column")
})

test_that("plot_covariance() shows the kernel without its noise", {
  d <- overview_data()
  d <- d[d$Input_dose == 1, names(d) != "Input_dose"]
  p <- plot_covariance(posterior_mean(d, kern()))
  built(p)
  expect_equal(max(p$data$value), 4)                     # the noise variance (1) is left out
  built(plot_covariance(posterior_mean(overview_data(), kern())))

  blocks <- plot_covariance(posterior_mean(overview_data(block = TRUE), kern()))
  built(blocks)
  expect_equal(sum(blocks$data$value == 0), 2 * 6 * 6)    # nothing between the Blocks

  per_group <- posterior_mean(d, list(A = kern(), B = kern()))
  p <- plot_covariance(per_group)
  built(p)
  expect_identical(unique(p$data$Group), c("A", "B"))

  expect_error(plot_covariance(suppressWarnings(posterior_mean(d))), "noise only")
})
