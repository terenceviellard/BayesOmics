kern <- function() keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 2) +
  keRnel::white_noise_kernel(noise = 0.5)

grid_data <- function(groups = c("A", "B"), block = FALSE) {
  set.seed(1)
  d <- expand.grid(Group = groups, Sample = 1:4, Input_time = 1:4, Input_dose = 1:3,
                   stringsAsFactors = FALSE)
  d$Output <- rnorm(nrow(d)) + 3 * (d$Group != groups[1])
  if (block) d$Block <- ifelse(d$Input_time <= 2, "early", "late")
  d
}

built <- function(p) {
  expect_s3_class(p, "ggplot")
  ggplot2::ggplot_build(p)
}

test_that("select_positions() reads values, labels and named lists", {
  post <- posterior_mean(grid_data(block = TRUE), kern())
  expect_equal(nrow(select_positions(post)), 12)
  expect_equal(nrow(select_positions(post, list(time = c(1, 2)))), 6)
  expect_equal(nrow(select_positions(post, list(Input_time = 1, dose = 2))), 1)
  expect_equal(nrow(select_positions(post, list(Block = "late"))), 6)
  expect_equal(nrow(select_positions(post, post$positions$label[3])), 1)
  expect_error(select_positions(post, list(age = 1)), "Unknown input")
  expect_error(select_positions(post, list(time = 99)), "No position matches")
  expect_error(select_positions(post, 1), "named list")
  expect_error(one_position(post, list(time = 1)), "matches 3 positions")
})

test_that("plot_group_diff() shows the full matrix, or the overlap at a position", {
  post <- posterior_mean(grid_data(c("A", "B", "C")), kern())
  p <- plot_group_diff(post, threshold = 0.1)
  built(p)
  expected <- unclass(group_diff(post))
  expect_equal(p$data$value[p$data$row == "A" & p$data$column == "B"], expected["A", "B"])
  expect_equal(p$data$value[p$data$row == p$data$column], rep(0, 3))

  p <- plot_group_diff(post, position = list(time = 1, dose = 1), groups = c("C", "A"))
  built(p)
  expect_equal(nrow(p$data), 4)
  expect_equal(p$data$value[p$data$row == p$data$column], rep(1, 2))
  expect_error(plot_group_diff(post, position = list(time = 1, dose = 1), metric = kl_metric()), "all positions")
  expect_error(plot_group_diff(post, groups = "A"), "at least two groups")
})

test_that("plot_posterior_overlap() draws every group at one position", {
  post <- posterior_mean(grid_data(c("A", "B", "C")), kern())
  p <- plot_posterior_overlap(post)
  built(p)
  expect_identical(sort(unique(p$data$Group)), c("A", "B", "C"))
  expect_match(plot_posterior_overlap(post, groups = c("A", "B"))$labels$subtitle, "OVL")
})

test_that("plot_multi_diff() counts the positions where the second group is above", {
  post <- posterior_mean(grid_data(), kern())
  set.seed(1)
  p <- plot_multi_diff(post, n = 4000)
  built(p)
  expect_equal(nrow(p$data), 13)
  expect_equal(sum(p$data$proba), 1)
  expect_gt(sum(p$data$proba * p$data$count), 6)          # B was simulated above A

  sub <- plot_multi_diff(post, positions = list(time = 1), n = 500)
  expect_equal(nrow(sub$data), 4)
  expect_equal(unique(sub$data$half), 1.5)

  three <- posterior_mean(grid_data(c("A", "B", "C")), kern())
  expect_error(plot_multi_diff(three), "pairs = list")
  built(plot_multi_diff(three, pairs = list(c("A", "B"), c("A", "C")), n = 500))
})
