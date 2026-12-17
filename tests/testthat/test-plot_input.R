make_posterior <- function(nb_group = 2, nb_feature = 2) {
  set.seed(1)
  data <- simu_db(nb_feature = nb_feature, nb_position = 3, nb_group = nb_group, nb_sample = 4)
  posterior_mean(data, keRnel::white_noise_kernel(noise = 1))
}

test_that("plot_input() takes the first Feature when none is given", {
  post <- make_posterior()
  expect_identical(plot_input(post)$feature, "Feature_1")
  expect_identical(plot_input(post, "Feature_2")$posterior, post[["Feature_2"]])
  expect_error(plot_input(post, "nope"), "not found")
  expect_error(plot_input(data.frame()), "posterior_mean")
})

test_that("plot_groups() gives fixed colours, selects without reordering, stops above six", {
  input <- plot_input(make_posterior(nb_group = 3))
  all <- plot_groups(input)
  expect_identical(names(all), c("1", "2", "3"))
  expect_identical(plot_groups(input, c("3", "2")), all[c("2", "3")])
  expect_error(plot_groups(input, "9"), "Unknown group")

  many <- plot_input(make_posterior(nb_group = 7, nb_feature = 1))
  expect_error(plot_groups(many), "groups = ")
  expect_length(plot_groups(many, c("1", "7")), 2)
})
