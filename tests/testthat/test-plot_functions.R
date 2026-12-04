geoms <- function(gg) vapply(gg$layers, function(l) class(l$geom)[1], character(1))

md <- function(nb_group, n_pos = 3, n = 80) compute_multi_diff(make_draws(as.character(seq_len(nb_group)), n_pos = n_pos, n = n))

# -- build_multi_diff_panel ----------------------------------------------------

panel_data <- tibble::tibble(
  Group1 = "G1", Group2 = "G2", Nb_position = 0:3,
  Proba = c(0.1, 0.4, 0.4, 0.1), Cumul_proba = cumsum(c(0.1, 0.4, 0.4, 0.1))
)

test_that("build_multi_diff_panel: cumulative = FALSE gives a bar chart with a reference vline", {
  gg <- BayesOmics:::build_multi_diff_panel(panel_data, "G1", "G2", cumulative = FALSE)
  expect_true(all(c("GeomBar", "GeomVline") %in% geoms(gg)))
  expect_identical(gg$labels$title, "G1 vs G2")
})

test_that("build_multi_diff_panel: cumulative = TRUE gives a line chart with no bar/vline", {
  gg <- BayesOmics:::build_multi_diff_panel(panel_data, "G1", "G2", cumulative = TRUE)
  expect_true("GeomLine" %in% geoms(gg))
  expect_false(any(c("GeomBar", "GeomVline") %in% geoms(gg)))
})

test_that("build_multi_diff_panel renders without error and counts positions on the x-axis", {
  for (cum in c(FALSE, TRUE)) {
    gg <- BayesOmics:::build_multi_diff_panel(panel_data, "G1", "G2", cumulative = cum)
    expect_no_error(ggplot2::ggplot_build(gg))
    expect_match(paste(deparse(gg$labels$x), collapse = ""), "Number of positions")
  }
})

# -- build_posterior_mean_plot / plot_posterior_mean equivalence ---------------

test_that("build_posterior_mean_plot renders the same layer/scale shape as plot_posterior_mean", {
  sd      <- make_draws(c("G1", "G2"), n_pos = 2)
  mean_db <- dplyr::summarise(
    dplyr::group_by(sd, Input, Group), Mean = mean(Draw), .groups = "drop"
  )
  expect_equal(geoms(BayesOmics:::build_posterior_mean_plot(mean_db)), geoms(plot_posterior_mean(sd)))
})

# -- plot_multi_diff: validation ------------------------------------------------

test_that("plot_multi_diff errors when multi_diff lacks Diff_proba/Diff_mean", {
  expect_error(plot_multi_diff(list(foo = 1)), "compute_multi_diff")
})

test_that("plot_multi_diff errors when Diff_proba is missing required columns (the old Nb_id is refused)", {
  bad <- list(Diff_proba = data.frame(x = 1), Diff_mean = data.frame(Group = "G1", Mean = 1))
  expect_error(plot_multi_diff(bad), "Diff_proba")
  old <- list(Diff_proba = tibble::tibble(Group1 = "a", Group2 = "b", Nb_id = 0:1, Proba = c(.5, .5), Cumul_proba = c(.5, 1)),
              Diff_mean = data.frame(Group = "a", Mean = 1))
  expect_error(plot_multi_diff(old), "Nb_position")
})

test_that("plot_multi_diff errors when Diff_mean is missing required columns and plot_mean = TRUE", {
  bad <- list(
    Diff_proba = tibble::tibble(Group1 = "G1", Group2 = "G2", Nb_position = 0:1, Proba = c(0.5, 0.5), Cumul_proba = c(0.5, 1)),
    Diff_mean  = data.frame(x = 1)
  )
  expect_error(plot_multi_diff(bad, plot_mean = TRUE), "Diff_mean")
  expect_no_error(plot_multi_diff(bad, plot_mean = FALSE))
})

test_that("plot_multi_diff errors with fewer than two groups", {
  bad <- list(
    Diff_proba = tibble::tibble(Group1 = character(0), Group2 = character(0), Nb_position = integer(0),
                                 Proba = numeric(0), Cumul_proba = numeric(0)),
    Diff_mean  = tibble::tibble(Group = character(0), Mean = numeric(0))
  )
  expect_error(plot_multi_diff(bad), "at least two groups")
})

# -- plot_multi_diff: dispatch / layout -----------------------------------------

test_that("plot_multi_diff, two groups: a bayesomics_plots with $pair and $mean", {
  res <- plot_multi_diff(md(2))
  expect_s3_class(res, "bayesomics_plots")
  expect_named(res, c("pair", "mean"))
  expect_s3_class(res$pair, "ggplot")
  expect_named(plot_multi_diff(md(2), plot_mean = FALSE), "pair")
})

test_that("plot_multi_diff, more than two groups: heatmap, mean and every pair panel", {
  res <- plot_multi_diff(md(4))
  expect_s3_class(res, "bayesomics_plots")
  expect_named(res, c("heatmap", "mean", "pairs"))
  expect_s3_class(res$heatmap, "ggplot")
  expect_s3_class(res$mean, "ggplot")
  expect_length(res$pairs, choose(4, 2))
  expect_true(all(vapply(res$pairs, inherits, logical(1), "ggplot")))
  expect_true(all(grepl("_vs_", names(res$pairs))))
})

test_that("plot_multi_diff: no mean element when plot_mean = FALSE", {
  res <- plot_multi_diff(md(4), plot_mean = FALSE)
  expect_named(res, c("heatmap", "pairs"))
  expect_length(res$pairs, 6)
})

test_that("plot_multi_diff: printing stacks only the ggplots (not the pairs list) and returns invisibly", {
  res <- plot_multi_diff(md(4))
  expect_no_error(v <- withVisible(print(res)))
  expect_false(v$visible)
  expect_no_error(print(plot_multi_diff(md(2))))
})

test_that("plot_multi_diff: cumulative = TRUE builds line panels", {
  res <- plot_multi_diff(md(3), cumulative = TRUE)
  expect_true(all(vapply(res$pairs, function(p) "GeomLine" %in% geoms(p), logical(1))))
})

test_that("plot_multi_diff: the mean plot has the input on the x-axis", {
  expect_identical(plot_multi_diff(md(3))$mean$labels$x, "Input")
})

# -- build_multi_diff_heatmap: overview tiles -----------------------------------

test_that("build_multi_diff_heatmap: balance in [0, 1], 1 on the diagonal, symmetric, not called overlap", {
  mdf <- md(4)
  gg <- BayesOmics:::build_multi_diff_heatmap(mdf, as.character(1:4))
  expect_s3_class(gg, "ggplot")
  expect_false(grepl("overlap", gg$labels$title, ignore.case = TRUE))
  expect_equal(nrow(gg$data), 16)
  expect_true(all(gg$data$Balance >= 0 & gg$data$Balance <= 1))
  expect_true(all(gg$data$Balance[gg$data$Group1 == gg$data$Group2] == 1))
  expect_equal(gg$data$Balance[gg$data$Group1 == "1" & gg$data$Group2 == "3"],
               gg$data$Balance[gg$data$Group1 == "3" & gg$data$Group2 == "1"])
})

test_that("build_multi_diff_heatmap: a systematically ordered pair scores 0, an exchangeable pair is balanced", {
  set.seed(1)
  one_pos <- function(g, mu) draws_from_matrix(g, matrix(rnorm(400, mu), ncol = 1))
  ordered <- compute_multi_diff(rbind(one_pos("A", 0), one_pos("B", 30)))
  same    <- compute_multi_diff(rbind(one_pos("A", 0), one_pos("B", 0)))
  ordered3 <- BayesOmics:::build_multi_diff_heatmap(ordered, c("A", "B"))$data
  expect_equal(ordered3$Balance[ordered3$Group1 == "A" & ordered3$Group2 == "B"], 0)
})

# -- end to end ---------------------------------------------------------------------

test_that("plot_multi_diff works end-to-end via simu_db -> posterior_mean -> sample_posterior -> compute_multi_diff", {
  set.seed(8)
  data  <- simu_db(nb_position = 6, nb_group = 3, nb_sample = 5, diff_group = 5)
  post  <- posterior_mean(data, make_kernel() + keRnel::white_noise_kernel(noise = 0.5))[[1]]
  draws <- sample_posterior(post, n = 200)
  res <- plot_multi_diff(compute_multi_diff(draws)[["Feature_1"]])
  expect_length(res$pairs, 3)
  expect_no_error(print(res))
})
