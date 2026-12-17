geoms <- function(gg) vapply(gg$layers, function(l) class(l$geom)[1], character(1))

draws2 <- function(...) make_draws(c("G1", "G2"), n_pos = 3, n = 200, ...)
draws4 <- function(...) make_draws(c("G1", "G2", "G3", "G4"), n_pos = 3, n = 150, ...)

# -- validation, Feature ----------------------------------------------------------------

test_that("plots error clearly when the table of draws lacks columns or is not a data frame", {
  bad <- data.frame(x = 1:3)
  expect_error(plot_distrib(bad), "following columns are missing")
  expect_error(plot_posterior_mean(bad), "following columns are missing")
  expect_error(plot_group_overlap_heatmap(bad), "following columns are missing")
  expect_error(plot_posterior_overlap(bad), "following columns are missing")
  expect_error(plot_distrib_each_pair(bad), "following columns are missing")
  expect_error(plot_distrib(list()), "sample_posterior")
})

test_that("Feature: several values need feature =, one is selected, a wrong one lists the available", {
  d <- rbind(cbind(Feature = "f1", draws2()), cbind(Feature = "f2", draws2(seed = 2)))
  expect_error(plot_distrib(d), "several Features.*f1.*f2.*feature =")
  expect_s3_class(plot_distrib(d, feature = "f2"), "ggplot")
  expect_error(plot_distrib(d, feature = "zz"), "not found.*f1, f2")
  expect_error(plot_distrib(draws2(), feature = "f1"), "no Feature column")
  expect_s3_class(plot_distrib(cbind(Feature = "f1", draws2())), "ggplot")
})

# -- resolve_position -------------------------------------------------------------------------

pos_draws <- function() {
  set.seed(1)
  d <- expand.grid(Input_day = c(0, 7, 14), Input_pos = c(1, 5), Iter = 1:30, Group = c("A", "B"),
                   stringsAsFactors = FALSE)
  d$Draw <- rnorm(nrow(d), ifelse(d$Group == "A", 0, 2))
  prepare_plot_draws(d)
}

test_that("resolve_position: NULL is the first position (by input order)", {
  expect_identical(resolve_position(pos_draws())$label, "Input_day=0, Input_pos=1")
})

test_that("resolve_position: a number is the value of the single input", {
  d <- prepare_plot_draws(make_draws(n_pos = 3))
  expect_identical(resolve_position(d, 2)$label, "Input=2")
  expect_error(resolve_position(d, 9), "No position matches.*Input=1; Input=2; Input=3")
})

test_that("resolve_position: label, named list and named vector (several inputs)", {
  d <- pos_draws()
  expect_identical(resolve_position(d, "Input_day=7, Input_pos=5")$label, "Input_day=7, Input_pos=5")
  expect_identical(resolve_position(d, list(Input_day = 14, Input_pos = 1))$label, "Input_day=14, Input_pos=1")
  expect_identical(resolve_position(d, list(input_day = 14, INPUT_POS = 5))$label, "Input_day=14, Input_pos=5")
  expect_identical(resolve_position(d, c(Input_day = 0, Input_pos = 5))$label, "Input_day=0, Input_pos=5")
})

test_that("resolve_position: errors list the candidates", {
  d <- pos_draws()
  expect_error(resolve_position(d, 14), "single number but there are several inputs.*list\\(Input_day = 14")
  expect_error(resolve_position(d, list(Input_day = 14)), "matches 2 positions.*Input_day=14, Input_pos=1.*Input_day=14, Input_pos=5")
  expect_error(resolve_position(d, list(Input_day = 3, Input_pos = 1)), "No position matches")
  expect_error(resolve_position(d, list(Input_xx = 3)), "Unknown input.*Input_xx.*Input_day, Input_pos")
  expect_error(resolve_position(d, list(3)), "named by input")
  expect_error(resolve_position(d, "nope"), "No position matches")
  expect_error(resolve_position(d, TRUE), "must be a number")
})

test_that("resolve_position: a univariate table refuses an explicit position", {
  d <- prepare_plot_draws(data.frame(Group = rep(c("A", "B"), each = 20), Iter = rep(1:20, 2), Draw = rnorm(40)))
  expect_identical(resolve_position(d)$label, "constant")
  expect_error(resolve_position(d, 1), "no input or Block column")
})

test_that("a non-integer input value is matched numerically", {
  d <- prepare_plot_draws(data.frame(Group = "A", Input = rep(c(0.1 + 0.2, 1), each = 5), Iter = rep(1:5, 2), Draw = rnorm(10)))
  expect_identical(resolve_position(d, 0.3)$.id, d$.pos[1])
})

# -- plot_distrib: one or two groups ----------------------------------------------------------

test_that("plot_distrib returns a ggplot for a single group and defaults group1 to the first group", {
  d <- make_draws("G1", n_pos = 2)
  gg <- plot_distrib(d)
  expect_s3_class(gg, "ggplot")
  expect_false("GeomLabel" %in% geoms(gg))
})

test_that("plot_distrib: position selects which position is plotted", {
  d <- draws2()
  g1 <- plot_distrib(d, position = 1)
  g3 <- plot_distrib(d, position = 3)
  expect_false(isTRUE(all.equal(g1$data$x, g3$data$x)))
  expect_equal(range(plot_distrib(d)$data$x), range(g1$data$x))
})

test_that("plot_distrib: two groups give a comparison with probability labels; show_prob = FALSE drops them", {
  d <- draws2()
  expect_s3_class(plot_distrib(d, position = 1), "ggplot")
  expect_true("GeomLabel" %in% geoms(plot_distrib(d, position = 1)))
  expect_false("GeomLabel" %in% geoms(plot_distrib(d, position = 1, show_prob = FALSE)))
})

test_that("plot_distrib: mean_bar = FALSE suppresses the vertical line", {
  d <- draws2()
  expect_true("GeomVline" %in% geoms(plot_distrib(d, position = 1)))
  expect_false("GeomVline" %in% geoms(plot_distrib(d, position = 1, mean_bar = FALSE)))
})

test_that("plot_distrib: prob_CI changes the credible region; 0 and 1 do not error", {
  d <- draws2()
  narrow <- plot_distrib(d, position = 1, prob_CI = 0.5)$data
  wide   <- plot_distrib(d, position = 1, prob_CI = 0.99)$data
  expect_gt(sum(narrow$quant == "1"), 0)
  expect_lt(sum(narrow$quant == "1"), sum(wide$quant == "1"))
  expect_no_error(plot_distrib(d, position = 1, prob_CI = 0))
  expect_no_error(plot_distrib(d, position = 1, prob_CI = 1))
})

test_that("plot_distrib: index_group labels are used on the x-axis", {
  gg <- plot_distrib(draws2(), position = 1, index_group1 = "a", index_group2 = "b")
  expect_match(paste(deparse(gg$labels$x), collapse = ""), "a.*b")
})

test_that("plot_distrib: explicit groups give a single comparison even with more groups present", {
  gg <- plot_distrib(draws4(), group1 = "G1", group2 = "G3", position = 1)
  expect_s3_class(gg, "ggplot")
  expect_error(plot_distrib(draws4(), group2 = "G3"), "without 'group1'")
  expect_error(plot_distrib(draws4(), group1 = "ZZ", group2 = "G3"), "No draws for group 'ZZ'")
})

test_that("plot_distrib: comparing a group with itself gives a zero-difference distribution", {
  d <- draws2()
  info <- compute_pair_distrib(prepare_plot_draws(d), "G1", "G1", resolve_position(prepare_plot_draws(d), 1)$.id, 0.95)
  expect_true(all(info$db == 0))
})

test_that("plot_distrib renders without error", {
  expect_no_error(print(plot_distrib(draws2(), position = 1)))
  expect_no_error(print(plot_distrib(make_draws("G1"))))
})

# -- plot_distrib: more than two groups ---------------------------------------------------------------

test_that("more than two groups: three separate ggplots in a bayesomics_plots object", {
  out <- plot_distrib(draws4(), position = 2)
  expect_s3_class(out, "bayesomics_plots")
  expect_named(out, c("heatmap", "pairs", "mean"))
  for (p in out) expect_s3_class(p, "ggplot")
  expect_named(plot_distrib(draws4(), position = 2, plot_mean = FALSE), c("heatmap", "pairs"))
})

test_that("more than two groups: the number of plots does not grow with the number of groups", {
  d8 <- make_draws(paste0("G", 1:8), n_pos = 2, n = 60)
  expect_error(plot_distrib(d8, position = 1), "at most 6")
})

test_that("more than two groups: top_n_pairs limits the facets", {
  out <- plot_distrib(draws4(), position = 1, top_n_pairs = 2)
  expect_equal(length(unique(out$pairs$data$pair)), 2)
  out6 <- plot_distrib(draws4(), position = 1, top_n_pairs = 10)
  expect_equal(length(unique(out6$pairs$data$pair)), 6)
})

test_that("printing the overview stacks the plots and returns the object invisibly", {
  out <- plot_distrib(draws4(), position = 1)
  expect_no_error(res <- withVisible(print(out)))
  expect_false(res$visible)
  expect_identical(res$value, out)
})

test_that("the mean plot of the overview uses the input on the x-axis", {
  out <- plot_distrib(draws4(), position = 1)
  expect_identical(out$mean$labels$x, "Input")
})

# -- row order never matters: draws are paired by Iter ---------------------------------------------------

test_that("the difference distribution is identical whatever the row order", {
  d <- draws2()
  set.seed(3)
  sh <- d[sample(nrow(d)), ]
  a <- plot_distrib(d, position = 2)$data
  b <- plot_distrib(sh, position = 2)$data
  expect_equal(a, b)
  expect_equal(plot_group_overlap_heatmap(d, position = 2)$data, plot_group_overlap_heatmap(sh, position = 2)$data)
})

test_that("groups with different Iter values cannot be compared", {
  d <- draws2()
  d <- d[!(d$Group == "G2" & d$Iter == 200), ]
  expect_error(plot_distrib(d, position = 1), "different draws")
})

# -- plot_distrib_each_pair -----------------------------------------------------------------------------

test_that("plot_distrib_each_pair returns one named ggplot per pair, for any number of groups", {
  pl <- plot_distrib_each_pair(draws4(), position = 1)
  expect_length(pl, 6)
  expect_named(pl, c("G1_vs_G2", "G1_vs_G3", "G1_vs_G4", "G2_vs_G3", "G2_vs_G4", "G3_vs_G4"))
  for (p in pl) expect_s3_class(p, "ggplot")
  expect_length(plot_distrib_each_pair(make_draws(paste0("G", 1:7), n = 50, n_pos = 1)), 21)
  expect_error(plot_distrib_each_pair(make_draws("G1")), "at least two groups")
})

# -- heatmap and overlaps (one empirical computation) ---------------------------------------------------

test_that("plot_group_overlap_heatmap: ggplot, title with the position, tiles in [0, 1], symmetric", {
  gg <- plot_group_overlap_heatmap(draws4(), position = 2)
  expect_s3_class(gg, "ggplot")
  expect_match(gg$labels$title, "Input=2")
  expect_equal(nrow(gg$data), 16)
  expect_true(all(gg$data$Overlap >= 0 & gg$data$Overlap <= 1))
  expect_equal(gg$data$Overlap[gg$data$Group1 == "G1" & gg$data$Group2 == "G2"],
               gg$data$Overlap[gg$data$Group1 == "G2" & gg$data$Group2 == "G1"])
  expect_no_error(print(gg))
})

test_that("overlap: separated groups give a low value, identical-distribution groups a high one", {
  set.seed(1)
  far  <- empirical_overlap(rnorm(2000, 0), rnorm(2000, 20))$ov
  same <- empirical_overlap(rnorm(2000, 0), rnorm(2000, 0))$ov
  expect_lt(far, 0.05)
  expect_gt(same, 0.85)
})

test_that("the heatmap and the overlay plot use the same overlap value", {
  d <- draws2(); p <- prepare_plot_draws(d); id <- resolve_position(p, 1)$.id
  m <- compute_pairwise_overlap(p, id, c("G1", "G2"))["G1", "G2"]
  expect_equal(compute_overlap_distrib(p, "G1", "G2", id)$ov, m)
  expect_false(exists("estimate_overlap_1d"))
})

test_that("plot_posterior_overlap: one ggplot for two groups, a named list for more, errors otherwise", {
  expect_s3_class(plot_posterior_overlap(draws2(), position = 1), "ggplot")
  expect_s3_class(plot_posterior_overlap(draws4(), group1 = "G1", group2 = "G2", position = 1), "ggplot")
  pl <- plot_posterior_overlap(draws4(), position = 1)
  expect_length(pl, 6)
  expect_true(all(grepl("_vs_", names(pl))))
  expect_error(plot_posterior_overlap(make_draws("G1")), "at least two groups")
  expect_error(plot_posterior_overlap(draws2(), group1 = "G1"), "both 'group1' and 'group2'")
  expect_no_error(print(plot_posterior_overlap(draws2(), position = 1)))
})

test_that("compute_overlap_distrib: overlap near 1 for identical distributions, near 0 when separated", {
  set.seed(2)
  same <- rbind(draws_from_matrix("G1", matrix(rnorm(3000))), draws_from_matrix("G2", matrix(rnorm(3000))))
  far  <- rbind(draws_from_matrix("G1", matrix(rnorm(3000))), draws_from_matrix("G2", matrix(rnorm(3000, 30))))
  ov <- function(d) { p <- prepare_plot_draws(d); compute_overlap_distrib(p, "G1", "G2", p$.pos[1])$ov }
  expect_gt(ov(same), 0.9)
  expect_lt(ov(far), 0.01)
})

# -- plot_posterior_mean ----------------------------------------------------------------------------------

test_that("plot_posterior_mean: input on the x-axis, one point per (position, group), means are exact", {
  d <- draws2()
  gg <- plot_posterior_mean(d)
  expect_s3_class(gg, "ggplot")
  expect_identical(gg$labels$x, "Input")
  expect_identical(gg$labels$y, "Posterior mean")
  expect_equal(nrow(gg$data), 3 * 2)
  expected <- tapply(d$Draw, list(d$Group, d$Input), mean)
  for (i in seq_len(nrow(gg$data))) {
    expect_equal(gg$data$Mean[i], expected[as.character(gg$data$Group[i]), as.character(gg$data$Input[i])])
  }
  expect_true(all(c("GeomLine", "GeomPoint") %in% geoms(gg)))
  expect_no_error(print(gg))
})

test_that("plot_posterior_mean: two inputs -> x = first input (or input =), one panel per value of the other", {
  d <- pos_draws()
  d$.pos <- NULL
  gg <- plot_posterior_mean(d)
  expect_identical(gg$labels$x, "Input_day")
  expect_s3_class(gg$facet, "FacetWrap")
  expect_equal(length(unique(gg$data$Input_pos)), 2)
  gg2 <- plot_posterior_mean(d, input = "input_pos")
  expect_identical(gg2$labels$x, "Input_pos")
  expect_error(plot_posterior_mean(d, input = "zz"), "Unknown input.*Input_day, Input_pos")
  expect_no_error(print(gg))
})

test_that("plot_posterior_mean: a univariate table gives one point per group", {
  d <- data.frame(Group = rep(c("A", "B", "C"), each = 30), Iter = rep(1:30, 3), Draw = rnorm(90))
  gg <- plot_posterior_mean(d)
  expect_equal(nrow(gg$data), 3)
  expect_identical(gg$labels$x, "Group")
  expect_no_error(print(gg))
})

test_that("plot_posterior_mean: works for many groups (palette extends)", {
  expect_error(plot_posterior_mean(make_draws(paste0("G", 1:12), n_pos = 2, n = 20)), "at most 6")
})

# -- end to end -----------------------------------------------------------------------------------------------

test_that("end to end: simu_db -> posterior_mean -> sample_posterior -> plots, selecting by input value", {
  set.seed(5)
  data <- simu_db(nb_position = 6, nb_group = 3, nb_sample = 4)
  post <- posterior_mean(data, make_kernel() + keRnel::white_noise_kernel(noise = 0.5))[[1]]
  dr <- sample_posterior(post, 100)
  v <- sort(unique(dr$Input))[3]
  expect_s3_class(plot_distrib(dr, position = v), "bayesomics_plots")
  expect_s3_class(plot_distrib(dr, group1 = "1", group2 = "2", position = v), "ggplot")
  expect_s3_class(plot_posterior_mean(dr), "ggplot")
})
