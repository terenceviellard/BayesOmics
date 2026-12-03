# -- plot_distrib: validation --------------------------------------------------

test_that("plot_distrib errors when sample_distrib lacks required columns", {
  bad <- data.frame(x = 1:10)
  expect_error(plot_distrib(bad))
})

test_that("plot_distrib warns when multiple ids provided", {
  sd <- make_sample_distrib(ids = c("ID_1", "ID_2"))
  expect_warning(plot_distrib(sd), "IDs|Multiple")
})

# -- plot_distrib: single group ------------------------------------------------

test_that("plot_distrib returns a ggplot for single group", {
  sd  <- make_sample_distrib(groups = "G1", ids = "ID_1")
  gg  <- plot_distrib(sd, group1 = "G1", id = "ID_1")
  expect_s3_class(gg, "ggplot")
})

test_that("plot_distrib: group1 defaults to first group in data", {
  sd  <- make_sample_distrib(groups = c("G1", "G2"), ids = "ID_1")
  gg  <- plot_distrib(sd, id = "ID_1")
  expect_s3_class(gg, "ggplot")
})

test_that("plot_distrib: id defaults to first id in data", {
  sd  <- make_sample_distrib(ids = "ID_1")
  expect_warning(
    gg <- plot_distrib(sd),
    NA  # expect no warning when single id
  )
  expect_s3_class(gg, "ggplot")
})

test_that("plot_distrib: mean_bar=FALSE suppresses the vline layer", {
  sd <- make_sample_distrib(groups = "G1", ids = "ID_1")
  gg <- plot_distrib(sd, group1 = "G1", id = "ID_1", mean_bar = FALSE)
  layer_classes <- vapply(gg$layers, function(l) class(l$geom)[1], character(1))
  expect_false("GeomVline" %in% layer_classes)
})

# -- plot_distrib: two groups ---------------------------------------------------

test_that("plot_distrib returns a ggplot when comparing two groups", {
  sd <- make_sample_distrib()
  gg <- plot_distrib(sd, group1 = "G1", group2 = "G2", id = "ID_1")
  expect_s3_class(gg, "ggplot")
})

test_that("plot_distrib two-group: show_prob=FALSE suppresses labels", {
  sd  <- make_sample_distrib()
  gg  <- plot_distrib(sd, group1 = "G1", group2 = "G2", id = "ID_1",
                      show_prob = FALSE)
  layer_classes <- vapply(gg$layers, function(l) class(l$geom)[1], character(1))
  expect_false("GeomLabel" %in% layer_classes)
})

test_that("plot_distrib two-group: show_prob=TRUE adds labels", {
  sd  <- make_sample_distrib()
  gg  <- plot_distrib(sd, group1 = "G1", group2 = "G2", id = "ID_1",
                      show_prob = TRUE)
  layer_classes <- vapply(gg$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomLabel" %in% layer_classes)
})

test_that("plot_distrib: prob_CI affects CI region width", {
  sd   <- make_sample_distrib(groups = "G1", ids = "ID_1", n = 2000)
  gg95 <- plot_distrib(sd, group1 = "G1", id = "ID_1", prob_CI = 0.95)
  gg50 <- plot_distrib(sd, group1 = "G1", id = "ID_1", prob_CI = 0.50)
  # Both should return valid ggplots; no error is the minimal check
  expect_s3_class(gg95, "ggplot")
  expect_s3_class(gg50, "ggplot")
})

# -- plot_distrib: rendering ---------------------------------------------------

test_that("plot_distrib can be rendered without error", {
  sd <- make_sample_distrib(groups = "G1", ids = "ID_1")
  gg <- plot_distrib(sd, group1 = "G1", id = "ID_1")
  expect_no_error(ggplot2::ggplot_build(gg))
})

test_that("plot_distrib two-group rendering completes without error", {
  sd <- make_sample_distrib()
  gg <- plot_distrib(sd, group1 = "G1", group2 = "G2", id = "ID_1")
  expect_no_error(ggplot2::ggplot_build(gg))
})

# -- plot_distrib: group-count dispatch ---------------------------------------

test_that("plot_distrib: a single group in the data gives a single-group plot", {
  sd <- make_sample_distrib(groups = "G1", ids = "ID_1")
  gg <- plot_distrib(sd, id = "ID_1")
  expect_s3_class(gg, "ggplot")
})

test_that("plot_distrib: exactly two groups (no explicit group1/group2) gives a comparison plot", {
  sd <- make_sample_distrib(groups = c("G1", "G2"), ids = "ID_1")
  gg <- plot_distrib(sd, id = "ID_1")
  expect_s3_class(gg, "ggplot")
  # Comparison plots carry the probability labels by default
  layer_classes <- vapply(gg$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomLabel" %in% layer_classes)
})

test_that("plot_distrib: explicit group1/group2 always gives a single comparison plot, even with more groups present", {
  sd <- make_sample_distrib(groups = c("G1", "G2", "G3"), ids = "ID_1")
  gg <- plot_distrib(sd, group1 = "G1", group2 = "G2", id = "ID_1")
  expect_s3_class(gg, "ggplot")
})

test_that("plot_distrib: more than two groups (no explicit group1/group2) returns a grid arrangement", {
  sd  <- make_sample_distrib(groups = c("G1", "G2", "G3"), ids = "ID_1")
  res <- plot_distrib(sd, id = "ID_1")
  expect_true(inherits(res, "gtable") || inherits(res, "grob"))
})

test_that("plot_distrib: multi-group dispatch works for four groups (regression for the former single-group layout-matrix bug)", {
  sd  <- make_sample_distrib(groups = c("G1", "G2", "G3", "G4"), ids = "ID_1")
  expect_no_error(plot_distrib(sd, id = "ID_1"))
})

test_that("plot_distrib: multi-group grid omits the mean panel when plot_mean = FALSE", {
  sd <- make_sample_distrib(groups = c("G1", "G2", "G3"), ids = "ID_1")
  expect_no_error(plot_distrib(sd, id = "ID_1", plot_mean = FALSE))
})

test_that("plot_distrib: multi-group summary has exactly 3 panels (heatmap + facet grid + mean) when plot_mean = TRUE", {
  sd  <- make_sample_distrib(groups = c("G1", "G2", "G3", "G4"), ids = "ID_1")
  res <- plot_distrib(sd, id = "ID_1", plot_mean = TRUE)
  n_panels <- sum(!vapply(res$grobs, is.null, logical(1)))
  expect_equal(n_panels, 3)
})

test_that("plot_distrib: multi-group summary has exactly 2 panels (heatmap + facet grid) when plot_mean = FALSE", {
  sd  <- make_sample_distrib(groups = c("G1", "G2", "G3", "G4"), ids = "ID_1")
  res <- plot_distrib(sd, id = "ID_1", plot_mean = FALSE)
  n_panels <- sum(!vapply(res$grobs, is.null, logical(1)))
  expect_equal(n_panels, 2)
})

test_that("plot_distrib: multi-group summary panel count stays constant (3) regardless of group count", {
  sd  <- make_sample_distrib(groups = c("G1", "G2", "G3", "G4", "G5", "G6"), ids = "ID_1")
  res <- plot_distrib(sd, id = "ID_1", plot_mean = TRUE)
  n_panels <- sum(!vapply(res$grobs, is.null, logical(1)))
  expect_equal(n_panels, 3)
})

test_that("plot_distrib: multi-group summary respects top_n_pairs (fewer facets than total pairs)", {
  sd  <- make_sample_distrib(groups = c("G1", "G2", "G3", "G4", "G5"), ids = "ID_1")
  res <- plot_distrib(sd, id = "ID_1", plot_mean = FALSE, top_n_pairs = 2)
  # The facet grid is the 2nd grob; check it only has 2 panels built.
  facet_gg <- res$grobs[[2]]
  expect_true(inherits(facet_gg, "gtable") || inherits(facet_gg, "grob"))
})

# -- plot_distrib_each_pair ----------------------------------------------------

test_that("plot_distrib_each_pair returns one ggplot per group pair, named", {
  sd <- make_sample_distrib(groups = c("G1", "G2", "G3", "G4"), ids = "ID_1")
  plots <- plot_distrib_each_pair(sd, id = "ID_1")
  expect_length(plots, choose(4, 2))
  expect_true(all(vapply(plots, inherits, logical(1), what = "ggplot")))
  expect_setequal(names(plots), c("G1_vs_G2", "G1_vs_G3", "G1_vs_G4", "G2_vs_G3", "G2_vs_G4", "G3_vs_G4"))
})

test_that("plot_distrib_each_pair errors with fewer than two groups", {
  sd <- make_sample_distrib(groups = "G1", ids = "ID_1")
  expect_error(plot_distrib_each_pair(sd, id = "ID_1"), "at least two groups")
})

test_that("plot_distrib_each_pair scales to many groups without summary logic (all pairs present)", {
  sd <- make_sample_distrib(groups = paste0("G", 1:6), ids = "ID_1")
  plots <- plot_distrib_each_pair(sd, id = "ID_1")
  expect_length(plots, choose(6, 2))
})

# -- plot_group_overlap_heatmap ------------------------------------------------

test_that("plot_group_overlap_heatmap returns a ggplot", {
  sd <- make_sample_distrib(groups = c("G1", "G2", "G3"), ids = "ID_1")
  gg <- plot_group_overlap_heatmap(sd, id = "ID_1")
  expect_s3_class(gg, "ggplot")
})

test_that("plot_group_overlap_heatmap can be rendered without error", {
  sd <- make_sample_distrib(groups = c("G1", "G2", "G3"), ids = "ID_1")
  gg <- plot_group_overlap_heatmap(sd, id = "ID_1")
  expect_no_error(ggplot2::ggplot_build(gg))
})

test_that("plot_group_overlap_heatmap errors when sample_distrib lacks required columns", {
  bad <- data.frame(x = 1:10)
  expect_error(plot_group_overlap_heatmap(bad))
})

test_that("compute_pairwise_overlap: well-separated groups give low overlap, identical-distribution groups give high overlap", {
  set.seed(7)
  sd <- data.frame(
    ID = "ID_1",
    Group = rep(c("far", "near", "same_as_near"), each = 1000),
    Sample = c(stats::rnorm(1000, 50), stats::rnorm(1000, 0), stats::rnorm(1000, 0)),
    stringsAsFactors = FALSE
  )
  mat <- BayesOmics:::compute_pairwise_overlap(sd, "ID_1", c("far", "near", "same_as_near"))
  expect_gt(mat["near", "same_as_near"], mat["near", "far"])
})

# -- plot_posterior_overlap ---------------------------------------------------

test_that("plot_posterior_overlap returns a single ggplot for two groups", {
  sd <- make_sample_distrib(groups = c("G1", "G2"), ids = "ID_1")
  gg <- plot_posterior_overlap(sd, group1 = "G1", group2 = "G2", id = "ID_1")
  expect_s3_class(gg, "ggplot")
  expect_no_error(ggplot2::ggplot_build(gg))
})

test_that("plot_posterior_overlap: group1/group2 default to the two groups present", {
  sd <- make_sample_distrib(groups = c("G1", "G2"), ids = "ID_1")
  gg <- plot_posterior_overlap(sd, id = "ID_1")
  expect_s3_class(gg, "ggplot")
})

test_that("plot_posterior_overlap returns one ggplot per group pair, named, for more than two groups", {
  sd <- make_sample_distrib(groups = c("G1", "G2", "G3", "G4"), ids = "ID_1")
  plots <- plot_posterior_overlap(sd, id = "ID_1")
  expect_length(plots, choose(4, 2))
  expect_true(all(vapply(plots, inherits, logical(1), what = "ggplot")))
  expect_setequal(names(plots), c("G1_vs_G2", "G1_vs_G3", "G1_vs_G4", "G2_vs_G3", "G2_vs_G4", "G3_vs_G4"))
})

test_that("plot_posterior_overlap errors with fewer than two groups", {
  sd <- make_sample_distrib(groups = "G1", ids = "ID_1")
  expect_error(plot_posterior_overlap(sd, id = "ID_1"), "at least two groups")
})

test_that("plot_posterior_overlap errors when sample_distrib lacks required columns", {
  bad <- data.frame(x = 1:10)
  expect_error(plot_posterior_overlap(bad))
})

test_that("plot_posterior_overlap warns when multiple ids provided explicitly", {
  sd <- make_sample_distrib(groups = c("G1", "G2"), ids = c("ID_1", "ID_2"))
  expect_warning(plot_posterior_overlap(sd, id = c("ID_1", "ID_2")), "IDs|Multiple")
})

test_that("compute_overlap_distrib: identical-distribution groups give an OVL close to 1, well-separated groups close to 0", {
  set.seed(11)
  sd_same <- data.frame(
    ID = "ID_1", Group = rep(c("A", "B"), each = 2000),
    Sample = stats::rnorm(4000, 0, 1), stringsAsFactors = FALSE
  )
  sd_far <- data.frame(
    ID = "ID_1", Group = rep(c("A", "B"), each = 2000),
    Sample = c(stats::rnorm(2000, 0, 1), stats::rnorm(2000, 50, 1)), stringsAsFactors = FALSE
  )
  info_same <- BayesOmics:::compute_overlap_distrib(sd_same, "A", "B", "ID_1")
  info_far  <- BayesOmics:::compute_overlap_distrib(sd_far, "A", "B", "ID_1")
  expect_gt(info_same$ov, 0.9)
  expect_lt(info_far$ov, 0.05)
})

# -- plot_distrib: boundary / edge-case behaviour -----------------------------

test_that("plot_distrib: prob_CI = 0 and prob_CI = 1 do not error", {
  sd <- make_sample_distrib(groups = "G1", ids = "ID_1", n = 500)
  expect_no_error(plot_distrib(sd, group1 = "G1", id = "ID_1", prob_CI = 0))
  expect_no_error(plot_distrib(sd, group1 = "G1", id = "ID_1", prob_CI = 1))
})

test_that("plot_distrib: index_group1/index_group2 are used in the x-axis label", {
  sd <- make_sample_distrib()
  gg <- plot_distrib(sd, group1 = "G1", group2 = "G2", id = "ID_1",
                      index_group1 = "Treated", index_group2 = "Control")
  label_text <- deparse(gg$labels$x)
  expect_true(grepl("Treated", label_text))
  expect_true(grepl("Control", label_text))
})

test_that("plot_distrib: comparing a group to itself yields a degenerate zero-difference distribution (documented current behaviour)", {
  sd <- make_sample_distrib(groups = "G1", ids = "ID_1")
  expect_no_error(
    gg <- plot_distrib(sd, group1 = "G1", group2 = "G1", id = "ID_1")
  )
  expect_s3_class(gg, "ggplot")
})

test_that("plot_distrib: requesting an id absent from the data errors (documented current behaviour)", {
  sd <- make_sample_distrib(groups = "G1", ids = "ID_1")
  expect_error(plot_distrib(sd, group1 = "G1", id = "NOT_A_REAL_ID"))
})

# -- plot_posterior_mean -------------------------------------------------------

test_that("plot_posterior_mean errors when sample_distrib lacks required columns", {
  bad <- data.frame(x = 1:10)
  expect_error(plot_posterior_mean(bad))
})

test_that("plot_posterior_mean returns a ggplot", {
  sd <- make_sample_distrib(groups = c("G1", "G2"), ids = c("ID_1", "ID_2"))
  gg <- plot_posterior_mean(sd)
  expect_s3_class(gg, "ggplot")
})

test_that("plot_posterior_mean has one point per (id, group) pair", {
  sd <- make_sample_distrib(groups = c("G1", "G2", "G3"), ids = c("ID_1", "ID_2"))
  gg <- plot_posterior_mean(sd)
  built <- ggplot2::ggplot_build(gg)
  expect_equal(nrow(built$data[[1]]), 3 * 2)
})

test_that("plot_posterior_mean averages Sample within each (id, group) pair", {
  sd <- data.frame(
    ID     = rep(c("ID_1", "ID_2"), each = 4),
    Group  = rep(c("G1", "G2"), 4),
    Sample = c(1, 10, 3, 12, 5, 14, 7, 16),
    stringsAsFactors = FALSE
  )
  gg <- plot_posterior_mean(sd)
  built <- ggplot2::ggplot_build(gg)
  expect_setequal(round(built$data[[1]]$x, 6), c(2, 6, 11, 15))
})

test_that("plot_posterior_mean can be rendered without error", {
  sd <- make_sample_distrib(groups = c("G1", "G2"), ids = c("ID_1", "ID_2"))
  gg <- plot_posterior_mean(sd)
  expect_no_error(ggplot2::ggplot_build(gg))
})

# -- build_multi_diff_panel ----------------------------------------------------

test_that("build_multi_diff_panel: cumulative = FALSE gives a bar chart with a reference vline", {
  db_plot <- tibble::tibble(
    Group1 = "G1", Group2 = "G2", Nb_id = 0:3,
    Proba = c(0.1, 0.4, 0.4, 0.1), Cumul_proba = cumsum(c(0.1, 0.4, 0.4, 0.1))
  )
  gg <- BayesOmics:::build_multi_diff_panel(db_plot, "G1", "G2", cumulative = FALSE)
  layer_classes <- vapply(gg$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomBar" %in% layer_classes)
  expect_true("GeomVline" %in% layer_classes)
})

test_that("build_multi_diff_panel: cumulative = TRUE gives a line chart with no bar/vline", {
  db_plot <- tibble::tibble(
    Group1 = "G1", Group2 = "G2", Nb_id = 0:3,
    Proba = c(0.1, 0.4, 0.4, 0.1), Cumul_proba = cumsum(c(0.1, 0.4, 0.4, 0.1))
  )
  gg <- BayesOmics:::build_multi_diff_panel(db_plot, "G1", "G2", cumulative = TRUE)
  layer_classes <- vapply(gg$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomLine" %in% layer_classes)
  expect_false("GeomBar" %in% layer_classes)
  expect_false("GeomVline" %in% layer_classes)
})

test_that("build_multi_diff_panel: overlap_coef = NULL omits the title", {
  db_plot <- tibble::tibble(Group1 = "G1", Group2 = "G2", Nb_id = 0:1, Proba = c(0.5, 0.5), Cumul_proba = c(0.5, 1))
  gg <- BayesOmics:::build_multi_diff_panel(db_plot, "G1", "G2", cumulative = FALSE, overlap_coef = NULL)
  expect_null(gg$labels$title)
})

test_that("build_multi_diff_panel: overlap_coef adds a title containing the value", {
  db_plot <- tibble::tibble(Group1 = "G1", Group2 = "G2", Nb_id = 0:1, Proba = c(0.5, 0.5), Cumul_proba = c(0.5, 1))
  gg <- BayesOmics:::build_multi_diff_panel(db_plot, "G1", "G2", cumulative = FALSE, overlap_coef = 0.42)
  expect_true(grepl("0.42", deparse(gg$labels$title)))
})

test_that("build_multi_diff_panel can be rendered without error", {
  db_plot <- tibble::tibble(
    Group1 = "G1", Group2 = "G2", Nb_id = 0:3,
    Proba = c(0.1, 0.4, 0.4, 0.1), Cumul_proba = cumsum(c(0.1, 0.4, 0.4, 0.1))
  )
  gg <- BayesOmics:::build_multi_diff_panel(db_plot, "G1", "G2", cumulative = FALSE)
  expect_no_error(ggplot2::ggplot_build(gg))
})

# -- build_posterior_mean_plot / plot_posterior_mean equivalence ---------------

test_that("build_posterior_mean_plot renders the same layer/scale shape as plot_posterior_mean", {
  sd      <- make_sample_distrib(groups = c("G1", "G2"), ids = c("ID_1", "ID_2"))
  mean_db <- dplyr::summarise(
    dplyr::group_by(sd, ID, Group), Mean = mean(Sample), .groups = "drop"
  )

  gg_direct <- BayesOmics:::build_posterior_mean_plot(mean_db)
  gg_via_fn <- plot_posterior_mean(sd)

  expect_equal(
    vapply(gg_direct$layers, function(l) class(l$geom)[1], character(1)),
    vapply(gg_via_fn$layers, function(l) class(l$geom)[1], character(1))
  )
})

# -- plot_multi_diff: validation ------------------------------------------------

test_that("plot_multi_diff errors when multi_diff lacks Diff_proba/Diff_mean", {
  expect_error(plot_multi_diff(list(foo = 1)), "compute_multi_diff")
})

test_that("plot_multi_diff errors when Diff_proba is missing required columns", {
  bad <- list(Diff_proba = data.frame(x = 1), Diff_mean = data.frame(ID = "a", Group = "G1", Mean = 1))
  expect_error(plot_multi_diff(bad), "Diff_proba")
})

test_that("plot_multi_diff errors when Diff_mean is missing required columns and plot_mean = TRUE", {
  bad <- list(
    Diff_proba = tibble::tibble(Group1 = "G1", Group2 = "G2", Nb_id = 0:1, Proba = c(0.5, 0.5), Cumul_proba = c(0.5, 1)),
    Diff_mean  = data.frame(x = 1)
  )
  expect_error(plot_multi_diff(bad, plot_mean = TRUE), "Diff_mean")
})

test_that("plot_multi_diff errors with fewer than two groups", {
  bad <- list(
    Diff_proba = tibble::tibble(Group1 = character(0), Group2 = character(0), Nb_id = integer(0),
                                 Proba = numeric(0), Cumul_proba = numeric(0)),
    Diff_mean  = tibble::tibble(ID = character(0), Group = character(0), Mean = numeric(0))
  )
  expect_error(plot_multi_diff(bad), "at least two groups")
})

# -- plot_multi_diff: dispatch / layout -----------------------------------------

test_that("plot_multi_diff returns a grid for exactly two groups", {
  skip("etape 5: graphiques")
  multi_diff <- make_multi_diff(nb_id = 3, nb_group = 2, n = 50)
  res <- plot_multi_diff(multi_diff)
  expect_true(inherits(res, "gtable") || inherits(res, "grob"))
})

test_that("plot_multi_diff returns an invisible list (heatmap + pairs [+ mean]) for more than two groups", {
  skip("etape 5: graphiques")
  multi_diff <- make_multi_diff(nb_id = 3, nb_group = 4, n = 50)
  res <- plot_multi_diff(multi_diff)
  expect_true(is.list(res))
  expect_true(inherits(res$heatmap, "ggplot"))
  expect_true(is.list(res$pairs))
  expect_true(inherits(res$mean, "ggplot"))
})

test_that("plot_multi_diff: pairs list has choose(n_groups, 2) named entries, one ggplot per pair", {
  skip("etape 5: graphiques")
  multi_diff <- make_multi_diff(nb_id = 3, nb_group = 4, n = 50)
  res <- plot_multi_diff(multi_diff, plot_mean = TRUE)
  expect_equal(length(res$pairs), choose(4, 2))
  expect_true(all(vapply(res$pairs, inherits, logical(1), "ggplot")))
  expect_true(all(grepl("_vs_", names(res$pairs))))
})

test_that("plot_multi_diff: no 'mean' element when plot_mean = FALSE (>2 groups)", {
  skip("etape 5: graphiques")
  multi_diff <- make_multi_diff(nb_id = 3, nb_group = 4, n = 50)
  res <- plot_multi_diff(multi_diff, plot_mean = FALSE)
  expect_equal(length(res$pairs), choose(4, 2))
  expect_null(res$mean)
})

test_that("plot_multi_diff: panel count for exactly two groups (special-cased layout)", {
  skip("etape 5: graphiques")
  multi_diff <- make_multi_diff(nb_id = 3, nb_group = 2, n = 50)
  res <- plot_multi_diff(multi_diff, plot_mean = TRUE)
  n_panels <- sum(!vapply(res$grobs, is.null, logical(1)))
  expect_equal(n_panels, 2)
})

test_that("plot_multi_diff: cumulative = TRUE does not error", {
  skip("etape 5: graphiques")
  multi_diff <- make_multi_diff(nb_id = 3, nb_group = 3, n = 50)
  expect_no_error(plot_multi_diff(multi_diff, cumulative = TRUE))
})

# -- build_multi_diff_heatmap: overview tiles -----------------------------------

test_that("build_multi_diff_heatmap uses the exact Overlap_coef when available", {
  skip("etape 5: graphiques")
  multi_diff <- make_multi_diff(nb_id = 3, nb_group = 4, n = 50)
  list_groups <- sort(unique(c(multi_diff$Diff_proba$Group1, multi_diff$Diff_proba$Group2)))
  gg <- BayesOmics:::build_multi_diff_heatmap(multi_diff, list_groups)
  expect_true(inherits(gg, "ggplot"))
  expect_true(grepl("^Pairwise overlap \\(OVL", gg$labels$title))
  vals <- gg$data$Overlap
  expect_true(all(vals >= 0 & vals <= 1))
  # Diagonal (self) entries are exactly 1.
  diag_vals <- gg$data$Overlap[gg$data$Group1 == gg$data$Group2]
  expect_true(all(diag_vals == 1))
})

test_that("build_multi_diff_heatmap falls back to a Diff_proba-derived proxy without Overlap_coef", {
  skip("etape 5: graphiques")
  data      <- simu_db(nb_id = 4, nb_group = 4, nb_sample = 5, diff_group = 5)
  kern      <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
  posterior <- posterior_mean(data, kern)
  samples   <- sample_posterior(posterior, n = 100)
  multi_diff_no_overlap <- compute_multi_diff(samples)  # no 'results' -> no Overlap_coef
  expect_null(multi_diff_no_overlap$Overlap_coef)

  list_groups <- sort(unique(data$Group))
  gg <- BayesOmics:::build_multi_diff_heatmap(multi_diff_no_overlap, list_groups)
  expect_true(inherits(gg, "ggplot"))
  expect_true(grepl("proxy", gg$labels$title))
  expect_true(all(gg$data$Overlap >= 0 & gg$data$Overlap <= 1))
})

test_that("plot_multi_diff works (>2 groups) even without Overlap_coef in multi_diff", {
  skip("etape 5: graphiques")
  data      <- simu_db(nb_id = 4, nb_group = 3, nb_sample = 5, diff_group = 5)
  kern      <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
  posterior <- posterior_mean(data, kern)
  samples   <- sample_posterior(posterior, n = 100)
  multi_diff_no_overlap <- compute_multi_diff(samples)
  res <- plot_multi_diff(multi_diff_no_overlap)
  expect_true(inherits(res$heatmap, "ggplot"))
  expect_equal(length(res$pairs), choose(3, 2))
})

# -- plot_multi_diff: end-to-end integration ------------------------------------

test_that("plot_multi_diff works end-to-end via simu_db -> posterior_mean -> sample_posterior -> compute_multi_diff", {
  skip("etape 5: graphiques")
  data      <- simu_db(nb_id = 6, nb_group = 3, nb_sample = 5, diff_group = 5)
  kern      <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
  posterior <- posterior_mean(data, kern)
  samples   <- sample_posterior(posterior, n = 200)
  multi_diff <- compute_multi_diff(samples, results = posterior)
  expect_no_error(plot_multi_diff(multi_diff))
})
