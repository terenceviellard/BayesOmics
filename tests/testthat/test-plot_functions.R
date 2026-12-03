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
  sd      <- make_draws(c("G1", "G2"), n_pos = 2)
  mean_db <- dplyr::summarise(
    dplyr::group_by(sd, Input, Group), Mean = mean(Draw), .groups = "drop"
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
