geoms <- function(gg) vapply(gg$layers, function(l) class(l$geom)[1], character(1))

md <- function(nb_group, n_pos = 3, n = 80) compute_multi_diff(make_draws(as.character(seq_len(nb_group)), n_pos = n_pos, n = n))

# -- build_multi_diff_panel ----------------------------------------------------

panel_data <- tibble::tibble(
  Group1 = "G1", Group2 = "G2", Nb_position = 0:3,
  Proba = c(0.1, 0.4, 0.4, 0.1), Cumul_proba = cumsum(c(0.1, 0.4, 0.4, 0.1))
)

# -- build_posterior_mean_plot / plot_posterior_mean equivalence ---------------

test_that("build_posterior_mean_plot renders the same layer/scale shape as plot_posterior_mean", {
  sd      <- make_draws(c("G1", "G2"), n_pos = 2)
  mean_db <- dplyr::summarise(
    dplyr::group_by(sd, Input, Group), Mean = mean(Draw), .groups = "drop"
  )
  expect_equal(geoms(BayesOmics:::build_posterior_mean_plot(mean_db)), geoms(plot_posterior_mean(sd)))
})

# -- plot_multi_diff: validation ------------------------------------------------

# -- plot_multi_diff: dispatch / layout -----------------------------------------

# -- build_multi_diff_heatmap: overview tiles -----------------------------------

# -- end to end ---------------------------------------------------------------------
