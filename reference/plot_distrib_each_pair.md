# Plot each pairwise group comparison separately

Return one difference-of-means posterior plot per pair of groups, as a
named list of `ggplot` objects, with no summary or selection logic
whatever the number of groups. Use it to inspect or save every pairwise
comparison (e.g. one figure per pair in a report), as opposed to the
automatic top-N summary of
[`plot_distrib`](https://terenceviellard.github.io/BayesOmics/reference/plot_distrib.md).

## Usage

``` r
plot_distrib_each_pair(
  draws,
  position = NULL,
  feature = NULL,
  prob_CI = 0.95,
  show_prob = TRUE,
  mean_bar = TRUE
)
```

## Arguments

- draws:

  A data frame from
  [`sample_posterior`](https://terenceviellard.github.io/BayesOmics/reference/sample_posterior.md).

- position:

  The position to plot, see
  [`plot_group_overlap_heatmap`](https://terenceviellard.github.io/BayesOmics/reference/plot_group_overlap_heatmap.md).

- feature:

  The Feature to plot, when `draws` contains several.

- prob_CI:

  A number between 0 and 1, the level of the credible interval. See
  [`plot_distrib`](https://terenceviellard.github.io/BayesOmics/reference/plot_distrib.md).

- show_prob:

  Whether to display the probability labels. See
  [`plot_distrib`](https://terenceviellard.github.io/BayesOmics/reference/plot_distrib.md).

- mean_bar:

  Whether to display the vertical bar at 0. See
  [`plot_distrib`](https://terenceviellard.github.io/BayesOmics/reference/plot_distrib.md).

## Value

A named list of `ggplot` objects, one per group pair, named
`"<group1>_vs_<group2>"`.

## Examples

``` r
data <- simu_db(nb_position = 8, nb_group = 4, nb_sample = 5, diff_group = 4)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
posterior <- posterior_mean(data, kern)
draws <- sample_posterior(posterior, n = 500)
plots <- plot_distrib_each_pair(draws, position = unique(draws$Input)[1])
names(plots)
#> [1] "1_vs_2" "1_vs_3" "1_vs_4" "2_vs_3" "2_vs_4" "3_vs_4"
```
