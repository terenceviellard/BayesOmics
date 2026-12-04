# Plot a multivariate summary of group differences

For every pair of groups present in `multi_diff`, shows the distribution
of the number of positions at which group1's posterior draw exceeds
group2's (see
[`compute_multi_diff`](https://terenceviellard.github.io/BayesOmics/reference/compute_multi_diff.md)).
It complements the one-position view of
[`plot_distrib`](https://terenceviellard.github.io/BayesOmics/reference/plot_distrib.md)
with a region-wide, uncertainty-aware summary of whether two groups
differ.

The result is a `bayesomics_plots` object (printing stacks its plots on
one page, each element is an ordinary `ggplot`):

- **two groups**: `$pair` (the distribution panel) and, if
  `plot_mean = TRUE`, `$mean`;

- **more than two groups**: `$heatmap` (one tile per pair, the balance
  of the distribution: 1 when neither group is systematically above, 0
  when one always is) and, if `plot_mean = TRUE`, `$mean`. Every pair
  panel is also available, uncapped, in `$pairs`, a named list of
  `ggplot`s (`"<group1>_vs_<group2>"`) that is not part of the stacked
  page, e.g. `plot_multi_diff(multi_diff)$pairs[["1_vs_2"]]`.

## Usage

``` r
plot_multi_diff(multi_diff, plot_mean = TRUE, cumulative = FALSE)
```

## Arguments

- multi_diff:

  The result of
  [`compute_multi_diff`](https://terenceviellard.github.io/BayesOmics/reference/compute_multi_diff.md)
  for one Feature: a list with elements `Diff_proba` and `Diff_mean`
  (when the draws have a `Feature` column the result has one such list
  per Feature: give `multi_diff[["<Feature>"]]`).

- plot_mean:

  Whether to add the posterior mean against the input, coloured by group
  (see
  [`plot_posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/plot_posterior_mean.md)).
  Defaults to `TRUE`.

- cumulative:

  Whether each pair panel shows the cumulative distribution (`TRUE`) or
  the probability mass (`FALSE`, default) of the number of positions.

## Value

A `bayesomics_plots` object, see Description.

## Examples

``` r
data <- simu_db(nb_position = 8, nb_group = 3, nb_sample = 5, diff_group = 5)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
posterior <- posterior_mean(data, kern)
draws <- sample_posterior(posterior, n = 500)
multi_diff <- compute_multi_diff(draws)          # one result per Feature
out <- plot_multi_diff(multi_diff[["Feature_1"]])  # plots handle one Feature
out              # the heatmap and the mean plot, stacked

out$pairs[["1_vs_2"]]  # one pair in detail
```
