# Plot a heatmap of pairwise group overlap coefficients

At one position, compute and display an empirical overlapping
coefficient (the area of intersection of the two groups' posterior
density estimates) between every pair of groups, as a group x group
heatmap. It gives a constant-size overview of how differentiated every
pair is at that position, whatever the number of groups.

## Usage

``` r
plot_group_overlap_heatmap(draws, position = NULL, feature = NULL, digits = 2)
```

## Arguments

- draws:

  A data frame from
  [`sample_posterior`](https://terenceviellard.github.io/BayesOmics/reference/sample_posterior.md).

- position:

  The position to plot: `NULL` (default, the first one), a number (the
  value of the single input), a label such as `"Input_day=14"`, or a
  named list of input values, `list(Input_day = 14, Input_pos = 1)`.

- feature:

  The Feature to plot, when `draws` contains several.

- digits:

  Number of decimal digits shown on each tile. Defaults to `2`.

## Value

A `ggplot` object: a tiled heatmap of groups x groups, filled by the
overlapping coefficient (1 = identical distributions, 0 = fully
separated).

## Examples

``` r
data <- simu_db(nb_position = 8, nb_group = 4, nb_sample = 5, diff_group = 4)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
posterior <- posterior_mean(data, kern)
draws <- sample_posterior(posterior, n = 500)
plot_group_overlap_heatmap(draws, position = unique(draws$Input)[1])
```
