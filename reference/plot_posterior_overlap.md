# Plot overlaid posterior distributions and their overlap

At one position, plot both groups' posterior density curves on the
*same* panel (unlike
[`plot_distrib`](https://terenceviellard.github.io/BayesOmics/reference/plot_distrib.md),
which plots the distribution of their *difference*), with the region
where the two densities overlap shaded and labelled with the overlapping
coefficient.

Same pairwise logic as
[`plot_distrib_each_pair`](https://terenceviellard.github.io/BayesOmics/reference/plot_distrib_each_pair.md):
for exactly two groups (given by `group1`/`group2`, or the only two
present), a single `ggplot` is returned; for more than two groups (with
neither given), every pairwise comparison is returned as a named list of
`ggplot` objects.

## Usage

``` r
plot_posterior_overlap(
  draws,
  group1 = NULL,
  group2 = NULL,
  position = NULL,
  feature = NULL
)
```

## Arguments

- draws:

  A data frame from
  [`sample_posterior`](https://terenceviellard.github.io/BayesOmics/reference/sample_posterior.md).

- group1, group2:

  The groups to compare. If both are `NULL` (default) they are inferred
  from `draws` (see Description).

- position:

  The position to plot, see
  [`plot_group_overlap_heatmap`](https://terenceviellard.github.io/BayesOmics/reference/plot_group_overlap_heatmap.md).

- feature:

  The Feature to plot, when `draws` contains several.

## Value

Either a single `ggplot` (two groups), or a named list of `ggplot`
objects, one per group pair, named `"<group1>_vs_<group2>"` (more than
two groups).

## Examples

``` r
data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
posterior <- posterior_mean(data, kern)
draws <- sample_posterior(posterior, n = 500)
plot_posterior_overlap(draws, group1 = "1", group2 = "2", position = unique(draws$Input)[1])
```
