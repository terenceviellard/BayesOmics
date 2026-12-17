# Plot the posterior distributions of the groups at one position

The densities of the posterior mean of every group on the same panel.
With two groups the overlapping coefficient is given in the subtitle.

## Usage

``` r
plot_posterior_overlap(
  posterior,
  position = NULL,
  feature = NULL,
  groups = NULL
)
```

## Arguments

- posterior:

  The result of
  [`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md).

- position:

  One position, see
  [`plot_group_diff`](https://terenceviellard.github.io/BayesOmics/reference/plot_group_diff.md).
  By default the first one.

- feature:

  The Feature to plot. By default the first one (its name is in the
  title).

- groups:

  The groups to compare. By default all of them.

## Value

A `ggplot`.

## Examples

``` r
data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
plot_posterior_overlap(posterior_mean(data, kern))
```
