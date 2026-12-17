# Plot the posterior mean of every group

With one input, one line per group along the input; with two inputs, one
map per group on a shared colour scale; without input, one point and its
95% interval per group. Positions of different Blocks are never joined.

## Usage

``` r
plot_trajectory(
  posterior,
  feature = NULL,
  groups = NULL,
  bands = FALSE,
  draws = 0,
  data = NULL
)
```

## Arguments

- posterior:

  The result of
  [`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md).

- feature:

  The Feature to plot. By default the first one (its name is in the
  title).

- groups:

  The groups to plot (at most 6). By default all of them.

- bands:

  Add the pointwise 95% credible band (one input only).

- draws:

  Number of posterior trajectories to add (one input only). Default 0.

- data:

  Optionally the observations, in the format given to
  [`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md),
  to overlay them (not on maps).

## Value

A `ggplot`.

## Examples

``` r
data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
posterior <- posterior_mean(data, kern)
plot_trajectory(posterior, bands = TRUE, data = data)
```
