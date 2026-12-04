# Plot the posterior mean as a function of the input

Display the posterior mean of every group (the mean of its draws)
against the input, one coloured line with points per group. This is a
region-wide view of the posterior profile, complementing the
per-position distribution plots of
[`plot_distrib`](https://terenceviellard.github.io/BayesOmics/reference/plot_distrib.md).

With several inputs, the first one (or `input`) is on the x-axis and
there is one panel per value of the others. In a univariate analysis (no
input column) there is one point per group.

## Usage

``` r
plot_posterior_mean(draws, feature = NULL, input = NULL)
```

## Arguments

- draws:

  A data frame from
  [`sample_posterior`](https://terenceviellard.github.io/BayesOmics/reference/sample_posterior.md).

- feature:

  The Feature to plot, when `draws` contains several. Not needed
  otherwise.

- input:

  Name of the input column for the x-axis (not case-sensitive). Default:
  the first input.

## Value

A `ggplot` object.

## Examples

``` r
data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
posterior <- posterior_mean(data, kern)
draws <- sample_posterior(posterior, n = 500)
plot_posterior_mean(draws)
```
