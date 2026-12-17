# Plot the covariance between positions given by the kernel

The kernel matrix \\\Sigma\\ of a posterior, without its white noise
terms, as a covariance (never a correlation). Positions are ordered by
Block and by input, with a line between Blocks and, with two inputs,
between the values of the second one.

## Usage

``` r
plot_covariance(posterior, feature = NULL)
```

## Arguments

- posterior:

  The result of
  [`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md).

- feature:

  The Feature to plot. By default the first one (its name is in the
  title).

## Value

A `ggplot`; one panel per group when each group has its own kernel.

## Examples

``` r
data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 10) +
  keRnel::white_noise_kernel(noise = 1)
plot_covariance(posterior_mean(data, kern))
```
