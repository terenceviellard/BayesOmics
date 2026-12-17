# Plot the number of positions where a group is above another

The multivariate view of a comparison: the distribution of the number of
positions at which the second group of a pair is above the first, over
joint draws from the two posteriors, so that the correlation between
positions is kept. The red line marks half of the positions.

## Usage

``` r
plot_multi_diff(
  posterior,
  pairs = NULL,
  feature = NULL,
  positions = NULL,
  n = 10000
)
```

## Arguments

- posterior:

  The result of
  [`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md).

- pairs:

  A list of pairs of groups, one panel each. Needed with more than two
  groups.

- feature:

  The Feature to plot. By default the first one (its name is in the
  title).

- positions:

  Optional: the positions to count over, e.g. `list(age = 12)` or
  `list(time = c(8, 12))`. By default all of them.

- n:

  Number of draws. Default 10000.

## Value

A `ggplot`; its `data` holds the probability of every count.

## Details

The distribution is estimated from `n` draws: use
[`set.seed()`](https://rdrr.io/r/base/Random.html) to reproduce it.
[`compute_multi_diff`](https://terenceviellard.github.io/BayesOmics/reference/compute_multi_diff.md)
gives the same numbers as a table, counting the positions where the
*first* group is above.

## Examples

``` r
data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5, diff_group = 3)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
plot_multi_diff(posterior_mean(data, kern), n = 2000)
```
