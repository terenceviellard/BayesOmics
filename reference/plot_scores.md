# Plot the distribution of the group differences over all Features

One score per Feature and pair of groups
([`group_diff`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md)),
as a histogram.

## Usage

``` r
plot_scores(posterior, pairs = NULL, metric = NULL, threshold = NULL)
```

## Arguments

- posterior:

  The result of
  [`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
  on data with a `Feature` column.

- pairs:

  A list of pairs of groups, one panel each. Needed with more than two
  groups.

- metric:

  A `distance_metric`. Default: the normalised 2-Wasserstein distance.

- threshold:

  Optional. Draws a line and gives the number of Features above it.

## Value

A `ggplot`; its `data` holds the score of every Feature.

## Examples

``` r
data <- simu_db(nb_feature = 30, nb_position = 4, nb_group = 2, nb_sample = 5)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
plot_scores(posterior_mean(data, kern), threshold = 1)
```
