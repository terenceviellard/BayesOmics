# Plot the observations before any model

The replicates and their mean. With one input, points and the mean of
every group along it; with two inputs, one map of dots per group,
coloured by the mean of the replicates; without input, the points and
the mean of every group.

## Usage

``` r
plot_data(data, feature = NULL, groups = NULL)
```

## Arguments

- data:

  A data frame in the format given to
  [`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md).

- feature:

  The Feature to plot. By default the first one (its name is in the
  title).

- groups:

  The groups to plot (at most 6). By default all of them.

## Value

A `ggplot`.

## Examples

``` r
plot_data(simu_db(nb_position = 8, nb_group = 2, nb_sample = 5))
```
