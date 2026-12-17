# Plot the distance between every pair of groups

A full group by group matrix, darker where the groups differ more. Over
all positions the value is a distance
([`group_diff`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md));
at one `position` it is the overlapping coefficient of the two posterior
distributions (1 = identical), shaded the same way round.

## Usage

``` r
plot_group_diff(
  posterior,
  feature = NULL,
  groups = NULL,
  metric = NULL,
  position = NULL,
  threshold = NULL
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

  The groups to compare. By default all of them.

- metric:

  A `distance_metric`, over all positions. Default: the normalised
  2-Wasserstein distance,
  `normalised_metric(wasserstein_metric(), power = 0.5)`.

- position:

  One position: the value of the single input, a label, or a named list
  such as `list(time = 8, dose = 1)`. By default all positions are used.

- threshold:

  Optional. Outlines the pairs beyond it: a distance above `threshold`,
  or, with `position`, an overlap below it.

## Value

A `ggplot`.

## Examples

``` r
data <- simu_db(nb_position = 8, nb_group = 4, nb_sample = 5, diff_group = 2)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
posterior <- posterior_mean(data, kern)
plot_group_diff(posterior)

plot_group_diff(posterior, position = posterior[[1]]$positions$label[1])
```
