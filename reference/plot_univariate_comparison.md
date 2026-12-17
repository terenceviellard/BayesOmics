# Compare two groups position by position

Each position is compared on its own, from the two posterior
distributions: their overlapping coefficient (default), or the
probability that the mean of the second group of the pair exceeds that
of the first. With one input the values are drawn along the input; with
two inputs as a map. Without input and with several Features (and no
`feature`), the Features are drawn along the x axis, sorted by the
value.

## Usage

``` r
plot_univariate_comparison(
  posterior,
  pairs = NULL,
  feature = NULL,
  measure = c("ovl", "probability"),
  threshold = NULL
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

- measure:

  `"ovl"` (default) or `"probability"`.

- threshold:

  Optional. Positions beyond it are highlighted: an overlap below
  `threshold`, or a probability above `threshold` or below
  `1 - threshold`. No threshold by default.

## Value

A `ggplot`.

## Examples

``` r
data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5, diff_group = 3)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
plot_univariate_comparison(posterior_mean(data, kern), threshold = 0.2)
```
