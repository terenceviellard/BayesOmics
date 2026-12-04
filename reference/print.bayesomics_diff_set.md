# Print Comparisons or Draws Differences of Several Features

Prints the result of
[`group_diff`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md),
[`compute_group_diff`](https://terenceviellard.github.io/BayesOmics/reference/compute_group_diff.md),
[`compute_group_diff_samples`](https://terenceviellard.github.io/BayesOmics/reference/compute_group_diff_samples.md)
or
[`compute_multi_diff`](https://terenceviellard.github.io/BayesOmics/reference/compute_multi_diff.md)
when the input has a `Feature` column: one result per Feature, in a list
named by Feature. The first `max_features` are shown, followed by the
summary of the `log` (`x$log`). The result of one Feature is
`x[["<Feature>"]]`. A group absent from a Feature gives `NA` in its row
and column.

## Usage

``` r
# S3 method for class 'bayesomics_diff_set'
print(x, max_features = 3, ...)
```

## Arguments

- x:

  A result with one element per Feature.

- max_features:

  Number of Features shown. Default 3.

- ...:

  Passed to the print method of each element.

## Value

`x`, invisibly.
