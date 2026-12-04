# Print the Posteriors of Several Features

Summary table of the result of
[`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
on data with a `Feature` column: one row per Feature (number of Blocks
if the data has a `Block` column, positions, replicates per group,
status), then a one-line summary of the `log`. The posterior of one
Feature is `x[["<Feature>"]]`, an ordinary posterior; `x$log` lists the
errors and warnings met in the loop and `x$prior` the prior used for
each Feature (and Block).

## Usage

``` r
# S3 method for class 'bayesomics_posterior_set'
print(x, ...)
```

## Arguments

- x:

  The result of
  [`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
  with a `Feature` column.

- ...:

  Unused.

## Value

`x`, invisibly.
