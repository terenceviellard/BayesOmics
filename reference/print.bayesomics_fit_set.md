# Print the Kernels Fitted for Several Features or Blocks

Table of the fitted hyperparameters of the result of
[`fit_kernel`](https://terenceviellard.github.io/BayesOmics/reference/fit_kernel.md)
on data with a `Feature` and/or a `Block` column (one row per Feature
and Block, and per group with `pooled = FALSE`), then a one-line summary
of the `log`. The kernel of one Feature is `x[["<Feature>"]]` (itself
indexed by Block when there are Blocks); `x$table` is the table and
`x$log` the log. The whole object can be given to
[`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
as `kern`.

## Usage

``` r
# S3 method for class 'bayesomics_fit_set'
print(x, digits = 4, ...)

# S3 method for class 'bayesomics_block_kernels'
print(x, digits = 4, ...)
```

## Arguments

- x:

  The result of
  [`fit_kernel`](https://terenceviellard.github.io/BayesOmics/reference/fit_kernel.md)
  with a `Feature` or `Block` column.

- digits:

  Significant digits shown. Default 4.

- ...:

  Unused.

## Value

`x`, invisibly.
