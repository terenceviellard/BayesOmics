# Print a BayesOmics Posterior Object

Pretty-prints the result of
[`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md):
for each group, the posterior mean and the posterior covariance, both
truncated to the first `max_positions` positions.

## Usage

``` r
# S3 method for class 'bayesomics_posterior'
print(x, digits = 3, max_positions = 10, ...)
```

## Arguments

- x:

  A list returned by
  [`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md).

- digits:

  Number of significant digits used when rounding. Defaults to `3`.

- max_positions:

  Number of positions shown (mean and covariance). Defaults to `10`.

- ...:

  Unused, included for S3 consistency.

## Value

`x`, invisibly.
