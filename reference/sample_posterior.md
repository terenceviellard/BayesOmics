# Draw from the Posterior Distribution of Each Group

Samples `n` draws from the (multivariate normal) posterior of every
group and returns them in long format, one row per group, position and
draw.

## Usage

``` r
sample_posterior(results, n = 500)
```

## Arguments

- results:

  The object returned by
  [`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md):
  one posterior or, for data with a `Feature` column, the posteriors of
  all the Features (their draws are stacked in one table).

- n:

  Number of draws per group (default 500).

## Value

A data frame with columns `Feature` (only if the data had one), `Group`,
one column per input (named as in the data; none in univariate mode),
`Iter` (the draw number, `1` to `n`) and `Draw` (the sampled value). The
draws of one group at all its positions come from the same joint draw
when they share the same `Iter`, so the row order does not matter.

## Examples

``` r
data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
posterior <- posterior_mean(data, kern)
draws <- sample_posterior(posterior, n = 100)
head(draws)
#>     Feature Group    Input Iter     Draw
#> 1 Feature_1     1 1.609995    1 14.09796
#> 2 Feature_1     1 1.609995    2 13.31388
#> 3 Feature_1     1 1.609995    3 14.52389
#> 4 Feature_1     1 1.609995    4 14.31298
#> 5 Feature_1     1 1.609995    5 13.03472
#> 6 Feature_1     1 1.609995    6 14.62838
```
