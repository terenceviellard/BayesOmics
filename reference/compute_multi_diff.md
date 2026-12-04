# Compute the Multivariate Distribution of Group Differences

For every pair of groups present in `draws`, computes the empirical
distribution (over posterior draws) of the number of positions at which
group 1's draw exceeds group 2's – a multivariate, uncertainty-aware
complement to the scalar returned by
[`group_diff`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md).

The draws of two groups are paired by their `Iter` value (see
[`sample_posterior`](https://terenceviellard.github.io/BayesOmics/reference/sample_posterior.md)),
so the row order of `draws` does not matter.

## Usage

``` r
compute_multi_diff(draws)
```

## Arguments

- draws:

  A data frame from
  [`sample_posterior`](https://terenceviellard.github.io/BayesOmics/reference/sample_posterior.md),
  with columns `Group`, `Iter`, `Draw` and the input columns (if any).
  With a `Feature` column every Feature is analysed on its own.

## Value

A list with elements:

- `Diff_proba`:

  A tibble with columns `Group1`, `Group2`, `Nb_position` (from 0 to the
  number of shared positions), `Proba` (the probability mass at that
  count) and `Cumul_proba` (its cumulative sum).

- `Diff_mean`:

  A tibble with the input columns (if any), `Group` and `Mean`, the
  posterior mean of each (position, group) pair.

With a `Feature` column in `draws`, a list named by Feature with one
such list per Feature, and `$log` (see
[`print.bayesomics_diff_set`](https://terenceviellard.github.io/BayesOmics/reference/print.bayesomics_diff_set.md)).

## Examples

``` r
data <- simu_db(nb_position = 8, nb_group = 3, nb_sample = 5, diff_group = 5)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
posterior <- posterior_mean(data, kern)
draws <- sample_posterior(posterior, n = 500)
multi_diff <- compute_multi_diff(draws)
multi_diff$Diff_proba
#> NULL
```
