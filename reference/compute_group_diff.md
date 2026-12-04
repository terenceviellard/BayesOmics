# Compute a Pairwise Group-Difference Metric

For every pair of groups in `results`, aligns their posterior
means/covariances by position and evaluates `metric` via
[`evaluate_metric`](https://terenceviellard.github.io/BayesOmics/reference/evaluate_metric.md).
The two groups being compared must cover the same set of positions (an
error naming the differing positions is raised otherwise).

## Usage

``` r
compute_group_diff(results, metric, max_groups_warn = 50, max_dim_warn = 500)
```

## Arguments

- results:

  The object returned by
  [`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md).

- metric:

  A `distance_metric` object, e.g.
  [`wasserstein_metric()`](https://terenceviellard.github.io/BayesOmics/reference/wasserstein_metric.md),
  [`kl_metric()`](https://terenceviellard.github.io/BayesOmics/reference/kl_metric.md),
  [`ovl_metric()`](https://terenceviellard.github.io/BayesOmics/reference/ovl_metric.md)
  (a single position only).

- max_groups_warn:

  Emit a warning about the \\O(G^2 d^3)\\ cost of the underlying matrix
  operations if the number of groups exceeds this. Defaults to `50`.

- max_dim_warn:

  Emit the same warning if the number of positions \\d\\ exceeds this.
  Defaults to `500`.

## Value

With a `Feature` column in the data (a set of posteriors), a list named
by Feature of the matrices described next, with `$log` (see
[`print.bayesomics_diff_set`](https://terenceviellard.github.io/BayesOmics/reference/print.bayesomics_diff_set.md));
a group absent from a Feature gives `NA` in its row and column.
Otherwise, a square matrix of metric values, one row/column per group.
The diagonal is each group's self-comparison value (computed via
`evaluate_metric`, so it is `1` for
[`ovl_metric`](https://terenceviellard.github.io/BayesOmics/reference/ovl_metric.md)
and `0` for distance-like metrics, without special-casing). For metrics
where
[`is_symmetric_metric`](https://terenceviellard.github.io/BayesOmics/reference/evaluate_metric.md)
is `FALSE` (e.g.
[`kl_metric`](https://terenceviellard.github.io/BayesOmics/reference/kl_metric.md)),
the matrix itself is not symmetric.

## Examples

``` r
data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5, diff_group = 5)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
posterior <- posterior_mean(data, kern)
compute_group_diff(posterior, mahalanobis_metric())
#> <BayesOmics comparisons> 1 of 1 Feature(s)
#> 
#> -- Feature Feature_1 --
#>          1        2
#> 1  0.00000 28.98912
#> 2 28.98912  0.00000
#> 
#> log: empty
```
