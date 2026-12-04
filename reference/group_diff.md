# Compare the Groups of a Posterior, with a Sensible Default Metric

A convenience wrapper around
[`compute_group_diff`](https://terenceviellard.github.io/BayesOmics/reference/compute_group_diff.md).
By default the metric is
[`normalised_metric`](https://terenceviellard.github.io/BayesOmics/reference/normalised_metric.md)`(`[`wasserstein_metric`](https://terenceviellard.github.io/BayesOmics/reference/wasserstein_metric.md)`(), power = 0.5)`:
a per-position-normalised distance that keeps growing informatively with
the number of positions instead of collapsing toward a degenerate value
(see the "Choice of metric" article). Supply `metric` to use another
one; the result then equals
[`compute_group_diff`](https://terenceviellard.github.io/BayesOmics/reference/compute_group_diff.md).

The returned matrix carries the metric used (as a label) and prints it
above the matrix, so the default is never silently invisible.

## Usage

``` r
group_diff(results, metric = NULL, ...)
```

## Arguments

- results:

  The object returned by
  [`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md).

- metric:

  A `distance_metric` object, or `NULL` (default) for the normalised
  Wasserstein distance.

- ...:

  Forwarded to
  [`compute_group_diff`](https://terenceviellard.github.io/BayesOmics/reference/compute_group_diff.md)
  (e.g. `max_groups_warn`, `max_dim_warn`).

## Value

With a `Feature` column in the data, a list named by Feature of the
matrices described next, with the metric label and `$log` (see
[`print.bayesomics_diff_set`](https://terenceviellard.github.io/BayesOmics/reference/print.bayesomics_diff_set.md)).
Otherwise, a `group_diff_result` object: the same matrix
[`compute_group_diff`](https://terenceviellard.github.io/BayesOmics/reference/compute_group_diff.md)
returns (still usable as a plain matrix, e.g. `result["g1", "g2"]`),
with an extra `"metric_label"` attribute and its own `print` method.

## Examples

``` r
data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5, diff_group = 5)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
posterior <- posterior_mean(data, kern)
group_diff(posterior)                    # normalised Wasserstein distance
#> <BayesOmics comparisons> 1 of 1 Feature(s)
#> Metric: normalised_metric(wasserstein_metric(), power = 0.5) 
#> 
#> -- Feature Feature_1 --
#>         1       2
#> 1 0.00000 3.86264
#> 2 3.86264 0.00000
#> 
#> log: empty
group_diff(posterior, kl_metric())       # explicit metric
#> <BayesOmics comparisons> 1 of 1 Feature(s)
#> Metric: kl_metric(direction = 1to2) 
#> 
#> -- Feature Feature_1 --
#>               1             2
#> 1 -1.251377e-04  3.399767e+02
#> 2  3.399767e+02 -1.251377e-04
#> 
#> log: empty
```
