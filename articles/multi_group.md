# 05 · Comparing more than two groups

``` r

library(keRnel)
library(BayesOmics)
library(ggplot2)
```

Nothing in the pipeline changes when there are more than two groups:
every function below is the same call as in the two-group case. What
changes is how to read the result – a `g x g` matrix instead of a single
number, and a compact plot to go with it. A four-arm dose-response
design, where two doses happen to produce the same effect:

## Simulate and fit

``` r

set.seed(2)
kern_true <- variance_kernel(variance = 10) * se_kernel(length_scale = 80)
data <- simu_db_kernel(
  kernel        = kern_true,
  nb_position   = 6,
  nb_group      = 4,
  nb_sample     = 8,
  diff_group    = c(0, 5, 5, 10),
  var_sample    = 3,
  range_input   = c(0, 200),
  group_labels  = c("Control", "Dose1", "Dose2", "Dose3"),
  integer_input = TRUE,
  input_grid    = TRUE
)

kern <- variance_kernel(variance = 1) * se_kernel(length_scale = 50) +
  white_noise_kernel(noise = 1)
fit       <- fit_kernel(data, kern)
posterior <- posterior_mean(data, fit)
```

``` r

plot_data(data)
```

![](multi_group_files/figure-html/unnamed-chunk-3-1.png)

``` r

plot_trajectory(posterior)
```

![](multi_group_files/figure-html/unnamed-chunk-3-2.png)

`Dose1` and `Dose2` largely overlap across most of the region, while
`Control` and `Dose3` sit clearly apart – the same pattern the pairwise
matrix below quantifies.

## Read the pairwise matrix

``` r

group_diff(posterior)
#> <BayesOmics comparisons> 1 of 1 Feature(s)
#> Metric: normalised_metric(wasserstein_metric(), power = 0.5) 
#> 
#> -- Feature Feature_1 --
#>          Control    Dose1    Dose2    Dose3
#> Control 0.000000 2.932738 5.171820 8.259141
#> Dose1   2.932738 0.000000 2.384562 5.523992
#> Dose2   5.171820 2.384562 0.000000 3.440236
#> Dose3   8.259141 5.523992 3.440236 0.000000
#> 
#> log: empty
```

The matrix is symmetric with 0s on the diagonal (a group’s distance to
itself). Read it row/column by row/column: `Dose1`-`Dose2` stands out as
the least separated off-diagonal pair (clearly the smallest off-diagonal
distance), consistent with both having the same simulated effect
(`diff_group = 5`) – every other pair is farther apart.

## One-position heatmap

[`plot_group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/plot_group_diff.md)
draws this matrix, darker where the groups differ more. At a single
position it shows the overlap of the posteriors instead, shaded the same
way round:

``` r

plot_group_diff(posterior)
```

![](multi_group_files/figure-html/unnamed-chunk-5-1.png)

``` r

plot_group_diff(posterior, position = 80)
```

![](multi_group_files/figure-html/unnamed-chunk-5-2.png)

## Position by position

With more than two groups, say which pairs to compare:

``` r

plot_univariate_comparison(posterior, pairs = list(c("Control", "Dose1"), c("Control", "Dose3")),
                           threshold = 0.2)
```

![](multi_group_files/figure-html/unnamed-chunk-6-1.png)

## How many positions differ, pair by pair

[`plot_multi_diff()`](https://terenceviellard.github.io/BayesOmics/reference/plot_multi_diff.md)
shows, for each pair you ask for, the distribution of the number of
positions where the second group is above the first:

``` r

plot_multi_diff(posterior, pairs = list(c("Control", "Dose1"), c("Dose1", "Dose2"), c("Control", "Dose3")))
```

![](multi_group_files/figure-html/unnamed-chunk-7-1.png)

`Dose3` is above `Control` at all 6 positions in nearly every draw. The
two other pairs are less clear-cut: all 6 positions is still the most
likely count, but lower counts keep some probability. A count says how
many positions go the same way, not by how much: for the size of the
difference, read the matrix above.

## Takeaways

- [`group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md)/[`compute_group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/compute_group_diff.md)
  return a full `g x g` matrix for any number of groups – there is no
  special two-group code path.
- Groups with the same underlying effect show up directly as a small
  pairwise distance, without needing a separate equivalence test.
- With more than two groups,
  [`plot_multi_diff()`](https://terenceviellard.github.io/BayesOmics/reference/plot_multi_diff.md)
  asks which pairs to compare.

## Related

[Basic
pipeline](https://terenceviellard.github.io/BayesOmics/articles/basic_pipeline.md)
– [Pooled vs. non-pooled
fitting](https://terenceviellard.github.io/BayesOmics/articles/pooled_vs_nonpooled.md)
– [Several covariance
structures](https://terenceviellard.github.io/BayesOmics/articles/covariance_structures.md)
(for many positions).
