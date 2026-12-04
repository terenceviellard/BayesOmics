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

ggplot(data, aes(Input, Output, color = Group, group = interaction(Group, Sample))) +
  geom_line(alpha = 0.4) +
  geom_point(size = 1)
```

![](multi_group_files/figure-html/unnamed-chunk-3-1.png)

`Dose1` and `Dose2` visually overlap across most of the region, while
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

At a single position, the same information is a small `g x g` tile plot
(here the overlap of the posteriors) – useful once you want to compare
many positions’ matrices side by side rather than reading numbers:

``` r

samples <- sample_posterior(posterior, n = 2000)
plot_group_overlap_heatmap(samples, position = 80)
```

![](multi_group_files/figure-html/unnamed-chunk-5-1.png)

## Every pairwise comparison at once

[`plot_multi_diff()`](https://terenceviellard.github.io/BayesOmics/reference/plot_multi_diff.md)
is not capped at two groups either. With more than two groups it shows
an at-a-glance overview immediately (a heatmap, one tile per pair, plus
the posterior-mean panel) and returns every individual pair’s full panel
for inspection on demand – no cap, never crammed into one shared grid:

``` r

multi_diff <- compute_multi_diff(samples)  # one result per Feature
out <- plot_multi_diff(multi_diff[["Feature_1"]])  # displays the heatmap + mean panel above
```

``` r

out$pairs[["Dose1_vs_Dose2"]]
```

![](multi_group_files/figure-html/unnamed-chunk-7-1.png)

`Dose1`-`Dose2` is the one panel closest to a uniform spread across
`0`-`6`; every other pair leans toward one extreme, matching the heatmap
above.

## Takeaways

- [`group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md)/[`compute_group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/compute_group_diff.md)
  return a full `g x g` matrix for any number of groups – there is no
  special two-group code path.
- Groups with the same underlying effect show up directly as a small
  pairwise distance, without needing a separate equivalence test.
- [`plot_multi_diff()`](https://terenceviellard.github.io/BayesOmics/reference/plot_multi_diff.md)’s
  heatmap is a quick overview: drill into `out$pairs[[...]]` for each
  pair’s full panel.

## Related

[Basic
pipeline](https://terenceviellard.github.io/BayesOmics/articles/basic_pipeline.md)
– [Pooled vs. non-pooled
fitting](https://terenceviellard.github.io/BayesOmics/articles/pooled_vs_nonpooled.md)
– [Several covariance
structures](https://terenceviellard.github.io/BayesOmics/articles/covariance_structures.md)
(for many positions).
