# 01 · Basic pipeline: comparing two groups with a spatial kernel

``` r

library(keRnel)
library(BayesOmics)
library(ggplot2)
```

You have two groups, one covariate (`Input`), for instance time, per
feature, and want to know whether – and where – the groups differ. This
is the shortest path through the full pipeline: simulate, fit, compare,
visualize.

## Simulate

``` r

set.seed(1)
kern_true <- variance_kernel(variance = 10) * se_kernel(length_scale = 100)
data <- simu_db_kernel(
  kernel        = kern_true,
  nb_position   = 6,
  nb_group      = 2,
  nb_sample     = 8,
  diff_group    = 3,
  var_sample    = 3,
  range_input   = c(0, 200),
  integer_input = TRUE,
  input_grid    = TRUE
)
head(data)
#>     Feature Group Sample Input   Output
#> 1 Feature_1     1      1     0 22.74129
#> 2 Feature_1     1      1    40 23.86233
#> 3 Feature_1     1      1    80 21.92447
#> 4 Feature_1     1      1   120 27.06826
#> 5 Feature_1     1      1   160 26.79674
#> 6 Feature_1     1      1   200 24.78897
```

The table is in long format: `Feature`, `Group`, `Sample`, `Input` and
`Output`. A *position* is one value of `Input` (here 6 of them, e.g. 6
times); a *Feature* is one analysed series (a protein, a gene…). Each
Feature is analysed on its own, so the results below are indexed by
Feature – here there is only one.

``` r

ggplot(data, aes(Input, Output, color = Group, group = interaction(Group, Sample))) +
  geom_line(alpha = 0.4) +
  geom_point(size = 1)
```

![](basic_pipeline_files/figure-html/unnamed-chunk-3-1.png)

Each line is one replicate; the two groups’ vertical offset is the
differential signal the rest of this example tries to recover and
quantify.

## Fit the kernel

A Squared Exponential (SE) term captures the correlation between
positions; a white-noise term absorbs measurement noise and keeps the
resulting covariance well-conditioned (see the kernel-choice article for
other kernels and why the noise term matters).
[`fit_kernel()`](https://terenceviellard.github.io/BayesOmics/reference/fit_kernel.md)
estimates the hyperparameters by maximum likelihood, with one kernel
shared by the groups:

``` r

kern <- variance_kernel(variance = 1) * se_kernel(length_scale = 50) +
  white_noise_kernel(noise = 1)

fit <- fit_kernel(data, kern)
fit
#> <BayesOmics kernel fit> 1 of 1 Feature(s) fitted
#>    Feature variance length_scale noise converged
#>  Feature_1    5.733        101.5 1.034      TRUE
#> log: empty
```

## Compute posteriors and compare

[`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
takes the data and the fitted kernel (the prior mean `mu_0` defaults to
the mean of the Feature, and `lambda_0` to 1).
[`group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md)
compares every pair of groups with a distance between their posteriors:

``` r

posterior <- posterior_mean(data, fit)
group_diff(posterior)
#> <BayesOmics comparisons> 1 of 1 Feature(s)
#> Metric: normalised_metric(wasserstein_metric(), power = 0.5) 
#> 
#> -- Feature Feature_1 --
#>          1        2
#> 1 0.000000 3.480014
#> 2 3.480014 0.000000
#> 
#> log: empty
```

By default the distance is a normalised Wasserstein distance: 0 means
identical posteriors (no differential signal) and it grows with the
separation of the groups. See the metric-choice article for the
alternatives.

## Visualize one position

``` r

samples <- sample_posterior(posterior, n = 2000)
plot_posterior_overlap(samples, group1 = "1", group2 = "2", position = 80)
```

![](basic_pipeline_files/figure-html/unnamed-chunk-6-1.png)

`position = 80` is the position whose `Input` is 80 (leaving it out
takes the first one). The shaded region is the overlap of the two
groups’ posteriors at that position; a position can also be given by its
label, e.g. `"Input=80"`.

## How many positions differ?

The single-position view above does not say whether the difference is
localized or spread across the whole region.
[`compute_multi_diff()`](https://terenceviellard.github.io/BayesOmics/reference/compute_multi_diff.md)
answers that from the posterior draws: the empirical probability that
group 1 exceeds group 2 on `k` out of the 6 positions, plotted by
[`plot_multi_diff()`](https://terenceviellard.github.io/BayesOmics/reference/plot_multi_diff.md)
alongside the posterior mean at every position. Its result is indexed by
Feature, and the plot takes one Feature:

``` r

multi_diff <- compute_multi_diff(samples)
plot_multi_diff(multi_diff[["Feature_1"]])
```

![](basic_pipeline_files/figure-html/unnamed-chunk-7-1.png)

The bar chart is concentrated almost entirely at `k = 0`, not spread
uniformly across `0`-`6`: at almost every position, group 2’s draw
exceeds group 1’s. This is what a clear, consistent differential signal
looks like – the same direction of effect at nearly every position.

## Takeaways

- The pipeline is always four calls:
  [`fit_kernel()`](https://terenceviellard.github.io/BayesOmics/reference/fit_kernel.md)
  -\>
  [`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
  -\>
  [`group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md)
  -\> a plot function.
- This example fixes every other variable: two groups, one covariate, a
  kernel shared across groups. Each is relaxed in a separate article.

## Related

[Univariate
mode](https://terenceviellard.github.io/BayesOmics/articles/univariate.md)
(no covariate at all) – [Pooled vs. non-pooled
fitting](https://terenceviellard.github.io/BayesOmics/articles/pooled_vs_nonpooled.md)
(one kernel per group) – [Comparing more than two
groups](https://terenceviellard.github.io/BayesOmics/articles/multi_group.md).
