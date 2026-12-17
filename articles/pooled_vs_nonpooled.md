# 04 · Pooled vs. non-pooled: one kernel for every group, or one per group

``` r

library(BayesOmics)
library(keRnel)
library(ggplot2)
```

`fit_kernel(data, kern, pooled = )` decides whether a kernel is fit
once, shared across every group (`pooled = TRUE`, the default), or
independently, one fit per group (`pooled = FALSE`). Here, `Treatment`
has a genuinely *larger kernel variance* than `Control` – still the same
shared `length_scale`. The rest of the framework is agnostic to this
choice, whether in univariate or multivariate analyses. For analyses
with few replicates, the “pooled” option is preferred to improve the
quality of the kernel estimate.

## Data

The data have no `Feature` column, so the results below are a single
kernel (or a list of kernels, one per group) rather than a set indexed
by Feature.

``` r

set.seed(2)
nb_position <- 15
positions <- matrix(sort(runif(nb_position, 0, 30)), ncol = 1)

kern_control   <- variance_kernel(variance = 1) * se_kernel(length_scale = 5)
kern_treatment <- variance_kernel(variance = 4) * se_kernel(length_scale = 5)

make_group_kernel <- function(kern_true, label, nb_sample = 10, var_sample = 0.3) {
  Sigma <- evaluate(kern_true, positions, positions) + var_sample * diag(nb_position)
  L <- t(chol(Sigma))
  do.call(rbind, lapply(seq_len(nb_sample), function(s) {
    y <- 10 + as.vector(L %*% rnorm(nb_position))
    data.frame(Group = label, Sample = s, Input = positions[, 1], Output = y)
  }))
}
data <- rbind(
  make_group_kernel(kern_control,   "Control"),
  make_group_kernel(kern_treatment, "Treatment")
)
```

## Fit both ways

The template includes a white-noise term to absorb the measurement
noise:

``` r

kern_template <- variance_kernel(variance = 1) * se_kernel(length_scale = 3) +
  white_noise_kernel(noise = 0.3)

kern_pooled   <- fit_kernel(data, kern_template, pooled = TRUE)
kern_by_group <- fit_kernel(data, kern_template, pooled = FALSE)

get_trainable_params(kern_pooled)
#>     variance length_scale        noise 
#>    1.4422766    5.5284847    0.1622964
lapply(kern_by_group, get_trainable_params)
#> $Control
#>     variance length_scale        noise 
#>    0.6267854    4.5129114    0.1040319 
#> 
#> $Treatment
#>     variance length_scale        noise 
#>    2.2096041    5.8273013    0.2190698
```

`pooled = FALSE` returns a named list with one kernel per group. It
recovers each group’s own `variance` (the ratio is close to the true
`4`); `pooled = TRUE` compromises on a single value in between, since it
assumes one kernel is shared.

## Use the fits in the posterior

[`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
accepts either form and uses the kernel of each group:

``` r

group_diff(posterior_mean(data, kern_pooled))
#> Metric: normalised_metric(wasserstein_metric(), power = 0.5) 
#> 
#>             Control Treatment
#> Control   0.0000000 0.4400714
#> Treatment 0.4400714 0.0000000
group_diff(posterior_mean(data, kern_by_group))
#> Metric: normalised_metric(wasserstein_metric(), power = 0.5) 
#> 
#>             Control Treatment
#> Control   0.0000000 0.4910924
#> Treatment 0.4910924 0.0000000
```

## Visualizing the fitted kernels

[`plot_covariance()`](https://terenceviellard.github.io/BayesOmics/reference/plot_covariance.md)
shows the covariance that a fitted kernel gives between the positions,
without its white noise. One shared kernel gives one matrix; one kernel
per group gives one matrix per group, the panels sharing one colour
scale:

``` r

plot_covariance(posterior_mean(data, kern_pooled))
```

![](pooled_vs_nonpooled_files/figure-html/unnamed-chunk-5-1.png)

``` r

plot_covariance(posterior_mean(data, kern_by_group))
```

![](pooled_vs_nonpooled_files/figure-html/unnamed-chunk-5-2.png)

The `Treatment` matrix is brighter than the `Control` one: its variance
is larger. The pooled matrix has its own colour scale (compare the
legends): its largest value lies between those of the two groups.

## Takeaways

- `pooled` means the same thing in `fit_kernel(data, kern, pooled = )`
  and in `posterior_mean(data, kern = NULL, pooled = )` for the
  closed-form fit: one fit shared across every group, or one independent
  fit per group.
- Non-pooled fitting is more faithful when groups genuinely differ (in
  noise, or in the kernel’s own hyperparameters). The comparison
  functions work in that case too: the groups simply have different
  covariances, and the metric (e.g. the Wasserstein distance) handles
  them.

## Related

[Interpreting
scores](https://terenceviellard.github.io/BayesOmics/articles/interpret_scores.md)
– [Basic
pipeline](https://terenceviellard.github.io/BayesOmics/articles/basic_pipeline.md).
