# 08 · Using a kernel other than Squared Exponential

``` r

library(keRnel)
library(BayesOmics)
library(ggplot2)
```

The SE kernel assumes very smooth correlation. Nothing else in the
pipeline depends on that choice – swapping the constructor is enough.

| Kernel | Use when |
|----|----|
| [`matern12_kernel()`](https://rdrr.io/pkg/keRnel/man/matern_kernels.html) | Rough, non-smooth correlation |
| [`matern32_kernel()`](https://rdrr.io/pkg/keRnel/man/matern_kernels.html), [`matern52_kernel()`](https://rdrr.io/pkg/keRnel/man/matern_kernels.html) | Intermediate smoothness, more realistic than SE for noisy biological signal |
| `periodic_kernel(length_scale, period)` | Cyclical structure (e.g. circadian, seasonal) |
| [`linear_kernel()`](https://rdrr.io/pkg/keRnel/man/linear_kernel.html) | A trend rather than a bump/dip |

Two worked examples below. Each shows the covariance matrix the kernel
gives between the actual positions, with
[`keRnel::plot_kernel()`](https://rdrr.io/pkg/keRnel/man/plot_kernel.html):
this is what the model assumes about which positions behave alike.

## Matern 3/2: rougher than SE

``` r

set.seed(6)
kern_true <- variance_kernel(variance = 10) * matern32_kernel(length_scale = 60)
data <- simu_db_kernel(kernel = kern_true, nb_position = 15, nb_group = 2, nb_sample = 8,
                        diff_group = 3, var_sample = 3, range_input = c(0, 200),
                        integer_input = TRUE, input_grid = TRUE)
plot_kernel(matern32_kernel(length_scale = 60), unique(data$Input))
```

![](kernel_choice_files/figure-html/unnamed-chunk-2-1.png)

``` r

kern <- variance_kernel(variance = 1) * matern32_kernel(length_scale = 50) +
  white_noise_kernel(noise = 1)
fit       <- fit_kernel(data, kern)
posterior <- posterior_mean(data, fit)
group_diff(posterior)
#> <BayesOmics comparisons> 1 of 1 Feature(s)
#> Metric: normalised_metric(wasserstein_metric(), power = 0.5) 
#> 
#> -- Feature Feature_1 --
#>          1        2
#> 1 0.000000 2.646277
#> 2 2.646277 0.000000
#> 
#> log: empty
```

## Periodic: cyclical structure

Same calls, `periodic_kernel(length_scale, period)` – correlation now
oscillates with distance instead of only decaying:

``` r

set.seed(6)
kern_true <- variance_kernel(variance = 10) * periodic_kernel(length_scale = 1, period = 40)
data <- simu_db_kernel(kernel = kern_true, nb_position = 30, nb_group = 2, nb_sample = 8,
                        diff_group = 3, var_sample = 3, range_input = c(0, 200),
                        integer_input = TRUE, input_grid = TRUE)
plot_kernel(periodic_kernel(length_scale = 1, period = 40), unique(data$Input))
```

![](kernel_choice_files/figure-html/unnamed-chunk-4-1.png)

``` r

kern <- variance_kernel(variance = 1) * periodic_kernel(length_scale = 1, period = 40) +
  white_noise_kernel(noise = 1)
fit       <- fit_kernel(data, kern)
posterior <- posterior_mean(data, fit)
group_diff(posterior)
#> <BayesOmics comparisons> 1 of 1 Feature(s)
#> Metric: normalised_metric(wasserstein_metric(), power = 0.5) 
#> 
#> -- Feature Feature_1 --
#>          1        2
#> 1 0.000000 2.651865
#> 2 2.651865 0.000000
#> 
#> log: empty
```

The diagonal bands repeat every ~40 units: positions one period apart
are as correlated as neighbours. An SE or Matern kernel could not
produce this pattern regardless of its length scale.

## Takeaways

- The kernel constructor is the only thing that changes between kernel
  choices –
  [`fit_kernel()`](https://terenceviellard.github.io/BayesOmics/reference/fit_kernel.md),
  [`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
  and every downstream metric are constructor-agnostic.
- The matrix of a kernel is a direct preview of the correlation
  structure the fit will assume: a kernel that only decays with distance
  cannot capture periodic data, and vice versa.
- Every kernel here still benefits from a `+ white_noise_kernel(...)`
  term for the same numerical-stability reason as the SE case.

## Related

[Basic
pipeline](https://terenceviellard.github.io/BayesOmics/articles/basic_pipeline.md)
– [Input with more than one
dimension](https://terenceviellard.github.io/BayesOmics/articles/multi_dim_input.md).
