# 02 · Univariate mode: comparing two groups with no input

``` r

library(BayesOmics)
library(ggplot2)
```

You have two groups of replicate measurements on a single quantity – no
covariate axis at all (e.g. one protein’s abundance, or a single summary
score). There is nothing for a kernel to correlate against, so supplying
no `Input` column switches
[`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
into univariate mode: each group is treated as a single position.

## Data

``` r

set.seed(1)
data <- simu_db(univariate = TRUE, nb_group = 2, nb_sample = 12,
                 diff_group = 1.5, var_sample = 4)
data$Group <- factor(data$Group, levels = c(1, 2), labels = c("Control", "Treatment"))
head(data)
#>     Feature   Group Sample   Output
#> 1 Feature_1 Control      1 12.62297
#> 2 Feature_1 Control      2 15.93503
#> 3 Feature_1 Control      3 15.82029
#> 4 Feature_1 Control      4 14.10472
#> 5 Feature_1 Control      5 10.19553
#> 6 Feature_1 Control      6 11.41830
```

``` r

ggplot(data, aes(Group, Output, color = Group)) +
  geom_jitter(width = 0.1, size = 2)
```

![](univariate_files/figure-html/unnamed-chunk-3-1.png)

## Fit and compare

No `kern` is supplied either: with a single position per group,
[`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
fits a closed-form residual-variance kernel itself.

``` r

posterior <- posterior_mean(data, mu_0 = mean(data$Output), lambda_0 = 1)
group_diff(posterior)
#> <BayesOmics comparisons> 1 of 1 Feature(s)
#> Metric: normalised_metric(wasserstein_metric(), power = 0.5) 
#> 
#> -- Feature Feature_1 --
#>             Control Treatment
#> Control   0.0000000 0.9920914
#> Treatment 0.9920914 0.0000000
#> 
#> log: empty
```

The warning above (“No input column … univariate mode”) is expected – it
confirms the mode switch rather than signalling a mistake. The results
are indexed by Feature because the simulated data have a `Feature`
column.

## Visualize the difference

With a single position per group,
[`plot_posterior_overlap()`](https://terenceviellard.github.io/BayesOmics/reference/plot_posterior_overlap.md)
shows both groups’ posterior densities, with the region of overlap
shaded:

``` r

samples <- sample_posterior(posterior, n = 2000)
plot_posterior_overlap(samples, group1 = "Control", group2 = "Treatment")
```

![](univariate_files/figure-html/unnamed-chunk-5-1.png)

## Takeaways

- Univariate mode means the `Input` column is *absent* (`Feature` is
  optional).
- Everything downstream
  ([`group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md),
  the metric family, the plots) works unchanged – a single position is
  just a group with `nb_position = 1`.

## Related

[Basic
pipeline](https://terenceviellard.github.io/BayesOmics/articles/basic_pipeline.md)
(the general case with an input) – [Pooled vs. non-pooled
fitting](https://terenceviellard.github.io/BayesOmics/articles/pooled_vs_nonpooled.md).
