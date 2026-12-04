# 07 · Comparing groups with different sample sizes

``` r

library(keRnel)
library(BayesOmics)
library(ggplot2)
```

One condition is cheap to sample, the other is rare or expensive – the
two groups end up with very different replicate counts. This is fully
supported: a group’s posterior scale is `n_obs + lambda_0`, using only
*that group’s own* replicate count. The only real requirement is that
both groups share the same `Input` positions (so they can be compared at
all) – nothing requires the same `N`.

## Simulate an unbalanced design

3 replicates for `Rare`, 15 for `Abundant`:

``` r

set.seed(7)
kern_true <- variance_kernel(variance = 10) * se_kernel(length_scale = 80)
data <- simu_db_kernel(
  kernel        = kern_true,
  nb_position   = 6,
  nb_group      = 2,
  nb_sample     = c(3, 15),
  diff_group    = 0.8,
  var_sample    = 5,
  range_input   = c(0, 200),
  group_labels  = c("Rare", "Abundant"),
  integer_input = TRUE,
  input_grid    = TRUE
)
ggplot(data, aes(Input, Output, color = Group, group = interaction(Group, Sample))) +
  geom_line(alpha = 0.4) +
  geom_point(size = 1)
```

![](unequal_sample_size_files/figure-html/unnamed-chunk-2-1.png)

`Rare` has visibly fewer lines than `Abundant` – the asymmetry the rest
of this example works through.

## Fit and compare, as usual

``` r

kern <- variance_kernel(variance = 1) * se_kernel(length_scale = 50) +
  white_noise_kernel(noise = 1)
fit       <- fit_kernel(data, kern)
posterior <- posterior_mean(data, fit)
```

Each group’s own scale reflects its own sample size:

``` r

groups <- posterior[["Feature_1"]]$groups   # the posterior of the (only) Feature
c(Rare = groups$Rare$scale, Abundant = groups$Abundant$scale)
#>     Rare Abundant 
#>        4       16
group_diff(posterior)
#> <BayesOmics comparisons> 1 of 1 Feature(s)
#> Metric: normalised_metric(wasserstein_metric(), power = 0.5) 
#> 
#> -- Feature Feature_1 --
#>              Rare Abundant
#> Rare     0.000000 2.227494
#> Abundant 2.227494 0.000000
#> 
#> log: empty
```

`Rare` has scale `4` (`3 + lambda_0`), `Abundant` has scale `16`
(`15 + lambda_0`) – `Rare`’s posterior is proportionally wider, and the
distance above already accounts for that difference correctly.

## Visualize the width difference

``` r

samples <- sample_posterior(posterior, n = 2000)
plot_posterior_overlap(samples, group1 = "Rare", group2 = "Abundant", position = 80)
```

![](unequal_sample_size_files/figure-html/unnamed-chunk-5-1.png)

`Rare`’s density is visibly wider than `Abundant`’s – fewer replicates,
less certainty about the mean – even though both are centered where the
simulated effect places them.

## Takeaways

- Unequal `nb_sample` across groups needs no special handling: fit and
  compare exactly as in the balanced case.
- What *is* required is that both groups are measured at the same
  `Input` positions – not the same replicate count.

## Related

[Basic
pipeline](https://terenceviellard.github.io/BayesOmics/articles/basic_pipeline.md)
– [Comparing more than two
groups](https://terenceviellard.github.io/BayesOmics/articles/multi_group.md).
