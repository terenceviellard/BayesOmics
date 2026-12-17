# Which plot for which question

``` r

library(keRnel)
library(BayesOmics)
```

| Question | Function |
|----|----|
| What do the data look like? | [`plot_data()`](https://terenceviellard.github.io/BayesOmics/reference/plot_data.md) |
| What does the model believe about each group? | [`plot_trajectory()`](https://terenceviellard.github.io/BayesOmics/reference/plot_trajectory.md) |
| At which positions do two groups differ? | [`plot_univariate_comparison()`](https://terenceviellard.github.io/BayesOmics/reference/plot_univariate_comparison.md) |
| How do the groups look at one position? | [`plot_posterior_overlap()`](https://terenceviellard.github.io/BayesOmics/reference/plot_posterior_overlap.md) |
| How many positions go the same way? | [`plot_multi_diff()`](https://terenceviellard.github.io/BayesOmics/reference/plot_multi_diff.md) |
| Which groups are far from each other? | [`plot_group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/plot_group_diff.md) |
| How are the scores spread over the Features? | [`plot_scores()`](https://terenceviellard.github.io/BayesOmics/reference/plot_scores.md) |
| What does the kernel link together? | [`plot_covariance()`](https://terenceviellard.github.io/BayesOmics/reference/plot_covariance.md) |

All of them take the result of
[`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md),
except
[`plot_data()`](https://terenceviellard.github.io/BayesOmics/reference/plot_data.md),
which takes the data. Each returns one ordinary `ggplot`, so you can add
your own layers, labels or themes with `+`.

## Common arguments

- `feature =`: the Feature to show. Without it the first one is taken,
  and its name is in the title.
- `groups =`: the groups to draw, at most 6 where colour identifies
  them.
- `pairs =`: the pairs to compare, needed with more than two groups.
- A group keeps its colour from one plot to the next.

## Data and posterior

``` r

set.seed(1)
data <- simu_db_kernel(kernel = variance_kernel(variance = 10) * se_kernel(length_scale = 80),
                       nb_position = 8, nb_group = 2, nb_sample = 8, diff_group = 3,
                       var_sample = 3, range_input = c(0, 200), integer_input = TRUE,
                       input_grid = TRUE)
kern <- variance_kernel(variance = 10) * se_kernel(length_scale = 50) +
  white_noise_kernel(noise = 3)
posterior <- posterior_mean(data, kern)

plot_data(data)
```

![](plots_files/figure-html/unnamed-chunk-2-1.png)

``` r

plot_trajectory(posterior, bands = TRUE)
```

![](plots_files/figure-html/unnamed-chunk-2-2.png)

[`plot_trajectory()`](https://terenceviellard.github.io/BayesOmics/reference/plot_trajectory.md)
also takes `draws = 20`, to add posterior trajectories, and
`data = data`, to overlay the observations.

## Comparing

``` r

plot_univariate_comparison(posterior, threshold = 0.2)
```

![](plots_files/figure-html/unnamed-chunk-3-1.png)

``` r

plot_univariate_comparison(posterior, measure = "probability", threshold = 0.95)
```

![](plots_files/figure-html/unnamed-chunk-3-2.png)

``` r

plot_posterior_overlap(posterior)
```

![](plots_files/figure-html/unnamed-chunk-3-3.png)

``` r

plot_multi_diff(posterior)
```

![](plots_files/figure-html/unnamed-chunk-3-4.png)

``` r

plot_group_diff(posterior)
```

![](plots_files/figure-html/unnamed-chunk-3-5.png)

[`plot_multi_diff()`](https://terenceviellard.github.io/BayesOmics/reference/plot_multi_diff.md)
counts over all positions; `positions =` restricts it, for instance
`positions = list(Input = data$Input[1])`.

## The kernel

``` r

plot_covariance(posterior)
```

![](plots_files/figure-html/unnamed-chunk-4-1.png)

The white noise of the kernel is left out: what remains is the
covariance that links one position to another.

## Related

[Basic
pipeline](https://terenceviellard.github.io/BayesOmics/articles/basic_pipeline.md)
– [More than two
groups](https://terenceviellard.github.io/BayesOmics/articles/multi_group.md)
– [Interpreting
scores](https://terenceviellard.github.io/BayesOmics/articles/interpret_scores.md).
