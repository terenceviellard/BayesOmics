# 10 · Several covariance structures in one analysis

``` r

library(keRnel)
library(BayesOmics)
library(ggplot2)
```

By default one kernel describes the correlation between all the
positions of a Feature. That assumes the whole Feature has the same
covariance structure, which is not always true: a Feature can have a
smooth region and a rough one, or span regions that behave unrelatedly.
Adding a **`Block`** column to the data splits the positions into
independent blocks: each block gets **its own kernel** (its own
variance, length scale and noise), and the blocks are combined into one
posterior. There is no separate function to call:
[`fit_kernel()`](https://terenceviellard.github.io/BayesOmics/reference/fit_kernel.md)
and
[`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
read the column.

As a side effect, each block is a smaller matrix to fit and invert,
which is what makes very long Features tractable.

## Two regions with different structures

One Feature measured at 24 positions in two groups. The first 12
positions (`smooth`) follow a long length scale: neighbouring positions
are strongly correlated. The last 12 (`rough`) follow a short one:
positions are almost unrelated. The groups differ strongly in the first
region and weakly in the second.

``` r

set.seed(9)
simulate_region <- function(kern, range, diff_group, block) {
  d <- simu_db_kernel(kernel = kern, nb_position = 12, nb_group = 2, nb_sample = 8,
                      diff_group = diff_group, var_sample = 2, range_input = range,
                      integer_input = TRUE, input_grid = TRUE)
  d$Block <- block
  d
}
smooth <- simulate_region(variance_kernel(variance = 10) * se_kernel(length_scale = 60),
                          c(0, 110), diff_group = 3, block = "smooth")
rough  <- simulate_region(variance_kernel(variance = 10) * se_kernel(length_scale = 6),
                          c(130, 240), diff_group = 0.5, block = "rough")
data <- rbind(smooth, rough)
head(data, 3)
#>     Feature Group Sample Input   Output  Block
#> 1 Feature_1     1      1     0 22.34374 smooth
#> 2 Feature_1     1      1    10 21.20565 smooth
#> 3 Feature_1     1      1    20 21.78046 smooth
```

``` r

ggplot(data[data$Sample %in% 1:3, ],
       aes(Input, Output, color = Group, group = interaction(Group, Sample))) +
  geom_line(alpha = 0.5) +
  geom_point(size = 1) +
  facet_wrap(~Block, scales = "free_x")
```

![](covariance_structures_files/figure-html/unnamed-chunk-3-1.png)

The left curves are smooth, the right ones jump from one position to the
next.

## One kernel for everything, or one per Block

Without the `Block` column, a single kernel has to compromise between
the two regions:

``` r

kern <- variance_kernel(variance = 1) * se_kernel(length_scale = 30) +
  white_noise_kernel(noise = 1)
single <- fit_kernel(data[names(data) != "Block"], kern)
single
#> <BayesOmics kernel fit> 1 of 1 Feature(s) fitted
#>    Feature variance length_scale noise converged
#>  Feature_1    1.789        55.25 3.469      TRUE
#> log: empty
```

With the `Block` column, each region gets its own fit:

``` r

fit <- fit_kernel(data, kern)
fit
#> <BayesOmics kernel fit> 1 of 1 Feature(s) fitted
#>    Feature  Block variance length_scale     noise converged
#>  Feature_1 smooth    4.553        82.05     1.045      TRUE
#>  Feature_1  rough    5.788        5.476 3.108e-05      TRUE
#> log: empty
```

The `smooth` block recovers a long length scale (the true one is 60),
the `rough` block a short one (the true one is 6) and almost no noise,
where the single kernel sits in between and describes neither region
well.

## Compute the posterior and compare

``` r

post <- posterior_mean(data, fit)
post
#> <BayesOmics posterior> 1 Feature(s), 2 group(s), input: Input
#>    Feature blocks positions replicates status
#>  Feature_1      2        24      8 / 8     ok
#> log: empty
```

The blocks are concatenated into one posterior: positions are named
`<block> / <input>`, and the covariance of a group is block-diagonal.
The comparison and the draws work as usual:

``` r

group_diff(post)
#> <BayesOmics comparisons> 1 of 1 Feature(s)
#> Metric: normalised_metric(wasserstein_metric(), power = 0.5) 
#> 
#> -- Feature Feature_1 --
#>          1        2
#> 1 0.000000 2.590753
#> 2 2.590753 0.000000
#> 
#> log: empty
draws <- sample_posterior(post, n = 200)
head(draws)
#>     Feature  Block Group Input Iter     Draw
#> 1 Feature_1 smooth     1     0    1 23.41936
#> 2 Feature_1 smooth     1     0    2 22.21575
#> 3 Feature_1 smooth     1     0    3 23.47197
#> 4 Feature_1 smooth     1     0    4 23.54667
#> 5 Feature_1 smooth     1     0    5 24.45105
#> 6 Feature_1 smooth     1     0    6 23.40449
```

The draws carry a `Block` column, and plots accept it in `position =`:

``` r

plot_distrib(draws, group1 = "1", group2 = "2",
             position = list(Block = "smooth", Input = 0), feature = "Feature_1")
```

![](covariance_structures_files/figure-html/unnamed-chunk-8-1.png)

## What the block-diagonal structure gives up

Positions in different blocks are treated as independent: every
off-block entry of the covariance is exactly `0`.

``` r

one <- post[["Feature_1"]]
sigma <- get_sigmak(one$groups[[1]], one$kernels)
mat_df <- as.data.frame(as.table(sigma))
names(mat_df) <- c("Row", "Col", "Value")
ggplot(mat_df, aes(Row, Col, fill = Value)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "#5E72A4") +
  scale_y_discrete(limits = rev) +
  labs(title = "One covariance per Block", x = NULL, y = NULL) +
  theme(axis.text = element_blank(), axis.ticks = element_blank())
```

![Heatmap of the 24x24 covariance matrix of a group: a smooth block with
strong correlations and a rough block that is almost diagonal, zero
elsewhere](covariance_structures_files/figure-html/unnamed-chunk-9-1.png)

The first block is dense (strong correlation between neighbours); the
second is almost diagonal.

## Takeaways

- A `Block` column is all it takes: each block gets its own kernel fit,
  prior mean and completeness check, and the result is one ordinary
  posterior.
- Use it when different parts of your data are not described by the same
  covariance structure, or when a Feature is too long for a single
  matrix.
- The price is that correlation **between** blocks is ignored: choose
  blocks so that positions in different blocks are close to unrelated.
- Several Features and Blocks combine: the result is then indexed by
  Feature (see the Feature loop in
  [`?posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)).

## Related

[Basic
pipeline](https://terenceviellard.github.io/BayesOmics/articles/basic_pipeline.md)
– [Comparing more than two
groups](https://terenceviellard.github.io/BayesOmics/articles/multi_group.md)
– [Kernel
choice](https://terenceviellard.github.io/BayesOmics/articles/kernel_choice.md).
