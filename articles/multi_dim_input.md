# 09 · Input with more than one dimension

``` r

library(keRnel)
library(BayesOmics)
library(ggplot2)
```

Every example so far has one covariate (e.g. genomic position). When a
position is defined by more than one covariate at once (e.g. position
*and* measurement time), give one column per covariate, named
`Input_<name>` (here `Input_1` and `Input_2`). A position is then one
combination of the values of these columns – there is nothing else to
declare.

## Data layout

``` r

set.seed(1)
kern_true <- variance_kernel(variance = 10) * se_kernel(length_scale = 20)
data <- simu_db_kernel(kernel = kern_true, nb_position = 15, nb_input = 2, nb_group = 2,
                       nb_sample = 10, diff_group = 0.8, var_sample = 3, range_input = c(0, 50),
                       integer_input = TRUE)
head(data[data$Sample == 1 & data$Group == 1, ], 4)
#>     Feature Group Sample Input_1 Input_2   Output
#> 1 Feature_1     1      1       0       5 24.19139
#> 2 Feature_1     1      1       3      14 25.43246
#> 3 Feature_1     1      1       6      19 25.49612
#> 4 Feature_1     1      1       8      20 27.13488
```

Each row is one observation at one position, with the value of each
input in its own column.

``` r

plot_data(data)
```

![](multi_dim_input_files/figure-html/unnamed-chunk-3-1.png)

Each position is now a point in a 2D plane, not a place on a line.

## Why no code change is needed: the kernel factorizes

An isotropic SE kernel’s squared Euclidean distance decomposes as a sum
across dimensions, so the kernel value (its exponential) factorizes as a
product. On a Cartesian grid of positions, that turns the joint 2D
kernel matrix into the Kronecker product of the two per-axis 1D kernel
matrices – this is exactly why
[`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)/[`fit_kernel()`](https://terenceviellard.github.io/BayesOmics/reference/fit_kernel.md)
need no dimension-aware code path, only the extra input columns in the
data:

``` r

axis1  <- seq(0, 50, by = 10)
axis2  <- seq(0, 60, by = 15)
kern1d <- se_kernel(length_scale = 15)
K1 <- evaluate(kern1d, matrix(axis1, ncol = 1), matrix(axis1, ncol = 1))
K2 <- evaluate(kern1d, matrix(axis2, ncol = 1), matrix(axis2, ncol = 1))
K_kron <- kronecker(K2, K1)
```

``` r

mat_df <- as.data.frame(as.table(K_kron))
names(mat_df) <- c("Row", "Col", "Value")
ggplot(mat_df, aes(Row, Col, fill = Value)) +
  geom_tile() +
  scale_fill_viridis_c() +
  scale_y_discrete(limits = rev) +
  labs(title = "kronecker(K2, K1): the 2D grid kernel matrix", x = NULL, y = NULL) +
  coord_equal() +
  theme_minimal() +
  theme(axis.text = element_blank(), panel.grid = element_blank())
```

![Heatmap of kronecker(K2, K1), a 30x30 matrix with a repeating
block-of-blocks tensor
pattern](multi_dim_input_files/figure-html/unnamed-chunk-5-1.png)

## Fit and compare – same calls

An isotropic kernel (a single `length_scale` applied to the Euclidean
distance across both dimensions) needs no code change at all: only the
data has an extra input column.

``` r

kern <- variance_kernel(variance = 1) * se_kernel(length_scale = 5) +
  white_noise_kernel(noise = 1)
fit <- fit_kernel(data, kern)
fit
#> <BayesOmics kernel fit> 1 of 1 Feature(s) fitted
#>    Feature variance length_scale noise converged
#>  Feature_1    3.632        16.84 1.402      TRUE
#> log: empty
```

``` r

posterior <- posterior_mean(data, fit)
group_diff(posterior)
#> <BayesOmics comparisons> 1 of 1 Feature(s)
#> Metric: normalised_metric(wasserstein_metric(), power = 0.5) 
#> 
#> -- Feature Feature_1 --
#>          1        2
#> 1 0.000000 1.271579
#> 2 1.271579 0.000000
#> 
#> log: empty
```

Recovered `length_scale` lands in the same ballpark as the simulated
value (`20`), confirming the kernel is correctly picking up correlation
jointly across both dimensions, not just the first one.

With two inputs the plots become maps: the posterior mean of every
group, the overlap of the two groups at every position, and the fitted
covariance:

``` r

plot_trajectory(posterior)
```

![](multi_dim_input_files/figure-html/unnamed-chunk-8-1.png)

``` r

plot_univariate_comparison(posterior, threshold = 0.2)
```

![](multi_dim_input_files/figure-html/unnamed-chunk-8-2.png)

``` r

plot_covariance(posterior)
```

![](multi_dim_input_files/figure-html/unnamed-chunk-8-3.png)

## Takeaways

- Multi-dimensional input is a data-layout choice (one `Input_<name>`
  column per covariate), not a different function call.
- On a grid, the isotropic kernel matrix is exactly a Kronecker product
  of the per-axis 1D kernel matrices – the mathematical reason no
  dimension-specific fitting code is needed.
- The starting `length_scale` matters more here than in the 1D case – an
  initial value far from the true scale can stall the optimizer in a
  flat region; start from a value in the right order of magnitude.

## Related

[Basic
pipeline](https://terenceviellard.github.io/BayesOmics/articles/basic_pipeline.md)
– [Using a kernel other than
SE](https://terenceviellard.github.io/BayesOmics/articles/kernel_choice.md).
