# Posterior covariance of one group

Builds the dense posterior covariance matrix of one group from a
posterior returned by
[`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md):
the kernel matrix of the group's positions (shared by reference between
groups with the same positions) divided by the group's `scale`
(`N + lambda_0`).

## Usage

``` r
get_sigmak(group_entry, kernels)
```

## Arguments

- group_entry:

  One group of a posterior: `posterior$groups[[group]]`, where
  `posterior` is one posterior (for data with a `Feature` column,
  `set[["<Feature>"]]`).

- kernels:

  The kernel matrices of that posterior: `posterior$kernels`.

## Value

A square matrix, named by the positions' internal identifiers (in the
order of `names(group_entry$muk)`; `posterior$positions` gives their
labels).

## Details

For a posterior concatenated from Blocks the blocks are independent: the
covariance is block-diagonal, each block being its own kernel matrix
divided by its own scale (the number of replicates may differ between
Blocks), and zero between blocks. Only the matrix asked for is built.

## Examples

``` r
data <- simu_db(nb_position = 5, nb_group = 2, nb_sample = 6)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 10)
posterior <- posterior_mean(data, kern)[["Feature_1"]]
get_sigmak(posterior$groups[[1]], posterior$kernels)
#>                           input=0.55673930328339338 input=14.709167962428182
#> input=0.55673930328339338              1.428571e-01              0.052477733
#> input=14.709167962428182               5.247773e-02              0.142857143
#> input=30.842175136785954               1.456166e-03              0.038879827
#> input=37.297635083086789               1.673577e-04              0.011141211
#> input=40.104354429058731               5.737055e-05              0.005681798
#>                           input=30.842175136785954 input=37.297635083086789
#> input=0.55673930328339338              0.001456166             0.0001673577
#> input=14.709167962428182               0.038879827             0.0111412106
#> input=30.842175136785954               0.142857143             0.1159872550
#> input=37.297635083086789               0.115987255             0.1428571429
#> input=40.104354429058731               0.093028445             0.1373396099
#>                           input=40.104354429058731
#> input=0.55673930328339338             5.737055e-05
#> input=14.709167962428182              5.681798e-03
#> input=30.842175136785954              9.302844e-02
#> input=37.297635083086789              1.373396e-01
#> input=40.104354429058731              1.428571e-01
```
