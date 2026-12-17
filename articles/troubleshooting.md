# Troubleshooting: common errors and how to fix them

``` r

knitr::opts_chunk$set(warning = FALSE, message = FALSE)
library(keRnel)
library(BayesOmics)
```

This page lists the errors and warnings you are most likely to run into,
what they mean, and how to fix them. Each one is reproduced below with
[`try()`](https://rdrr.io/r/base/try.html) so the message matches
exactly what you would see in your own console.

## Optimization did not converge

``` r

data <- simu_db(nb_position = 20)
kern <- variance_kernel(variance = 0.01) * se_kernel(length_scale = 0.01)
opt  <- fit_kernel(data, kern, mu_0 = 0, lambda_0 = 1, max_iter = 1)[["Feature_1"]]
```

**Cause:** L-BFGS-B stopped before satisfying its convergence criterion
– usually because `max_iter` is too low, or the data/kernel combination
is poorly conditioned (`pen_diag` too small, or the kernel’s initial
construction values far from a good optimum).

**Fix:** increase `max_iter`, try different initial values when
constructing `kern`, or increase `pen_diag`. You don’t need
`verbose = TRUE` to check: the returned vector always carries the
optimizer’s status as attributes:

``` r

attr(opt, "convergence")  # 0 means success
#> [1] 1
attr(opt, "value")        # final (negative log-likelihood) objective value
#> [1] 899680.4
```

## Groups do not share the same positions

``` r

data_pos <- data.frame(
  Group  = rep(c("A", "B"), each = 6),
  Sample = rep(rep(1:2, each = 3), 2),
  Input  = c(1:3, 1:3, 2:4, 2:4),   # group A at 1-3, group B at 2-4
  Output = c(0.1, 0.4, 0.2, 0.3, 0.2, 0.5, 1.1, 1.4, 1.2, 1.3, 1.2, 1.5)
)
posterior <- posterior_mean(data_pos, se_kernel(length_scale = 1) + white_noise_kernel(noise = 1))
group_diff(posterior)
#> Error:
#> ! Groups 'A' and 'B' do not share the same positions: only in 'A': [Input=1]; only in 'B': [Input=4].
```

**Cause:**
[`group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md)
(like every group-comparison function) compares two groups position by
position; it requires every group to be measured at the exact same
positions (the same `Input` values). The message lists the positions
found in only one group.

**Fix:** restrict the data to the positions the groups share, or measure
the missing ones, before calling
[`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md).

## Several rows for the same replicate and position

``` r

data_dup <- data.frame(
  Group  = "A",
  Sample = c(1, 1, 2, 2),
  Input  = c(5, 5, 6, 6),   # position 5 twice for replicate 1
  Output = c(0, 1, 0, 1)
)
posterior_mean(data_dup, se_kernel(length_scale = 1) + white_noise_kernel(noise = 1))
#> Error:
#> ! Several rows for the same (Group, Sample, position): is an input column missing, or are Sample labels reused within a group?
```

**Cause:** within a group, a replicate (`Sample`) can have only one row
per position. This usually comes from duplicated rows, `Sample` labels
reused for different replicates of the same group, or a missing input
column (e.g. two covariates but only one `Input_<name>` column given).

**Fix:** check for duplicated `(Group, Sample, Input)` rows, e.g. with
`data[duplicated(data[c("Group", "Sample", "Input")]), ]`, and make the
`Sample` labels unique within each group.

## Incomplete replicates

``` r

data_incomplete <- data.frame(
  Group  = "A",
  Sample = c(1, 2, 1),   # replicate 2 misses position 6
  Input  = c(5, 5, 6),
  Output = c(0, 1, 0)
)
posterior_mean(data_incomplete, se_kernel(length_scale = 1) + white_noise_kernel(noise = 1))
#> Error:
#> ! Incomplete replicates (some positions missing): A / 2. Complete them or use incomplete = "drop" to remove them.
```

**Cause:** the posterior uses one replicate count per group, so every
replicate of a group must be measured at every position of that group.

**Fix:** complete the missing rows, or let BayesOmics drop the
incomplete replicates with `incomplete = "drop"` (the print of the
posterior then says how many were removed):

``` r

posterior_mean(data_incomplete, se_kernel(length_scale = 1) + white_noise_kernel(noise = 1),
               incomplete = "drop")
#> <BayesOmics posterior> 1 group(s), 2 position(s), 1 kernel matrix/matrices
#> 
#> -- Group A (2 position(s), 1 replicate(s)) --
#> Posterior mean:
#> Input=5 Input=6 
#>       0       0 
#> Posterior covariance:
#>         Input=5 Input=6
#> Input=5   1.000   0.303
#> Input=6   0.303   1.000
```

See [07 Unequal sample
sizes](https://terenceviellard.github.io/BayesOmics/articles/unequal_sample_size.md)
for designs with different replicate counts *across* groups (which is
supported), as opposed to across positions *within* the same group
(which is not).

## Missing or non-finite values

`Output` and the `Input` columns must be finite numbers: a missing value
is an error that names the column. Remove those rows first,
e.g. `data[!is.na(data$Output), ]`.

## A Feature fails but the others do not

With a `Feature` column, an error in one Feature (a constant output, an
incomplete replicate…) does not stop the others: it is recorded in
`$log` and the Feature is absent from the result.

``` r

data_feat <- data.frame(
  Feature = rep(c("f1", "f2"), each = 4),
  Group   = rep(c("A", "B"), 4),
  Sample  = rep(1:2, each = 2, times = 2),
  Input   = rep(c(1, 2), each = 4),
  Output  = c(0.1, 1.2, 0.3, 1.1, 5, 5, 5, 5)   # f2 is constant: no variance to fit
)
posterior <- suppressWarnings(posterior_mean(data_feat))
posterior$log
#>   Feature Block    type
#> 1      f1  <NA> warning
#> 2      f2  <NA> warning
#> 3      f2  <NA>   error
#>                                                                                                                        message
#> 1 Only 4 replicate(s) for all groups (below df_warn = 8): the variance estimate will be imprecise -- consider more replicates.
#> 2 Only 4 replicate(s) for all groups (below df_warn = 8): the variance estimate will be imprecise -- consider more replicates.
#> 3                         Zero variance for all groups: every 'Output' equals mu_0, so the noise variance cannot be estimated.
```

Check `$log` after any run on several Features.

## Matrix could not be made positive-definite

**Cause:** internally, `chol_inv_jitter()` adds a small jitter to a
covariance matrix’s diagonal to make it invertible, increasing the
jitter geometrically up to 20 times. If it still fails, the matrix is
likely severely ill-conditioned – e.g. near-duplicate `Input` values
combined with a very large kernel length scale.

**Fix:** increase `pen_diag`, reduce the kernel’s length scale, or check
for near-duplicate `Input` values in your data.

## A plot refuses to draw

- *More than 6 groups*: colours could not be told apart. Choose some
  with `groups = c(...)`, or `pairs = list(...)` for the comparisons.
  [`plot_group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/plot_group_diff.md)
  has no such limit.
- *More than two inputs*: the plots handle one or two.
- *This kernel is noise only*: with `kern = NULL` the positions are
  independent, so
  [`plot_covariance()`](https://terenceviellard.github.io/BayesOmics/reference/plot_covariance.md)
  has nothing to show.
- *No Feature column* in
  [`plot_scores()`](https://terenceviellard.github.io/BayesOmics/reference/plot_scores.md):
  it summarises many Features.

## Go further

| Vignette | What you will find |
|----|----|
| [01 Basic pipeline](https://terenceviellard.github.io/BayesOmics/articles/basic_pipeline.md) | The complete two-group walkthrough – kernel choice, hyperparameter fitting, posterior computation, [`group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md). Start here for the full model pipeline. |
| [02 Univariate mode](https://terenceviellard.github.io/BayesOmics/articles/univariate.md) | Comparing two groups with no input at all (a single scalar per replicate). |
| [04 Pooled vs. non-pooled](https://terenceviellard.github.io/BayesOmics/articles/pooled_vs_nonpooled.md) | Fitting one shared kernel vs. one independent kernel per group. |
| [05 More than two groups](https://terenceviellard.github.io/BayesOmics/articles/multi_group.md) | Reading a [`group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md) matrix and [`plot_multi_diff()`](https://terenceviellard.github.io/BayesOmics/reference/plot_multi_diff.md) output for more than two groups. |
| [06 Interpreting scores](https://terenceviellard.github.io/BayesOmics/articles/interpret_scores.md) | Ranking many Features by their Wasserstein score, reading the distribution of scores and choosing a threshold. |
| [08 Kernel choice](https://terenceviellard.github.io/BayesOmics/articles/kernel_choice.md) | Choosing a kernel other than Squared Exponential. |
| [07 Unequal sample sizes](https://terenceviellard.github.io/BayesOmics/articles/unequal_sample_size.md) | How unbalanced designs (different replicate counts *per group*) affect posterior width and the final comparison, and why it remains valid even with strongly unequal counts. |
| [09 Multi-dimensional input](https://terenceviellard.github.io/BayesOmics/articles/multi_dim_input.md) | Several `Input_<name>` columns, and why the fit code needs no change. |
| [10 Several covariance structures](https://terenceviellard.github.io/BayesOmics/articles/covariance_structures.md) | One kernel per `Block` of positions, to mix smooth and rough regions in one analysis. |
| [03 Real data](https://terenceviellard.github.io/BayesOmics/articles/real_data.md) | Reshaping a real dataset (not a simulation) into the BayesOmics long format, including a ready-to-use AI-assistant prompt. |
