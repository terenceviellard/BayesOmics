# Compute Posterior Means for Different Groups

Posterior distribution of the mean of every group, given a kernel:

## Usage

``` r
posterior_mean(
  data,
  kern = NULL,
  mu_0 = NULL,
  lambda_0 = 1,
  pooled = TRUE,
  df_warn = 8,
  reml = FALSE,
  incomplete = c("error", "drop")
)
```

## Arguments

- data:

  A data frame, see Details.

- kern:

  A kernel object (from the keRnel package) used to compute pairwise
  covariances, or a named list of kernel objects (one per group) to give
  each group its own kernel; metrics that require a shared kernel cannot
  then compare the groups. Defaults to `NULL`: a diagonal kernel fitted
  in closed form (see Details). Noise is part of the kernel (e.g.
  `+ keRnel::white_noise_kernel()`).

- mu_0:

  Prior mean: `NULL` (default, the mean of all `Output` values), one
  number, or one number per position.

- lambda_0:

  Prior weight, a positive number (default 1).

- pooled:

  Only used when `kern = NULL`. If `TRUE` (default), one noise variance
  is shared by every group; if `FALSE`, each group gets its own, and the
  groups then never share a kernel.

- df_warn:

  Only used when `kern = NULL`. A warning is issued below this many
  replicates (residual degrees of freedom when `reml = TRUE`). Default
  8.

- reml:

  Only used when `kern = NULL`. `FALSE` (default): likelihood of the
  paper; `TRUE`: REML.

- incomplete:

  `"error"` (default) stops when a replicate lacks some positions of its
  group; `"drop"` removes those replicates.

## Value

Without a `Feature` column, a list of class `bayesomics_posterior` (see
below); with one, a list of class `bayesomics_posterior_set`, one such
posterior per Feature (named by Feature), with `$log` and `$prior` (see
[`print.bayesomics_posterior_set`](https://terenceviellard.github.io/BayesOmics/reference/print.bayesomics_posterior_set.md)).
A posterior has `kernels` (kernel matrices named by position, shared by
reference between groups with the same positions), `groups` (per group:
`muk`, the posterior mean named by position; `kernel_key`; `scale`, the
divisor \\N + \lambda_0\\ applied to the kernel matrix to get the
posterior covariance; `n_obs`), `positions` (table of the positions with
a readable `label`), `prior` (`mu_0`, `lambda_0`) and `kernel`.
[`get_sigmak()`](https://terenceviellard.github.io/BayesOmics/reference/get_sigmak.md)
rebuilds the covariance of a group.

## Details

\\p(\mathbf{\mu} \mid y_1, \dots, y_N, \Sigma\_{\hat{\theta}}) =
\mathcal{N}\left(\mathbf{\mu}; \\ \dfrac{\lambda_0 \mu_0 +
\sum\_{n=1}^{N} y_n}{N + \lambda_0}, \dfrac{1}{N + \lambda_0}
\Sigma\_{\hat{\theta}}\right)\\

Column names are not case-sensitive. The data must contain `Output`,
`Group` and `Sample` (the replicate or individual), and optionally
`Input` (one input) or `Input_<name>` (one column per input); with no
input column the function runs in **univariate mode** (a warning is
issued): each group is a single position. Each (group, sample) must be
observed at every position of its group. The positions are identified
internally; the user never supplies an identifier.

**Several Features.** When the data has a `Feature` column, every
Feature is an independent analysis and the function loops over them
(even with a single Feature). The result is then indexed by Feature:
`post[["gene1"]]` is an ordinary posterior, `post$log` records the
errors and warnings met in the loop (a Feature that fails is logged and
the others are still computed; warnings are recorded there instead of
being printed) and `post$prior` gives the prior used for each Feature.
`mu_0` must then be `NULL` (the mean of each Feature) or one number;
`kern` may be the result of
[`fit_kernel`](https://terenceviellard.github.io/BayesOmics/reference/fit_kernel.md)
on the same data (one kernel per Feature).

With `kern = NULL` a diagonal kernel (every position independent) is
fitted in closed form: with the likelihood of the paper (the default)
the noise variance is \\\lambda_0/(\lambda_0+1) \sum (y-\mu_0)^2 / N\\;
with `reml = TRUE` it is the REML estimate from the residuals around
each group's own mean, which uses neither \\\mu_0\\ nor \\\lambda_0\\.

## Examples

``` r
data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
posterior <- posterior_mean(data, kern)  # `data` has a Feature column: one analysis per Feature
posterior                                 # one row per Feature, then the log
#> <BayesOmics posterior> 1 Feature(s), 2 group(s), input: Input
#>    Feature positions replicates status
#>  Feature_1         8      5 / 5     ok
#> log: empty
posterior[["Feature_1"]]$groups[["1"]]$muk
#> input=23.078657872974873 input=29.057587392162532  input=31.43621850758791 
#>                 39.16308                 13.03184                 20.51336 
#> input=34.372144832741469 input=38.159507338423282 input=38.491845456883311 
#>                 39.12293                 11.19847                 44.32402 
#> input=47.396675427444279 input=49.986970273312181 
#>                 28.98373                 34.74864 
posterior$log
#> [1] Feature Block   type    message
#> <0 rows> (or 0-length row.names)

# Without a Feature column the result is a single posterior:
posterior_mean(data[data$Feature == "Feature_1", names(data) != "Feature"], kern)
#> <BayesOmics posterior> 2 group(s), 8 position(s), 1 kernel matrix/matrices
#> 
#> -- Group 1 (8 position(s), 5 replicate(s)) --
#> Posterior mean:
#> Input=23.08 Input=29.06 Input=31.44 Input=34.37 Input=38.16 Input=38.49 
#>      39.163      13.032      20.513      39.123      11.198      44.324 
#>  Input=47.4 Input=49.99 
#>      28.984      34.749 
#> Posterior covariance:
#>             Input=23.08 Input=29.06 Input=31.44 Input=34.37 Input=38.16
#> Input=23.08       0.167       0.000       0.000       0.000       0.000
#> Input=29.06       0.000       0.167       0.010       0.000       0.000
#> Input=31.44       0.000       0.010       0.167       0.002       0.000
#> Input=34.37       0.000       0.000       0.002       0.167       0.000
#> Input=38.16       0.000       0.000       0.000       0.000       0.167
#> Input=38.49       0.000       0.000       0.000       0.000       0.158
#> Input=47.4        0.000       0.000       0.000       0.000       0.000
#> Input=49.99       0.000       0.000       0.000       0.000       0.000
#>             Input=38.49 Input=47.4 Input=49.99
#> Input=23.08       0.000      0.000       0.000
#> Input=29.06       0.000      0.000       0.000
#> Input=31.44       0.000      0.000       0.000
#> Input=34.37       0.000      0.000       0.000
#> Input=38.16       0.158      0.000       0.000
#> Input=38.49       0.167      0.000       0.000
#> Input=47.4        0.000      0.167       0.006
#> Input=49.99       0.000      0.006       0.167
#> 
#> -- Group 2 (8 position(s), 5 replicate(s)) --
#> Posterior mean:
#> Input=23.08 Input=29.06 Input=31.44 Input=34.37 Input=38.16 Input=38.49 
#>      40.367      14.738      22.016      42.038      14.579      48.205 
#>  Input=47.4 Input=49.99 
#>      31.516      37.062 
#> Posterior covariance:
#>             Input=23.08 Input=29.06 Input=31.44 Input=34.37 Input=38.16
#> Input=23.08       0.167       0.000       0.000       0.000       0.000
#> Input=29.06       0.000       0.167       0.010       0.000       0.000
#> Input=31.44       0.000       0.010       0.167       0.002       0.000
#> Input=34.37       0.000       0.000       0.002       0.167       0.000
#> Input=38.16       0.000       0.000       0.000       0.000       0.167
#> Input=38.49       0.000       0.000       0.000       0.000       0.158
#> Input=47.4        0.000       0.000       0.000       0.000       0.000
#> Input=49.99       0.000       0.000       0.000       0.000       0.000
#>             Input=38.49 Input=47.4 Input=49.99
#> Input=23.08       0.000      0.000       0.000
#> Input=29.06       0.000      0.000       0.000
#> Input=31.44       0.000      0.000       0.000
#> Input=34.37       0.000      0.000       0.000
#> Input=38.16       0.158      0.000       0.000
#> Input=38.49       0.167      0.000       0.000
#> Input=47.4        0.000      0.167       0.006
#> Input=49.99       0.000      0.006       0.167

# Univariate mode (a single position): no input column, no kernel needed --
# a warning is issued and the noise variance is estimated in closed form:
cpg <- data.frame(
  Group  = rep(c("A", "B"), each = 5),
  Sample = rep(1:5, 2),
  Output = c(rnorm(5, 0, 1), rnorm(5, 3, 1))
)
uni_posterior <- posterior_mean(cpg)
#> Warning: No input column ('Input' or 'Input_<name>') found: univariate mode, each group is treated as a single position.
```
