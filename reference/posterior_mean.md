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
#> input=8.5168836172670126 input=15.109774598386139  input=18.13645379152149 
#>                 13.33806                 30.39555                 26.07461 
#> input=25.586017163004726 input=37.170121166855097 input=46.614510612562299 
#>                 47.07646                 45.75673                 21.32082 
#>  input=46.66111976839602 input=47.364999516867101 
#>                 12.76965                 44.84068 
posterior$log
#> [1] Feature Block   type    message
#> <0 rows> (or 0-length row.names)

# Without a Feature column the result is a single posterior:
posterior_mean(data[data$Feature == "Feature_1", names(data) != "Feature"], kern)
#> <BayesOmics posterior> 2 group(s), 8 position(s), 1 kernel matrix/matrices
#> 
#> -- Group 1 (8 position(s), 5 replicate(s)) --
#> Posterior mean:
#> Input=8.517 Input=15.11 Input=18.14 Input=25.59 Input=37.17 Input=46.61 
#>      13.338      30.396      26.075      47.076      45.757      21.321 
#> Input=46.66 Input=47.36 
#>      12.770      44.841 
#> Posterior covariance:
#>             Input=8.517 Input=15.11 Input=18.14 Input=25.59 Input=37.17
#> Input=8.517       0.167       0.000       0.000       0.000       0.000
#> Input=15.11       0.000       0.167       0.002       0.000       0.000
#> Input=18.14       0.000       0.002       0.167       0.000       0.000
#> Input=25.59       0.000       0.000       0.000       0.167       0.000
#> Input=37.17       0.000       0.000       0.000       0.000       0.167
#> Input=46.61       0.000       0.000       0.000       0.000       0.000
#> Input=46.66       0.000       0.000       0.000       0.000       0.000
#> Input=47.36       0.000       0.000       0.000       0.000       0.000
#>             Input=46.61 Input=46.66 Input=47.36
#> Input=8.517       0.000       0.000       0.000
#> Input=15.11       0.000       0.000       0.000
#> Input=18.14       0.000       0.000       0.000
#> Input=25.59       0.000       0.000       0.000
#> Input=37.17       0.000       0.000       0.000
#> Input=46.61       0.167       0.166       0.126
#> Input=46.66       0.166       0.167       0.130
#> Input=47.36       0.126       0.130       0.167
#> 
#> -- Group 2 (8 position(s), 5 replicate(s)) --
#> Posterior mean:
#> Input=8.517 Input=15.11 Input=18.14 Input=25.59 Input=37.17 Input=46.61 
#>      14.804      32.748      28.020      50.278      47.611      23.765 
#> Input=46.66 Input=47.36 
#>      14.939      47.222 
#> Posterior covariance:
#>             Input=8.517 Input=15.11 Input=18.14 Input=25.59 Input=37.17
#> Input=8.517       0.167       0.000       0.000       0.000       0.000
#> Input=15.11       0.000       0.167       0.002       0.000       0.000
#> Input=18.14       0.000       0.002       0.167       0.000       0.000
#> Input=25.59       0.000       0.000       0.000       0.167       0.000
#> Input=37.17       0.000       0.000       0.000       0.000       0.167
#> Input=46.61       0.000       0.000       0.000       0.000       0.000
#> Input=46.66       0.000       0.000       0.000       0.000       0.000
#> Input=47.36       0.000       0.000       0.000       0.000       0.000
#>             Input=46.61 Input=46.66 Input=47.36
#> Input=8.517       0.000       0.000       0.000
#> Input=15.11       0.000       0.000       0.000
#> Input=18.14       0.000       0.000       0.000
#> Input=25.59       0.000       0.000       0.000
#> Input=37.17       0.000       0.000       0.000
#> Input=46.61       0.167       0.166       0.126
#> Input=46.66       0.166       0.167       0.130
#> Input=47.36       0.126       0.130       0.167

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
