# Optimize the Kernel Hyperparameters

Fits the hyperparameters of a kernel by maximum likelihood, for one
analysis. With the default likelihood (the one of the paper) the
replicates are treated as i.i.d. \\N(\mu_0, (\lambda_0+1)/\lambda_0\\
\Sigma\_\theta)\\, with \\\mu_0\\ and \\\lambda_0\\ fixed; with
`reml = TRUE` the likelihood of the residuals around each group's own
mean (REML) is used instead, which involves neither \\\mu_0\\ nor
\\\lambda_0\\. The result can be passed to
[`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md):
`posterior_mean(data, kern = fit_kernel(data, kern))` is a two-step
pipeline.

## Usage

``` r
fit_kernel(
  data,
  kern = NULL,
  mu_0 = NULL,
  lambda_0 = 1,
  reml = FALSE,
  pooled = TRUE,
  pen_diag = 1e-06,
  verbose = FALSE,
  max_iter = 1000,
  factr = 1e+07,
  pgtol = 0,
  track_trace = FALSE,
  df_warn = 8,
  incomplete = c("error", "drop")
)
```

## Arguments

- data:

  A data frame, see
  [`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md).

- kern:

  `NULL` (default): a diagonal kernel fitted in closed form (every
  position independent). Otherwise a kernel object from the keRnel
  package, fitted by L-BFGS-B.

- mu_0:

  Prior mean: `NULL` (default, the mean of all `Output` values), one
  number, or one number per position. Not used when `reml = TRUE`.

- lambda_0:

  Prior weight, a positive number (default 1). Not used when
  `reml = TRUE`.

- reml:

  `FALSE` (default): likelihood of the paper; `TRUE`: REML (needs at
  least one group with two replicates; groups with a single replicate do
  not contribute).

- pooled:

  `TRUE` (default): one kernel fitted on all groups together (they must
  have the same positions). `FALSE`: one kernel per group, returned as a
  list named by group.

- pen_diag:

  Jitter added to the diagonal of the covariance matrix for numerical
  stability.

- verbose:

  If `TRUE`, the optimiser's own output (`par`, `value`, `counts`,
  `convergence`, `message`) is attached to the fitted kernel as
  `attr(, "optim")`. Ignored when `kern = NULL`.

- max_iter, factr, pgtol:

  Control parameters of `L-BFGS-B` (see
  [`optim`](https://rdrr.io/r/stats/optim.html)).

- track_trace:

  If `TRUE`, the evaluations of the objective and of the gradient are
  attached as `attr(, "trace")` (a data frame, one row per evaluation).

- df_warn:

  A warning is issued below this many replicates (residual degrees of
  freedom when `reml = TRUE`). Default 8.

- incomplete:

  `"error"` (default) stops when a replicate lacks some positions of its
  group; `"drop"` removes those replicates.

## Value

With a `Feature` column, an object of class `bayesomics_fit_set`: one of
the results below per Feature, with `$table` and `$log` (see
[`print.bayesomics_fit_set`](https://terenceviellard.github.io/BayesOmics/reference/print.bayesomics_fit_set.md)).
Otherwise, with `kern = NULL`, a diagonal kernel (or, with
`pooled = FALSE`, a named list of them). Otherwise the fitted kernel (or
a named list when `pooled = FALSE`) with attributes `convergence` (0 =
success) and `value` (the final negative log-likelihood), and `trace` /
`optim` when requested.

## Details

Column names are not case-sensitive; see
[`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
for the expected columns. With a `Feature` column the kernel is fitted
separately for every Feature (an independent analysis each, even with a
single Feature) and the result is indexed by Feature: `fit[["gene1"]]`
is the kernel of one Feature, `fit$table` the fitted hyperparameters
(one row per Feature, one column per hyperparameter, and a `Group`
column when `pooled = FALSE`) and `fit$log` the errors and warnings met
(a Feature that fails is logged and the others are still fitted). The
whole result can be given to
[`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
as `kern`. `mu_0` must then be `NULL` or one number. Noise is part of
the kernel (e.g. `+ keRnel::white_noise_kernel()`). The construction
values of `kern` (for example `se_kernel(length_scale = 2)`) are the
starting point of the optimisation.

## Examples

``` r
data <- simu_db_kernel(nb_position = 8, nb_group = 2, nb_sample = 6)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1) +
  keRnel::white_noise_kernel(noise = 1)
fit <- fit_kernel(data, kern)  # `data` has a Feature column: one fit per Feature
fit                            # fitted hyperparameters, one row per Feature
#> <BayesOmics kernel fit> 1 of 1 Feature(s) fitted
#>    Feature variance length_scale noise converged
#>  Feature_1    1.504        5.457 1.313      TRUE
#> log: empty
fit$log
#> [1] Feature Block   type    message
#> <0 rows> (or 0-length row.names)
posterior_mean(data, kern = fit)
#> <BayesOmics posterior> 1 Feature(s), 2 group(s), input: Input
#>    Feature positions replicates status
#>  Feature_1         8      6 / 6     ok
#> log: empty

# REML, one kernel per group, and the optimiser's own output:
fit_kernel(data, kern, reml = TRUE, pooled = FALSE, verbose = TRUE)
#> <BayesOmics kernel fit> 1 of 1 Feature(s) fitted
#>    Feature Group variance length_scale     noise converged
#>  Feature_1     1   0.8236        1.222     1.947      TRUE
#>  Feature_1     2    3.022        1.272 5.758e-07      TRUE
#> log: 1 warning(s)  ->  fit$log

# Closed-form diagonal kernel (no optimisation):
fit_kernel(data)
#> <BayesOmics kernel fit> 1 of 1 Feature(s) fitted
#>    Feature noise converged
#>  Feature_1  2.96        NA
#> log: empty
```
