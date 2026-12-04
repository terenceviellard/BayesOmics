# Generate a Synthetic Dataset with Kernel-Structured Covariance

Simulate a complete training dataset, similar to
[`simu_db()`](https://terenceviellard.github.io/BayesOmics/reference/simu_db.md),
but consistent with the generative model underlying
[`posterior_mean`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md):
for each feature and group, the vector of Output values across the
`nb_position` positions is drawn jointly from a multivariate normal
distribution whose covariance is given by the kernel applied pairwise to
the (shared) positions, plus independent measurement noise. Each
replicate is an independent draw of that same distribution: \$\$y_n \mid
\mu_g \sim \mathcal{N}(\mu_g,\\ \Sigma\_\theta + \sigma^2 I), \quad n =
1,\dots,N_g\$\$ where \\\Sigma\_\theta\\ is the kernel matrix over the
positions and \\\sigma^2\\ is `var_sample`. \\\Sigma\_\theta\\ is shared
across every group.

By default (`mu_random = FALSE`) the per-group mean \\\mu_g\\ is a
constant baseline shifted by the corresponding element of `diff_group`.
Setting `mu_random = TRUE` instead draws \\\mu_g\\ from the conjugate
prior, \\\mu_g \sim \mathcal{N}(\mu_0,\\ \Sigma\_\theta/\lambda_0)\\
(plus the group shift) – useful for validating the posterior's
frequentist coverage against the true \\\mu_g\\.

## Usage

``` r
simu_db_kernel(
  nb_feature = 1,
  nb_position = 5,
  nb_input = 1,
  nb_group = 2,
  nb_sample = 5,
  range_output = c(0, 50),
  range_input = c(0, 50),
  diff_group = 3,
  var_sample = 2,
  kernel = NULL,
  mu_random = FALSE,
  mu_0 = NULL,
  lambda_0 = 1,
  pen_diag = 1e-06,
  group_labels = NULL,
  integer_input = FALSE,
  input_grid = FALSE
)
```

## Arguments

- nb_feature:

  An integer, the number of features (independent analyses, same
  positions).

- nb_position:

  An integer, the number of positions at which each feature is observed.

- nb_input:

  An integer, the number of input columns (at least 1 here: a kernel
  needs an input). `1` gives a column `Input`, more give `Input_1`,
  `Input_2`, .... The kernel is evaluated on the
  `nb_position x nb_input` matrix of positions (isotropic by default,
  unless `kernel` is an `ard_kernel()` or similar).

- nb_group:

  An integer, indicating the number of groups/conditions.

- nb_sample:

  An integer or a vector of length `nb_group`. When a scalar, all groups
  receive the same number of replicates. When a vector, element `g` sets
  the number of replicates for group `g` independently, enabling
  unbalanced designs.

- range_output:

  A 2-element vector; its midpoint is used as the default baseline mean
  (`mu_0`) when `mu_0` is not supplied.

- range_input:

  Range from which the input values are drawn: a vector of length 2
  applied to every input, or a list with one such vector per input. Each
  input is drawn independently. Ignored for the integer dimension when
  `integer_input = TRUE`.

- diff_group:

  A numeric scalar or a vector of length `nb_group`. When a scalar,
  group `g` receives a shift of `diff_group * (g - 1)` (linear
  dose-response, group 1 = reference). When a vector, element `g` is the
  absolute offset applied to group `g`, allowing arbitrary non-linear
  group contrasts.

- var_sample:

  A positive number, the variance of the independent measurement noise
  added on top of the kernel-induced covariance.

- kernel:

  A kernel object (from the keRnel package). Defaults to
  `variance_kernel(variance = 1) * se_kernel(length_scale = 1)` when
  `NULL`.

- mu_random:

  If `TRUE`, draw each group's mean vector from the conjugate prior
  \\\mathcal{N}(\mu_0, \Sigma\_\theta/\lambda_0)\\ instead of a
  deterministic constant baseline. Defaults to `FALSE`.

- mu_0:

  Baseline mean shared by every position (deterministic case) or prior
  mean (`mu_random = TRUE`); defaults to the midpoint of `range_output`.

- lambda_0:

  Prior precision scaling (only used when `mu_random = TRUE`); must be a
  single positive number. Defaults to `1`.

- pen_diag:

  Jitter added to the diagonal of the kernel-induced covariance matrix
  for numerical stability. Defaults to `1e-6`.

- group_labels:

  A character or numeric vector of length `nb_group` providing custom
  labels for the `Group` column. Defaults to `NULL`, which uses `"1"`,
  `"2"`, ..., `"nb_group"`.

- integer_input:

  Logical. If `TRUE`, input values are distinct integers drawn from
  `[ceiling(range_input[1]), floor(range_input[2])]`. If `FALSE`
  (default), input values are continuous uniform draws. See also
  `input_grid`.

- input_grid:

  Logical. Only used when `integer_input = TRUE`. If `FALSE` (default),
  integers are sampled uniformly without replacement (random positions).
  If `TRUE`, integers are placed on a regular grid of `nb_position`
  evenly spaced values across the integer range (deterministic layout).

## Value

A data frame with columns `Feature`, `Group`, `Sample`, the input
column(s) and `Output`. Two attributes are attached, both data frames:

- `mu_true`:

  One row per (Feature, Group, position): columns `Feature`, `Group`,
  the input column(s) and `mu` (the true mean).

- `base_input`:

  The positions: one row per position, one column per input.

## Examples

``` r
# Default kernel (variance = 1, length_scale = 1):
data <- simu_db_kernel()

# Custom kernel:
ker <- keRnel::variance_kernel(variance = 2) * keRnel::se_kernel(length_scale = 3)
data <- simu_db_kernel(kernel = ker)

# Unbalanced design: 3 replicates for group 1, 15 for group 2:
data <- simu_db_kernel(nb_sample = c(3, 15))

# Arbitrary group contrasts (non-linear dose-response):
data <- simu_db_kernel(nb_group = 4, diff_group = c(0, 5, 5, 10))

# Custom group labels:
data <- simu_db_kernel(nb_group = 2, group_labels = c("Control", "Treatment"))

# Integer inputs on a regular grid:
data <- simu_db_kernel(nb_position = 10, integer_input = TRUE, input_grid = TRUE,
                       range_input = c(0, 100))

# Two inputs, one range each, isotropic kernel:
data <- simu_db_kernel(nb_input = 2, range_input = list(c(0, 10), c(0, 100)))
```
