# Generate a Synthetic Dataset for BayesOmics

Simulate a basic complete training dataset. Several flexible arguments
allow adjustment of the number of features, positions, inputs, groups
and samples in each experiment. The values of several parameters
controlling the data generation process can be modified.

## Usage

``` r
simu_db(
  nb_feature = 1,
  nb_position = NULL,
  nb_input = NULL,
  nb_group = 2,
  nb_sample = 5,
  range_output = c(0, 50),
  range_input = c(0, 50),
  diff_group = 3,
  var_sample = 2,
  univariate = FALSE
)
```

## Arguments

- nb_feature:

  An integer, the number of features (independent analyses). All
  features share the same positions.

- nb_position:

  An integer, the number of positions (distinct input values) at which
  each feature is observed. Leave at its default (`NULL`, resolved to
  `5`, or `1` in univariate mode).

- nb_input:

  An integer, the number of input columns (`0` = no input, univariate
  mode). Defaults to `NULL`, resolved to `1` (a single column `Input`)
  or `0` in univariate mode. With `nb_input > 1` the columns are
  `Input_1`, `Input_2`, ...

- nb_group:

  An integer, indicating the number of groups/conditions.

- nb_sample:

  An integer, indicating the number of samples (replicates) per group.

- range_output:

  A 2-sized vector, indicating the range of values for output from which
  to pick a mean value for each (feature, position).

- range_input:

  Range from which the input values are drawn: a vector of length 2
  applied to every input, or a list with one such vector per input.
  Ignored in univariate mode.

- diff_group:

  A number, indicating the mean difference between consecutive groups.

- var_sample:

  A number, the **variance** of the noise of each new sample (the
  standard deviation used is its square root, consistently with
  [`simu_db_kernel()`](https://terenceviellard.github.io/BayesOmics/reference/simu_db_kernel.md)).

- univariate:

  Logical. If `TRUE`, simulate a single position per feature and no
  input column (`nb_input = 0`, `nb_position = 1`) – the format the
  univariate mode of
  [`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
  expects. Defaults to `FALSE`.

## Value

A data frame with columns `Feature`, `Group`, `Sample`, the input
column(s) (`Input`, or `Input_1`, `Input_2`, ...; none in univariate
mode) and `Output`, one row per (feature, group, sample, position).

## Examples

``` r
data <- simu_db()

# Several features, two inputs:
data2 <- simu_db(nb_feature = 3, nb_input = 2)

# Univariate mode: a single position per feature, no input column:
data_uni <- simu_db(univariate = TRUE)
```
