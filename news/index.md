# Changelog

## BayesOmics 0.1.0

This version reorganises the package around two ideas: independent
analyses are indexed by a `Feature` column, and the covariance structure
of one analysis can be split into `Block`s. The previous code is kept in
the branch `old`.

### Data format

- `Group`, `Sample` and `Output` are required (names are
  case-insensitive). `Input` or `Input_<name>` are optional.
- The column `ID` is replaced by `Feature`. Each Feature is an
  independent analysis. The position of an observation is its
  combination of `Input` values, held in an internal identifier `.id`.
- New optional column `Block`: the positions of a Feature are split into
  independent blocks.

### Main functions

- [`fit_kernel()`](https://terenceviellard.github.io/BayesOmics/reference/fit_kernel.md)
  and
  [`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
  are the single entry points. They loop over Features and Blocks, and
  return `bayesomics_fit_set` / `bayesomics_posterior_set` objects with
  a `$log`.
- [`get_sigmak()`](https://terenceviellard.github.io/BayesOmics/reference/get_sigmak.md)
  is exported: it rebuilds the covariance of a group from a posterior.
- [`sample_posterior()`](https://terenceviellard.github.io/BayesOmics/reference/sample_posterior.md)
  returns a table with `Feature`, `Group`, the input columns, `Iter` and
  `Draw`.

### Differential analysis

- [`group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md)
  uses by default
  `normalised_metric(wasserstein_metric(), power = 0.5)`, whatever the
  number of positions.
- `per_feature_metric()` is renamed
  [`normalised_metric()`](https://terenceviellard.github.io/BayesOmics/reference/normalised_metric.md)
  (no alias).
- [`ovl_metric()`](https://terenceviellard.github.io/BayesOmics/reference/ovl_metric.md)
  is exact and defined for one position only. For several positions, use
  `marginal_metric(ovl_metric())` or the normalised Wasserstein
  distance.

### Plots

- Plots take the table of draws and select what to show with
  `position =` (an input value, a label such as `"Input=80"`, or a named
  list) and `feature =` (needed only with several Features).
- Multi-group plots
  ([`plot_distrib()`](https://terenceviellard.github.io/BayesOmics/reference/plot_distrib.md)
  with more than two groups,
  [`plot_multi_diff()`](https://terenceviellard.github.io/BayesOmics/reference/plot_multi_diff.md))
  return `bayesomics_plots` objects, printed one under the other.
