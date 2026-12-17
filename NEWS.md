# BayesOmics 0.1.0

This version reorganises the package around two ideas: independent analyses
are indexed by a `Feature` column, and the covariance structure of one
analysis can be split into `Block`s. The previous code is
kept in the branch `old`.

## Data format

* `Group`, `Sample` and `Output` are required (names are case-insensitive).
  `Input` or `Input_<name>` are optional.
* The column `ID` is replaced by `Feature`. Each Feature is an independent
  analysis. The position of an observation is its
  combination of `Input` values, held in an internal identifier `.id`.
* New optional column `Block`: the positions of a Feature are split into
  independent blocks.


## Main functions

* `fit_kernel()` and `posterior_mean()` are the single entry points. They
  loop over Features and Blocks, and
  return `bayesomics_fit_set` / `bayesomics_posterior_set` objects with a
  `$log`.
* `get_sigmak()` is exported: it rebuilds the covariance of a group from a
  posterior.
* `sample_posterior()` returns a table with `Feature`, `Group`, the input
  columns, `Iter` and `Draw`.

## Differential analysis

* `group_diff()` uses by default `normalised_metric(wasserstein_metric(),
  power = 0.5)`, whatever the number of positions.
* `per_feature_metric()` is renamed `normalised_metric()` (no alias).
* `ovl_metric()` is exact and defined for one position only. For several
  positions, use `marginal_metric(ovl_metric())` or the normalised
  Wasserstein distance.

## Plots

* Every plot takes the result of `posterior_mean()`, except `plot_data()`, which
  takes the data: `plot_data()`, `plot_trajectory()`,
  `plot_univariate_comparison()`, `plot_posterior_overlap()`,
  `plot_multi_diff()`, `plot_group_diff()`, `plot_scores()` and
  `plot_covariance()`. See the article "Which plot for which question".
* Each returns one `ggplot`, with a common colour charter; a group keeps its
  colour from one plot to the next.
* `plot_multi_diff()` shows the distribution of the number of positions where
  the second group of a pair is above the first.
* Removed, without alias: `plot_distrib()`, `plot_distrib_each_pair()`,
  `plot_posterior_mean()` and `plot_group_overlap_heatmap()`. `gridExtra` is no
  longer a dependency.
