# Plot the posterior distribution(s) of the difference of means

Display, at one position, the posterior distribution of the difference
of means between groups. Behaviour depends on how many groups are
involved:

- a single group (`group2` is `NULL` and only one group is present): the
  posterior distribution of the mean of that group;

- exactly two groups (`group1`/`group2` given, or exactly two present):
  the posterior distribution of the difference of means, with reference
  at 0 on the x-axis and the probabilities of `group1` \> `group2` (and
  conversely);

- more than two groups (neither `group1` nor `group2` given): a
  constant-size overview made of three separate plots – a heatmap of the
  empirical pairwise overlaps (see
  [`plot_group_overlap_heatmap`](https://terenceviellard.github.io/BayesOmics/reference/plot_group_overlap_heatmap.md)),
  a faceted grid of the `top_n_pairs` most differentiated pairs, and (if
  `plot_mean = TRUE`) the posterior mean against the input. They are
  returned as one object whose elements are ordinary `ggplot`s
  (`$heatmap`, `$pairs`, `$mean`) and whose printing stacks them on one
  page. To inspect *every* pair, use
  [`plot_distrib_each_pair`](https://terenceviellard.github.io/BayesOmics/reference/plot_distrib_each_pair.md).

## Usage

``` r
plot_distrib(
  draws,
  group1 = NULL,
  group2 = NULL,
  position = NULL,
  feature = NULL,
  prob_CI = 0.95,
  show_prob = TRUE,
  mean_bar = TRUE,
  index_group1 = NULL,
  index_group2 = NULL,
  plot_mean = TRUE,
  top_n_pairs = 3
)
```

## Arguments

- draws:

  A data frame from
  [`sample_posterior`](https://terenceviellard.github.io/BayesOmics/reference/sample_posterior.md).

- group1:

  The group whose posterior distribution of the mean is plotted. If
  `NULL` (default) and `group2` is also `NULL`, the groups are inferred
  from `draws`.

- group2:

  The group compared to `group1`. If `NULL` (default), see Description.

- position:

  The position to plot: `NULL` (default, the first one), a number (the
  value of the single input), a label such as `"Input_day=14"`, or a
  named list of input values, `list(Input_day = 14, Input_pos = 1)`.
  With a `Block` column in `draws`, the label is
  `"exon1 / Input_day=14"` and the list may name the block,
  `list(Block = "exon1", Input_day = 14)`. No match, or several, is an
  error that lists the candidates.

- feature:

  The Feature to plot, when `draws` contains several.

- prob_CI:

  A number between 0 and 1, the level of the credible interval (CI),
  shown as the side regions (in red) of the distribution. Default 0.95:
  the central region (in blue) holds 95 percent of the probability.

- show_prob:

  Whether to display the probability comparisons between two groups
  (ignored for a single group).

- mean_bar:

  Whether to display the vertical bar at 0 (two groups) or at the mean
  (one group).

- index_group1, index_group2:

  Index of `group1` / `group2` in the axis labels. Default: the group
  names. Only used for one or two groups.

- plot_mean:

  Whether to add the posterior-mean plot when more than two groups are
  involved.

- top_n_pairs:

  Number of most-differentiated pairs detailed in the grid when more
  than two groups are involved. Defaults to 3.

## Value

A single `ggplot` (one or two groups), or a `bayesomics_plots` object
(more than two groups).

## Examples

``` r
data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5)
kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
posterior <- posterior_mean(data, kern)
draws <- sample_posterior(posterior, n = 500)
plot_distrib(draws, group1 = "1", group2 = "2", position = unique(draws$Input)[1])
```
