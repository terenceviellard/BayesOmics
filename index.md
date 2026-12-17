# BayesOmics

BayesOmics is an R package for Bayesian differential analysis of omics
data. It places a kernel over the feature dimension (genomic position,
mass-to-charge ratio, retention time, …) to capture correlation
structure, fits that kernel by maximum likelihood, and computes a
posterior profile per group. Groups are then compared as complete
multivariate profiles via a distance between their posteriors
(normalised Wasserstein by default), giving a single, interpretable
differential-analysis statistic per region (an exact overlapping
coefficient, OVL, is available for a single position).

The analysis runs in four steps: simulate or load the data, fit the
kernel hyperparameters, compute one posterior per group, then compare
the groups with a distance between posteriors (normalised Wasserstein by
default).

## When to use BayesOmics

BayesOmics is designed for datasets where features are not independent
but share a meaningful ordering or distance along some axis — genomic
position, retention time, dose level, time point, m/z ratio, or any
other continuous covariate. Classical per-feature tests (t-test, limma)
ignore that structure and multiply the number of comparisons. BayesOmics
instead models the whole region jointly: it fits a kernel over the
feature axis to capture the correlation pattern, then derives one
posterior profile per group and compares groups as complete multivariate
objects via a single distance between posteriors (normalised Wasserstein
by default).

Typical use cases:

- **Longitudinal / time-course** omics: features ordered by time point
  or dose
- **Spatial genomics**: features ordered by chromosomal position
  (methylation, ChIP-seq, ATAC-seq)
- Any experiment where the signal is expected to vary smoothly across
  the feature axis

## Input format

One row per measurement, with these columns (names are not
case-sensitive):

- `Group`: the condition being compared (required);
- `Sample`: the replicate within a group (required);
- `Output`: the measured value (required);
- `Input` (or `Input_<name>` for several inputs, e.g. `Input_day`,
  `Input_pos`): the position of the measurement along the axis the
  kernel acts on. Omit it for a univariate analysis;
- `Feature` (optional): the analysed unit, e.g. a protein. Each
  `Feature` is an independent analysis:
  [`fit_kernel()`](https://terenceviellard.github.io/BayesOmics/reference/fit_kernel.md),
  [`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
  and the comparisons loop over the Features and return one result per
  Feature, with a `$log` of the Features that failed or were skipped;
- `Block` (optional): a label splitting the positions of a Feature into
  independent chunks. Each block gets its own kernel, and the blocks are
  combined into one posterior (positions in different blocks are treated
  as independent).

BayesOmics identifies positions internally (`.id`, built from the exact
`Input` values), so there is no `ID` column to supply.

## Key assumptions

- Each **Feature** is analysed on its own: a Feature that fails (e.g. a
  constant output) is recorded in the log and does not stop the others.
- Positions in different **Blocks** are independent: choose blocks so
  that correlation between them is negligible.
- Within a group, every position must have the **same number of
  replicates** (`Sample`); use `incomplete = "drop"` to discard
  incomplete replicates instead of stopping.
- Groups being compared must cover the **same set of positions**. Groups
  may have different numbers of replicates.
- The noise is part of the kernel
  (e.g. `+ keRnel::white_noise_kernel()`).

See
[Troubleshooting](https://terenceviellard.github.io/BayesOmics/articles/troubleshooting.html)
for the exact error raised when these conditions are not met.

## Explore the documentation

[![Simulate or load](reference/figures/home-load.png)**1 - Simulate or
load**  
Build the long-format table from a simulation or your
data.](https://terenceviellard.github.io/BayesOmics/articles/real_data.html)

[![Fit the kernel](reference/figures/home-kernel.png)**2 - Fit the
kernel**  
Choose a kernel and learn its hyperparameters from the
data.](https://terenceviellard.github.io/BayesOmics/articles/kernel_choice.html)

[![Compare groups](reference/figures/home-compare.png)**3 - Compare
groups**  
Posteriors and distances between them, for two groups or
many.](https://terenceviellard.github.io/BayesOmics/articles/multi_group.html)

[![Visualize](reference/figures/home-visualize.png)**4 - Visualize**  
The key figures at a glance, each linking to its
article.](https://terenceviellard.github.io/BayesOmics/articles/gallery.html)

New to the model? Read
[Concepts](https://terenceviellard.github.io/BayesOmics/articles/concepts.html)
first, then the [Basic
pipeline](https://terenceviellard.github.io/BayesOmics/articles/basic_pipeline.html).
The full function list is in the
[Reference](https://terenceviellard.github.io/BayesOmics/reference/index.html).

## Installation

``` r

# install.packages("pak")
pak::pak("terenceviellard/BayesOmics")
```

## Dependencies

BayesOmics depends on the companion package
[**keRnel**](https://github.com/terenceviellard/keRnel) for kernel
classes, pairwise kernel computation, and hyperparameter management.
Both packages are installed together via
`pak::pak("terenceviellard/BayesOmics")`.

CRAN dependencies: `mvtnorm`, `ggplot2`, `dplyr`.

## Go further

| Vignette | What you will find |
|----|----|
| [01 Basic pipeline](https://terenceviellard.github.io/BayesOmics/articles/basic_pipeline.html) | The complete two-group walkthrough - kernel choice, hyperparameter fitting, posterior computation, [`group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md). |
| [Which plot for which question](https://terenceviellard.github.io/BayesOmics/articles/plots.html) | The plots of the package, what each one answers and what it takes. |
| [05 More than two groups](https://terenceviellard.github.io/BayesOmics/articles/multi_group.html) | Reading a [`group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md) matrix and [`plot_multi_diff()`](https://terenceviellard.github.io/BayesOmics/reference/plot_multi_diff.md) output for more than two groups (e.g. a dose-response design). |
| [06 Interpreting scores](https://terenceviellard.github.io/BayesOmics/articles/interpret_scores.html) | Ranking many Features by their Wasserstein score, reading the distribution of scores and choosing a threshold. |
| [07 Unequal sample sizes](https://terenceviellard.github.io/BayesOmics/articles/unequal_sample_size.html) | How unbalanced designs affect posterior width and the distance, and why the comparison remains valid with unequal sample sizes. |
| [10 Several covariance structures](https://terenceviellard.github.io/BayesOmics/articles/covariance_structures.html) | One kernel per `Block` of positions, to mix smooth and rough regions in one analysis. |
| [Troubleshooting](https://terenceviellard.github.io/BayesOmics/articles/troubleshooting.html) | Exact error messages you may encounter, what causes each of them, and the targeted fix. |
