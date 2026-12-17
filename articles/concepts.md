# Concepts: the model in one page

This page gives the intuition behind every function in the package, with
no code. Each section ends with a pointer to the article that shows it
in practice.

## The question

You measured the same quantity (a protein, a gene, a methylation level…)
at several positions (genomic positions, days, doses…) in two or more
experimental groups, with several replicates per group. You want to
know, position by position or as a whole, **how different the groups
are**, with an honest account of the uncertainty that few replicates
leave. Often you have many such quantities, called **Features**: each is
analysed on its own.

## Data: one row per observation

Every analysis starts from a long table with three required columns:
`Group`, `Sample` (the replicate) and `Output` (the measurement). Three
more are optional:

- `Input` (or several `Input_<name>` columns): the numeric **position**
  of the measurement. It is what gives the positions a geometry: two
  positions with close `Input` values are expected to behave alike.
  Without it, each group is a single position (univariate mode).
- `Feature`: what is analysed (a protein, a gene). Each Feature is
  analysed independently, and the results are indexed by Feature.
- `Block`: an independent chunk of positions, to scale up.

Column names are not case-sensitive. There is no identifier to build: a
position is simply a combination of `Input` values. See [Basic
pipeline](https://terenceviellard.github.io/BayesOmics/articles/basic_pipeline.md)
and [Real
data](https://terenceviellard.github.io/BayesOmics/articles/real_data.md).

## The kernel: encoding “close positions behave alike”

A **kernel** is a function `k(x, x')` returning how strongly two
positions `x` and `x'` co-vary. A Squared Exponential kernel says the
correlation decays smoothly with distance, at a rate set by its *length
scale*; adding a *noise* term accounts for measurement noise, and a
*variance* term sets the overall amplitude. These few numbers are the
**hyperparameters**, and they are learned from the data by maximum
likelihood
([`fit_kernel()`](https://terenceviellard.github.io/BayesOmics/reference/fit_kernel.md)),
not chosen by hand. See [Kernel
choice](https://terenceviellard.github.io/BayesOmics/articles/kernel_choice.md).

## The posterior: what we believe about each group

With the kernel fixed, each group gets a **posterior distribution** over
its vector of values at the positions: a mean (the smoothed,
replicate-averaged profile) and a covariance (how uncertain each
position is, and how uncertainties are tied together). Fewer replicates
give a wider posterior; a shared kernel means groups are described by
the same notion of closeness.
[`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
computes this in closed form. See [Pooled
vs. non-pooled](https://terenceviellard.github.io/BayesOmics/articles/pooled_vs_nonpooled.md)
and [Unequal sample
sizes](https://terenceviellard.github.io/BayesOmics/articles/unequal_sample_size.md).

## Comparing groups: a distance between posteriors

Comparing two groups means comparing two Gaussian posteriors.
[`group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md)
returns, for every pair of groups, a distance between them. Two
summaries cover most needs:

- the **overlapping coefficient (OVL)**: the share of probability mass
  the two posteriors have in common, from 0 (disjoint) to 1 (identical).
  It is exact at one position;
- the **Wasserstein distance**, a distance in the units of the data,
  which we normalise by the number of positions so that it does not grow
  with it. It is the default.

OVL is intuitive but saturates near 0 once many positions are compared
jointly; the normalised Wasserstein stays readable. See [Interpreting
scores](https://terenceviellard.github.io/BayesOmics/articles/interpret_scores.md)
and [More than two
groups](https://terenceviellard.github.io/BayesOmics/articles/multi_group.md).

## Looking at the results

Every plot function takes the result of
[`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md),
except
[`plot_data()`](https://terenceviellard.github.io/BayesOmics/reference/plot_data.md),
which shows the observations before any model. See [Which plot for which
question](https://terenceviellard.github.io/BayesOmics/articles/plots.md).

## Several Features: results indexed by Feature

With a `Feature` column,
[`fit_kernel()`](https://terenceviellard.github.io/BayesOmics/reference/fit_kernel.md),
[`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
and the comparisons return one result per Feature, with a `$log` that
records the Features that failed or were skipped (the others are not
affected).

## Scale: when there are many positions

The posterior involves a covariance matrix as large as the number of
positions, and inverting it becomes costly. A **Block** column splits
the positions into independent blocks, trading a little cross-block
correlation for a much smaller problem per block. See [Several
covariance
structures](https://terenceviellard.github.io/BayesOmics/articles/covariance_structures.md).

## Assumptions to keep in mind

- Within a group, every replicate is measured at every position of the
  group (incomplete replicates are an error, or are dropped on request),
  and every group being compared shares the same positions.
- Replicates within a group are exchangeable: the model has no built-in
  notion of pairing or batch.
- Posteriors are Gaussian: the model targets continuous, roughly
  symmetric measurements (transform counts or proportions first when
  needed).

## Glossary

| Term | Meaning |
|----|----|
| Feature | What is analysed (a protein, a gene); each Feature is analysed on its own |
| Position | One combination of `Input` values (or the single constant position without input) |
| `Input`, `Input_<name>` | Numeric location of a position; drives the kernel |
| Kernel | Function giving the covariance of two positions from their locations |
| Hyperparameters | Kernel parameters (variance, length scale, noise) fitted from the data |
| Posterior | Distribution of a group’s vector of values at the positions given the data |
| `pooled` | `TRUE`: one kernel for all groups; `FALSE`: one per group |
| OVL | Overlapping coefficient between two posteriors, in `[0, 1]` |
| Wasserstein | Distance between two posteriors, in the data’s units |
| Block | Subset of positions fitted independently of the others |

## Where next

New to the package? Start with [Basic
pipeline](https://terenceviellard.github.io/BayesOmics/articles/basic_pipeline.md).
Something failing? See
[Troubleshooting](https://terenceviellard.github.io/BayesOmics/articles/troubleshooting.md).
