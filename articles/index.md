# Articles

### Start here

The model in one page, before any code.

- [Concepts: the model in one
  page](https://terenceviellard.github.io/BayesOmics/articles/concepts.md):

  What BayesOmics models, how the kernel enters, and what comparing two
  posteriors means.

### Beginner

Your first comparison, from simulated data to your own dataset.

- [01 · Basic pipeline: comparing two groups with a spatial
  kernel](https://terenceviellard.github.io/BayesOmics/articles/basic_pipeline.md):

  The full two-group pipeline on simulated data: kernel, hyperparameter
  fit, posteriors, group comparison.

- [Which plot for which
  question](https://terenceviellard.github.io/BayesOmics/articles/plots.md):

  The nine plots of the package, what each one answers and what it
  takes.

- [02 · Univariate mode: comparing two groups with no
  input](https://terenceviellard.github.io/BayesOmics/articles/univariate.md):

  Compare two groups when there is no input: one scalar per replicate,
  fitted in closed form.

- [03 · Working from real data instead of a
  simulation](https://terenceviellard.github.io/BayesOmics/articles/real_data.md):

  Turn your own dataset into the BayesOmics long format, with a
  ready-to-use AI prompt.

### Intermediate

Modelling choices and reading results with several groups.

- [04 · Pooled vs. non-pooled: one kernel for every group, or one per
  group](https://terenceviellard.github.io/BayesOmics/articles/pooled_vs_nonpooled.md):

  One shared kernel for every group, or one independent kernel per
  group: what changes.

- [05 · Comparing more than two
  groups](https://terenceviellard.github.io/BayesOmics/articles/multi_group.md):

  Read a pairwise matrix and the multi-group overview plot for three or
  more groups.

- [06 · Interpreting Wasserstein scores across
  Features](https://terenceviellard.github.io/BayesOmics/articles/interpret_scores.md):

  Rank many Features by their Wasserstein score, read the distribution
  of scores, and choose a threshold.

- [07 · Comparing groups with different sample
  sizes](https://terenceviellard.github.io/BayesOmics/articles/unequal_sample_size.md):

  Compare groups with different replicate counts and see how it affects
  posterior width.

### Advanced

Other kernels, multi-dimensional inputs and scaling up.

- [08 · Using a kernel other than Squared
  Exponential](https://terenceviellard.github.io/BayesOmics/articles/kernel_choice.md):

  Beyond the Squared Exponential kernel: choosing and composing other
  kernels.

- [09 · Input with more than one
  dimension](https://terenceviellard.github.io/BayesOmics/articles/multi_dim_input.md):

  Features located by several covariates at once, and why the kernel
  factorizes on a grid.

- [10 · Several covariance structures in one
  analysis](https://terenceviellard.github.io/BayesOmics/articles/covariance_structures.md):

  Give each Block of positions its own kernel, to mix smooth and rough
  regions in one analysis.

### Gallery

The key figures at a glance, each linking to its article.

- [Gallery](https://terenceviellard.github.io/BayesOmics/articles/gallery.md):

  The key figures of the package at a glance, each linking to the
  article that explains it.

### Troubleshooting

- [Troubleshooting: common errors and how to fix
  them](https://terenceviellard.github.io/BayesOmics/articles/troubleshooting.md):
