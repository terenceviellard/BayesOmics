# Package index

## Simulate data

- [`simu_db()`](https://terenceviellard.github.io/BayesOmics/reference/simu_db.md)
  : Generate a Synthetic Dataset for BayesOmics
- [`simu_db_kernel()`](https://terenceviellard.github.io/BayesOmics/reference/simu_db_kernel.md)
  : Generate a Synthetic Dataset with Kernel-Structured Covariance

## Fit the kernel

- [`fit_kernel()`](https://terenceviellard.github.io/BayesOmics/reference/fit_kernel.md)
  : Optimize the Kernel Hyperparameters
- [`print(`*`<bayesomics_fit_set>`*`)`](https://terenceviellard.github.io/BayesOmics/reference/print.bayesomics_fit_set.md)
  [`print(`*`<bayesomics_block_kernels>`*`)`](https://terenceviellard.github.io/BayesOmics/reference/print.bayesomics_fit_set.md)
  : Print the Kernels Fitted for Several Features or Blocks

## Posterior

- [`posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/posterior_mean.md)
  : Compute Posterior Means for Different Groups
- [`sample_posterior()`](https://terenceviellard.github.io/BayesOmics/reference/sample_posterior.md)
  : Draw from the Posterior Distribution of Each Group
- [`get_sigmak()`](https://terenceviellard.github.io/BayesOmics/reference/get_sigmak.md)
  : Posterior covariance of one group
- [`print(`*`<bayesomics_posterior>`*`)`](https://terenceviellard.github.io/BayesOmics/reference/print.bayesomics_posterior.md)
  : Print a BayesOmics Posterior Object
- [`print(`*`<bayesomics_posterior_set>`*`)`](https://terenceviellard.github.io/BayesOmics/reference/print.bayesomics_posterior_set.md)
  : Print the Posteriors of Several Features

## Differential analysis

- [`group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md)
  : Compare the Groups of a Posterior, with a Sensible Default Metric
- [`compute_group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/compute_group_diff.md)
  : Compute a Pairwise Group-Difference Metric
- [`compute_group_diff_samples()`](https://terenceviellard.github.io/BayesOmics/reference/compute_group_diff_samples.md)
  : Compute a Pairwise Draw-Based Group-Difference Metric
- [`compute_multi_diff()`](https://terenceviellard.github.io/BayesOmics/reference/compute_multi_diff.md)
  : Compute the Multivariate Distribution of Group Differences
- [`print(`*`<group_diff_result>`*`)`](https://terenceviellard.github.io/BayesOmics/reference/print.group_diff_result.md)
  : Print a Group-Difference Result
- [`print(`*`<bayesomics_diff_set>`*`)`](https://terenceviellard.github.io/BayesOmics/reference/print.bayesomics_diff_set.md)
  : Print Comparisons or Draws Differences of Several Features

## Distance metrics

- [`ovl_metric()`](https://terenceviellard.github.io/BayesOmics/reference/ovl_metric.md)
  : Gaussian Overlapping Coefficient (OVL) Metric
- [`wasserstein_metric()`](https://terenceviellard.github.io/BayesOmics/reference/wasserstein_metric.md)
  : Wasserstein-2 (Frechet) Distance Metric
- [`kl_metric()`](https://terenceviellard.github.io/BayesOmics/reference/kl_metric.md)
  : Kullback-Leibler Divergence Metric
- [`jeffreys_metric()`](https://terenceviellard.github.io/BayesOmics/reference/jeffreys_metric.md)
  : Symmetrized Jeffreys Divergence Metric
- [`bhattacharyya_metric()`](https://terenceviellard.github.io/BayesOmics/reference/bhattacharyya_metric.md)
  : Bhattacharyya Distance Metric
- [`hellinger_metric()`](https://terenceviellard.github.io/BayesOmics/reference/hellinger_metric.md)
  : Hellinger Distance Metric
- [`mahalanobis_metric()`](https://terenceviellard.github.io/BayesOmics/reference/mahalanobis_metric.md)
  : Mahalanobis Distance Metric
- [`mean_diff_metric()`](https://terenceviellard.github.io/BayesOmics/reference/mean_diff_metric.md)
  : Mean Absolute Difference of Means Metric
- [`tvd_metric()`](https://terenceviellard.github.io/BayesOmics/reference/tvd_metric.md)
  : Total Variation Distance
- [`normalised_metric()`](https://terenceviellard.github.io/BayesOmics/reference/normalised_metric.md)
  : Normalised Metric
- [`marginal_metric()`](https://terenceviellard.github.io/BayesOmics/reference/marginal_metric.md)
  : Marginal-Averaged Metric
- [`significant_fraction_metric()`](https://terenceviellard.github.io/BayesOmics/reference/significant_fraction_metric.md)
  : Fraction of Individually Significant Features
- [`energy_metric()`](https://terenceviellard.github.io/BayesOmics/reference/energy_metric.md)
  : Energy Distance Metric
- [`mmd_metric()`](https://terenceviellard.github.io/BayesOmics/reference/mmd_metric.md)
  : Maximum Mean Discrepancy (MMD) Metric
- [`sliced_wasserstein_metric()`](https://terenceviellard.github.io/BayesOmics/reference/sliced_wasserstein_metric.md)
  : Sliced Wasserstein Distance Metric
- [`evaluate_metric()`](https://terenceviellard.github.io/BayesOmics/reference/evaluate_metric.md)
  [`is_symmetric_metric()`](https://terenceviellard.github.io/BayesOmics/reference/evaluate_metric.md)
  : Group-Difference Metrics for BayesOmics Posteriors
- [`evaluate_sample_metric()`](https://terenceviellard.github.io/BayesOmics/reference/evaluate_sample_metric.md)
  : Draw-Based Group-Difference Metrics

## Plots

- [`plot_distrib()`](https://terenceviellard.github.io/BayesOmics/reference/plot_distrib.md)
  : Plot the posterior distribution(s) of the difference of means
- [`plot_distrib_each_pair()`](https://terenceviellard.github.io/BayesOmics/reference/plot_distrib_each_pair.md)
  : Plot each pairwise group comparison separately
- [`plot_group_overlap_heatmap()`](https://terenceviellard.github.io/BayesOmics/reference/plot_group_overlap_heatmap.md)
  : Plot a heatmap of pairwise group overlap coefficients
- [`plot_multi_diff()`](https://terenceviellard.github.io/BayesOmics/reference/plot_multi_diff.md)
  : Plot a multivariate summary of group differences
- [`plot_posterior_mean()`](https://terenceviellard.github.io/BayesOmics/reference/plot_posterior_mean.md)
  : Plot the posterior mean as a function of the input
- [`plot_posterior_overlap()`](https://terenceviellard.github.io/BayesOmics/reference/plot_posterior_overlap.md)
  : Plot overlaid posterior distributions and their overlap
- [`print(`*`<bayesomics_plots>`*`)`](https://terenceviellard.github.io/BayesOmics/reference/print.bayesomics_plots.md)
  : Print a set of BayesOmics plots
