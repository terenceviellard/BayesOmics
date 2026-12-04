# Gaussian Overlapping Coefficient (OVL) Metric

The overlapping coefficient \\\int\min(f_1,f_2)\\dx\\ between two
groups' posteriors, in \\\[0, 1\]\\ (1 = identical). It is defined for a
**single position** only (univariate analysis, or one position at a
time): the two posteriors are then univariate Gaussians
\\N(\mu_1,\sigma_1^2)\\ and \\N(\mu_2,\sigma_2^2)\\ and the overlap is
exact, whatever the variances. With equal variances it is
\\2\Phi(-\|\mu_1-\mu_2\|/(2\sigma))\\; otherwise the two densities cross
at the two roots of a quadratic and the overlap is the sum of the three
corresponding Gaussian probabilities.

With several positions the joint overlap collapses toward 0 as the
number of positions grows (every position must overlap at once), so it
is refused: use
[`marginal_metric`](https://terenceviellard.github.io/BayesOmics/reference/marginal_metric.md)`(ovl_metric())`
to average the per-position overlaps, or the default of
[`group_diff`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md).

## Usage

``` r
ovl_metric()
```

## Value

A `distance_metric` object.
