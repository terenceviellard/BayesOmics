# Wasserstein-2 (Frechet) Distance Metric

The 2-Wasserstein distance between two multivariate Gaussian posteriors.
When the two covariances are proportional (as for groups sharing a
kernel and differing only by their number of replicates), a closed-form
shortcut avoids a matrix square root entirely; the general
eigendecomposition-based formula is used otherwise. Both give the same
value.

## Usage

``` r
wasserstein_metric()
```

## Value

A `distance_metric` object.
