# Print a set of BayesOmics plots

Stacks the ggplot elements of the set (for example `$heatmap`, `$pairs`
and `$mean` returned by
[`plot_distrib`](https://terenceviellard.github.io/BayesOmics/reference/plot_distrib.md)
with more than two groups) on one page. Each element remains an ordinary
`ggplot` object.

## Usage

``` r
# S3 method for class 'bayesomics_plots'
print(x, ...)
```

## Arguments

- x:

  A `bayesomics_plots` object.

- ...:

  Unused.

## Value

`x`, invisibly.
