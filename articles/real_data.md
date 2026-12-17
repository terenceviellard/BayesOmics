# 03 · Working from real data instead of a simulation

``` r

library(keRnel)
library(BayesOmics)
library(ggplot2)
```

Every earlier example started from
[`simu_db_kernel()`](https://terenceviellard.github.io/BayesOmics/reference/simu_db_kernel.md).
Real data needs the same columns, but getting there involves choices
[`simu_db_kernel()`](https://terenceviellard.github.io/BayesOmics/reference/simu_db_kernel.md)
made for you: which axis is `Input`, and what counts as a replicate.
[`datasets::ChickWeight`](https://rdrr.io/r/datasets/ChickWeight.html)
(shipped with base R, no omics data needed to illustrate this) stands in
for a real longitudinal measurement:

| BayesOmics column | Here | Required |
|----|----|----|
| `Input` | age in days (one value = one position) | no (omit it for a univariate analysis) |
| `Sample` | one chick (a real biological replicate) | yes |
| `Group` | diet | yes |
| `Output` | body weight (g) | yes |
| `Feature` | the analysed series (none here: one) | no |
| `Block` | independent chunk of positions | no |

Column names are not case-sensitive. There is no identifier column to
build: the position of a row is simply its `Input` value (or its values,
with several `Input_<name>` columns).

## Reshape into the long format

Real longitudinal data has dropout: some chicks miss weighing days. A
replicate must have every position of its group, so we keep the 11
standard days and let BayesOmics drop the incomplete chicks with
`incomplete = "drop"` (without it, an incomplete replicate is an error
that names it):

``` r

data("ChickWeight", package = "datasets")
cw <- as.data.frame(ChickWeight)
std_days <- c(0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20)
cw <- cw[cw$Diet %in% c("1", "3") & cw$Time %in% std_days, ]

data_all <- data.frame(Group  = paste0("Diet", cw$Diet),
                       Sample = as.character(cw$Chick),
                       Input  = cw$Time,
                       Output = cw$weight,
                       stringsAsFactors = FALSE)
head(data_all, 4)
#>   Group Sample Input Output
#> 1 Diet1      1     0     42
#> 2 Diet1      1     2     51
#> 3 Diet1      1     4     59
#> 4 Diet1      1     6     64
```

Each point is one chick, coloured by diet, and the lines join the means
– the same long-format data frame every other article’s
[`simu_db_kernel()`](https://terenceviellard.github.io/BayesOmics/reference/simu_db_kernel.md)
output has, just built by hand here instead of simulated:

``` r

plot_data(data_all) + ggplot2::labs(x = "Age (days)", y = "Weight (g)")
```

![Weight of every chick against age, by diet, with the mean of each
diet](real_data_files/figure-html/unnamed-chunk-3-1.png)

## Fit and compare, as usual

Nothing pipeline-specific changes from here:

``` r

kern <- variance_kernel(variance = 2000) * se_kernel(length_scale = 5) +
  white_noise_kernel(noise = 100)
fit       <- fit_kernel(data_all, kern, incomplete = "drop")
posterior <- posterior_mean(data_all, fit, incomplete = "drop")
posterior
#> <BayesOmics posterior> 2 group(s), 11 position(s), 1 kernel matrix/matrices
#> 
#> -- Group Diet1 (11 position(s), 17 replicate(s)) --
#> Posterior mean:
#>  Input=0  Input=2  Input=4  Input=6  Input=8 Input=10 Input=12 Input=14 
#>   45.504   51.560   60.004   70.337   83.393   97.837  114.060  125.837 
#> Input=16 Input=18 
#>  142.837  156.337 
#> Posterior covariance:
#>          Input=0 Input=2 Input=4 Input=6 Input=8 Input=10 Input=12 Input=14
#> Input=0  277.008 272.350 259.781 240.109 215.045  186.624  156.938  127.882
#> Input=2  272.350 277.008 272.350 259.781 240.109  215.045  186.624  156.938
#> Input=4  259.781 272.350 277.008 272.350 259.781  240.109  215.045  186.624
#> Input=6  240.109 259.781 272.350 277.008 272.350  259.781  240.109  215.045
#> Input=8  215.045 240.109 259.781 272.350 277.008  272.350  259.781  240.109
#> Input=10 186.624 215.045 240.109 259.781 272.350  277.008  272.350  259.781
#> Input=12 156.938 186.624 215.045 240.109 259.781  272.350  277.008  272.350
#> Input=14 127.882 156.938 186.624 215.045 240.109  259.781  272.350  277.008
#> Input=16 100.974 127.882 156.938 186.624 215.045  240.109  259.781  272.350
#> Input=18  77.256 100.974 127.882 156.938 186.624  215.045  240.109  259.781
#>          Input=16 Input=18
#> Input=0   100.974   77.256
#> Input=2   127.882  100.974
#> Input=4   156.938  127.882
#> Input=6   186.624  156.938
#> Input=8   215.045  186.624
#> Input=10  240.109  215.045
#> Input=12  259.781  240.109
#> Input=14  272.350  259.781
#> Input=16  277.008  272.350
#> Input=18  272.350  277.008
#> ... 1 more position(s) not shown
#> 
#> -- Group Diet3 (11 position(s), 10 replicate(s)) --
#> Posterior mean:
#>  Input=0  Input=2  Input=4  Input=6  Input=8 Input=10 Input=12 Input=14 
#>   47.279   56.007   66.734   81.007   99.643  116.643  141.461  159.734 
#> Input=16 Input=18 
#>  189.643  222.098 
#> Posterior covariance:
#>          Input=0 Input=2 Input=4 Input=6 Input=8 Input=10 Input=12 Input=14
#> Input=0  453.286 445.664 425.097 392.905 351.891  305.385  256.808  209.261
#> Input=2  445.664 453.286 445.664 425.097 392.905  351.891  305.385  256.808
#> Input=4  425.097 445.664 453.286 445.664 425.097  392.905  351.891  305.385
#> Input=6  392.905 425.097 445.664 453.286 445.664  425.097  392.905  351.891
#> Input=8  351.891 392.905 425.097 445.664 453.286  445.664  425.097  392.905
#> Input=10 305.385 351.891 392.905 425.097 445.664  453.286  445.664  425.097
#> Input=12 256.808 305.385 351.891 392.905 425.097  445.664  453.286  445.664
#> Input=14 209.261 256.808 305.385 351.891 392.905  425.097  445.664  453.286
#> Input=16 165.230 209.261 256.808 305.385 351.891  392.905  425.097  445.664
#> Input=18 126.418 165.230 209.261 256.808 305.385  351.891  392.905  425.097
#>          Input=16 Input=18
#> Input=0   165.230  126.418
#> Input=2   209.261  165.230
#> Input=4   256.808  209.261
#> Input=6   305.385  256.808
#> Input=8   351.891  305.385
#> Input=10  392.905  351.891
#> Input=12  425.097  392.905
#> Input=14  445.664  425.097
#> Input=16  453.286  445.664
#> Input=18  445.664  453.286
#> ... 1 more position(s) not shown
```

The print says how many replicates were dropped. Then compare the diets:

``` r

group_diff(posterior)
#> Metric: normalised_metric(wasserstein_metric(), power = 0.5) 
#> 
#>          Diet1    Diet3
#> Diet1  0.00000 37.65386
#> Diet3 37.65386  0.00000
```

The default distance is the normalised Wasserstein: it stays
interpretable across the 11 days at once (here on the scale of grams).
See the metric-choice article for the alternatives and for why the
overlap saturates with many positions.

The posterior mean of each diet, and the days on which the diets overlap
least:

``` r

plot_trajectory(posterior, bands = TRUE)
```

![](real_data_files/figure-html/unnamed-chunk-6-1.png)

``` r

plot_univariate_comparison(posterior, threshold = 0.2)
```

![](real_data_files/figure-html/unnamed-chunk-6-2.png)

## Takeaways

- Real data needs no identifier column: `Input` is the position. What
  you must decide is which real axis is `Input`, which is `Sample` (the
  replicate) and which is `Group`.
- Replicates that lack some positions are an error unless you ask for
  `incomplete = "drop"`: decide it before fitting.

## Bonus: let an AI assistant write the reshaping code for you

The step above is mechanical once you know which of your raw columns
plays which role, but the mapping itself is dataset-specific. The
following prompt (fill in the bracketed description of your own data)
gives an AI assistant everything it needs to write that reshaping code
directly:

``` text
I have a dataset I want to reshape into the long format required by the R
package BayesOmics (Bayesian kernel-based differential analysis). BayesOmics
needs a data frame with these columns (names are not case-sensitive):

- Group: the experimental condition/group each observation belongs to.
- Sample: the replicate identifier within a group (e.g. a subject, a
  biological replicate, an individual).
- Output: the observed numeric measurement (finite, no missing values).
- Input (optional): the NUMERIC covariate along which correlation is modeled
  (e.g. genomic position, age, dose). With several covariates, use one column
  per covariate named Input_<name> (e.g. Input_age, Input_dose). Omit it for a
  single scalar per replicate.
- Feature (optional): the identifier of what is analysed (a protein, a gene).
  Each Feature is analysed independently.
- Block (optional): a label splitting the positions of a Feature into
  independent chunks (to scale up).

Constraints to respect:
1. Exactly one row per (Feature, Group, Sample, position), where a position is
   one combination of Input values.
2. Every replicate (Sample) of a Group must have all the positions of that
   Group; incomplete replicates are dropped (report how many).
3. The groups to compare must be measured at the same positions.
4. Group, Sample and Feature should be character columns, not factors.

Here is a description of my raw dataset: [describe your raw column names and
what each one means -- which column is the group/condition, which is the
replicate, which is the numeric position/covariate, which is the
measurement, and any known data-quality issues like missing values].

Please write R code (base R or dplyr/tidyr, whichever is cleaner) that:
1. Loads/reads my raw data.
2. Reshapes it into the BayesOmics long format described above.
3. Reports which replicates are incomplete.
4. Prints head() of the result, and confirms for at least two groups that
   they share the exact same positions (e.g. via setequal()).
```

## Related

[Interpreting
scores](https://terenceviellard.github.io/BayesOmics/articles/interpret_scores.md)
– [Comparing groups with different sample
sizes](https://terenceviellard.github.io/BayesOmics/articles/unequal_sample_size.md).
