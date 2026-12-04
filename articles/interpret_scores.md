# 06 · Interpreting Wasserstein scores across Features

``` r

library(keRnel)
library(BayesOmics)
library(ggplot2)
```

With many Features, you do not look at each comparison: you want an
**order** (which Features differ most between two groups?) and a
**threshold** (from which score on do we call a Feature different?).
This article builds both from the default score of
[`group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md),
the normalised Wasserstein distance.

## What the score is

For one Feature and two groups,
[`group_diff()`](https://terenceviellard.github.io/BayesOmics/reference/group_diff.md)
returns the Wasserstein distance between the two posteriors, divided by
the square root of the number of positions. Two properties matter for
what follows:

- **0 means identical posteriors**; the score grows with the separation
  of the groups.
- **It does not grow with the number of positions**, so Features
  measured at different numbers of positions are on the same scale.

The score is not a probability and has no universal “significant” value:
its reading comes from where a Feature falls among the others, which is
what the rest of this article does.

## Data: many Features, some of which differ

200 Features, 8 positions each, two groups of 8 replicates. Most
Features have no effect; 15 have a small effect and 15 a large one. In
real data you do not know this truth: here it only lets us check what
the score recovers.

``` r

set.seed(11)
kern_true <- variance_kernel(variance = 10) * se_kernel(length_scale = 60)
simulate <- function(nb_feature, diff_group) {
  simu_db_kernel(kernel = kern_true, nb_feature = nb_feature, nb_position = 8,
                 nb_group = 2, nb_sample = 8, diff_group = diff_group, var_sample = 3,
                 range_input = c(0, 200), integer_input = TRUE, input_grid = TRUE)
}
none  <- simulate(170, 0)
small <- simulate(15, 2)
large <- simulate(15, 4)
small$Feature <- sub("Feature_", "Small_", small$Feature)
large$Feature <- sub("Feature_", "Large_", large$Feature)
data  <- rbind(none, small, large)
length(unique(data$Feature))
#> [1] 200
```

## One score per Feature

Fit, compute the posteriors and the scores. Every function takes the
whole table: each Feature is analysed on its own, and the result is
indexed by Feature.

``` r

kern <- variance_kernel(variance = 1) * se_kernel(length_scale = 50) +
  white_noise_kernel(noise = 1)
fit       <- fit_kernel(data, kern)
posterior <- posterior_mean(data, fit)
scores_by_feature <- group_diff(posterior)
```

`scores_by_feature` has one `2 x 2` matrix per Feature. With two groups
the score is the off-diagonal value; we gather them in one table, sorted
from the most to the least different:

``` r

scores <- data.frame(
  Feature = names(scores_by_feature),
  Score   = vapply(names(scores_by_feature),
                   function(f) unclass(scores_by_feature)[[f]][1, 2], numeric(1)),
  row.names = NULL
)
scores$Truth <- factor(sub("_.*$", "", ifelse(grepl("_", scores$Feature), scores$Feature, "")),
                       levels = c("Feature", "Small", "Large"),
                       labels = c("no effect", "small effect", "large effect"))
scores <- scores[order(scores$Score, decreasing = TRUE), ]
scores$Rank <- seq_len(nrow(scores))
head(scores, 10)
#>        Feature    Score        Truth Rank
#> 195   Large_10 5.856397 large effect    1
#> 190    Large_5 4.019883 large effect    2
#> 196   Large_11 4.013813 large effect    3
#> 189    Large_4 3.980968 large effect    4
#> 197   Large_12 3.926462 large effect    5
#> 174    Small_4 3.876601 small effect    6
#> 172    Small_2 3.799419 small effect    7
#> 65  Feature_65 3.789988    no effect    8
#> 175    Small_5 3.747218 small effect    9
#> 188    Large_3 3.745394 large effect   10
```

The `Truth` column exists only because the data are simulated.

The log of the comparison says whether some Features failed or were
skipped (there should be none here):

``` r

scores_by_feature$log
#> [1] Feature Block   type    message
#> <0 rows> (or 0-length row.names)
```

## The distribution of the scores

The first thing to look at is the distribution of the scores across all
the Features:

``` r

ggplot(scores, aes(Score)) +
  geom_histogram(bins = 40, fill = "grey60", color = "white") +
  labs(x = "Wasserstein score (normalised)", y = "Number of Features")
```

![](interpret_scores_files/figure-html/unnamed-chunk-6-1.png)

Most Features sit in a main mass at low scores; the Features with a real
effect form the tail on the right. Colouring by the (simulated) truth
shows that the tail is made of the Features with an effect, and that the
two groups overlap:

``` r

ggplot(scores, aes(Score, fill = Truth)) +
  geom_histogram(bins = 40, color = "white") +
  scale_fill_manual(values = c("grey70", "#E69F00", "#5E72A4")) +
  labs(x = "Wasserstein score (normalised)", y = "Number of Features", fill = NULL)
```

![](interpret_scores_files/figure-html/unnamed-chunk-7-1.png)

Even Features with no effect have a non-zero score: with a finite number
of replicates, the two posterior means never coincide. That floor is
what the “no effect” mass shows, and it is why the threshold must come
from the distribution rather than from 0.

## The ranked scores

Plotting the scores in decreasing order shows where the curve bends:

``` r

ggplot(scores, aes(Rank, Score, color = Truth)) +
  geom_point(size = 1.5) +
  scale_color_manual(values = c("grey60", "#E69F00", "#5E72A4")) +
  labs(x = "Rank (1 = most different)", y = "Wasserstein score (normalised)", color = NULL)
```

![](interpret_scores_files/figure-html/unnamed-chunk-8-1.png)

## Choosing a threshold

There is no single right threshold; three complementary landmarks help,
and the choice rests on what you will do with the list.

1.  **A quantile of the scores**: keep the top 10 % (or 5 %) of
    Features. It fixes the *number* of Features you will follow up,
    whatever their scores.
2.  **A break in the distribution**: the point where the ranked curve
    flattens into the main mass, or where the histogram shows a dip
    between the mass and the tail.
3.  **Domain knowledge**: the score is a distance between the groups’
    profiles, so a minimal difference of biological interest translates
    into a minimal score.

``` r

q90      <- quantile(scores$Score, 0.90)
domain   <- 2.5   # e.g. "a difference below this is of no interest"
ggplot(scores, aes(Score)) +
  geom_histogram(bins = 40, fill = "grey60", color = "white") +
  geom_vline(xintercept = q90, linetype = "dashed", color = "#E69F00") +
  geom_vline(xintercept = domain, linetype = "dotted", color = "#5E72A4") +
  annotate("text", x = q90, y = Inf, label = " 90% quantile", hjust = 0, vjust = 2, color = "#E69F00") +
  annotate("text", x = domain, y = Inf, label = " domain threshold", hjust = 0, vjust = 4, color = "#5E72A4") +
  labs(x = "Wasserstein score (normalised)", y = "Number of Features")
```

![](interpret_scores_files/figure-html/unnamed-chunk-9-1.png)

Once a threshold is chosen, the selected Features are read off the
table. With the simulated truth we can check what each landmark keeps:

``` r

for (threshold in c(q90, domain)) {
  kept <- scores$Score >= threshold
  cat(sprintf("threshold %.2f: %d Features kept, of which %d with a real effect (out of 30)\n",
              threshold, sum(kept), sum(kept & scores$Truth != "no effect")))
}
#> threshold 3.01: 20 Features kept, of which 17 with a real effect (out of 30)
#> threshold 2.50: 31 Features kept, of which 20 with a real effect (out of 30)
```

A stricter threshold keeps fewer Features and mostly real effects, a
laxer one recovers more of the real effects at the price of more
Features without any. That trade-off is yours to set from the cost of a
false lead.

## Takeaways

- The score has no absolute scale of significance: read it **relative to
  the other Features**, through the table, the histogram and the ranked
  curve.
- Even Features with no effect have a non-zero score, so the threshold
  comes from the distribution (quantile, break, domain knowledge), never
  from 0.
- The score is comparable across Features with different numbers of
  positions.

## Related

[Basic
pipeline](https://terenceviellard.github.io/BayesOmics/articles/basic_pipeline.md)
– [Pooled vs. non-pooled
fitting](https://terenceviellard.github.io/BayesOmics/articles/pooled_vs_nonpooled.md)
– [More than two
groups](https://terenceviellard.github.io/BayesOmics/articles/multi_group.md).
