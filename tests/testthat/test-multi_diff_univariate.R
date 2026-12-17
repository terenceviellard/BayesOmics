# The univariate shortcut of compute_multi_diff() gives the same result as the analysis of one
# Feature after the other (compute_multi_diff_one()), which it leaves the irregular Features to.

one_by_one <- function(draws) {
  over_features(split_draws_by_feature(draws), compute_multi_diff_one, "bayesomics_diff_set")
}

# Group names whose order differs between sort() and dplyr (upper and lower case).
case_draws <- function() {
  d <- expand.grid(Iter = 1:25, Group = c("b", "A", "a"), Feature = paste0("f", c(3, 1, 2)),
                   stringsAsFactors = FALSE)
  set.seed(3)
  d$Draw <- stats::rnorm(nrow(d))
  d[sample(nrow(d)), ]
}

expect_same <- function(draws) {
  expect_equal(suppressWarnings(compute_multi_diff(draws)), suppressWarnings(one_by_one(draws)),
               tolerance = 1e-12)
}

test_that("the shortcut applies to univariate draws with a Feature column only", {
  d <- case_draws()
  expect_true(is_univariate_draws(d))
  expect_false(is_univariate_draws(d[names(d) != "Feature"]))
  expect_false(is_univariate_draws(cbind(d, Input = 1)))
  expect_false(is_univariate_draws(cbind(d, Block = "a")))
})

test_that("regular Features give the same result", {
  d <- case_draws()
  expect_same(d)
  expect_same(d[!(d$Feature == "f1" & d$Group == "b"), ])   # two groups here, three elsewhere
  lower <- d
  names(lower)[names(lower) == "Feature"] <- "feature"
  expect_same(lower)
})

test_that("irregular Features are left to the general code", {
  d <- case_draws()
  single <- d[!(d$Feature == "f1" & d$Group != "A"), ]                  # one group
  missing <- d[!(d$Feature == "f1" & d$Group == "A" & d$Iter == 4), ]   # a draw is missing
  repeated <- rbind(d, d[d$Feature == "f2" & d$Iter == 7, ])            # a draw is repeated
  other <- d
  other$Iter[other$Feature == "f3" & other$Group == "a"] <- other$Iter[other$Feature == "f3" & other$Group == "a"] + 100L
  short <- d[!(d$Feature == "f2" & d$Iter > 10), ]                      # fewer draws, still valid
  for (x in list(single, missing, repeated, other, short)) expect_same(x)
  expect_equal(nrow(compute_multi_diff(single)$log), 1)
  all_bad <- d[d$Group == "A", ]
  expect_warning(compute_multi_diff(all_bad), "failed for every Feature")
  expect_same(all_bad)
})
