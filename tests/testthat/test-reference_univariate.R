# The univariate results (values, draws, logs, object structure) are those of the code before
# the vectorisation (see fixtures/make_reference_univariate.R).

ref <- readRDS(test_path("fixtures", "reference_univariate.rds"))
now <- univariate_snapshot()

test_that("univariate posteriors are unchanged", {
  for (nm in names(ref$posterior)) {
    expect_equal(now$posterior[[nm]], ref$posterior[[nm]], tolerance = 1e-12, info = nm)
  }
})

test_that("closed-form kernel fits are unchanged", {
  for (nm in names(ref$fit)) {
    expect_equal(now$fit[[nm]], ref$fit[[nm]], tolerance = 1e-12, info = nm)
  }
})

test_that("draws and comparisons of univariate posteriors are unchanged", {
  for (nm in names(ref$downstream)) {
    for (what in names(ref$downstream[[nm]])) {
      expect_equal(now$downstream[[nm]][[what]], ref$downstream[[nm]][[what]], tolerance = 1e-12,
                   info = paste(nm, what))
    }
  }
})
