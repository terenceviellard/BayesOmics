# Freezes the results of the univariate analyses computed by the code before the
# vectorisation (commit 015925e). Do not regenerate it to make a failing test pass.
#
# Usage, from the package root:  Rscript tests/testthat/fixtures/make_reference_univariate.R

devtools::load_all(".", quiet = TRUE)
source(file.path("tests", "testthat", "helper-univariate.R"))
saveRDS(univariate_snapshot(), file.path("tests", "testthat", "fixtures", "reference_univariate.rds"),
        compress = "xz")
