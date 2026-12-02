make_db <- function() {
  d <- expand.grid(Input_pos = c(100, 400), input_Day = c(0, 30), SAMPLE = c("p1", "p2"),
                   group = c("A", "B"), stringsAsFactors = FALSE)
  d$Output  <- seq_len(nrow(d))
  d$Feature <- "gene1"
  d
}

# ---- find_columns() ---------------------------------------------------------

test_that("find_columns() is case-insensitive and keeps the user's spelling", {
  cols <- find_columns(make_db())
  expect_identical(unname(cols[c("output", "group", "sample", "feature")]),
                   c("Output", "group", "SAMPLE", "Feature"))
  expect_identical(unname(cols[c("input_day", "input_pos")]), c("input_Day", "Input_pos"))
})

test_that("find_columns() orders input columns alphabetically, whatever the case or column order", {
  d <- data.frame(Output = 1, Group = "A", Sample = "s", INPUT_Pos = 1, input_DAY = 2)
  expect_identical(names(find_columns(d)), c("output", "group", "sample", "input_day", "input_pos"))
})

test_that("find_columns() sorts numbered inputs naturally (input_2 before input_10)", {
  d <- data.frame(Output = 1, Group = "A", Sample = "s", input_10 = 1, input_2 = 2)
  expect_identical(names(find_columns(d))[4:5], c("input_2", "input_10"))
})

test_that("find_columns() errors on names differing only by case", {
  d <- data.frame(Output = 1, Group = "A", Sample = "s", Input_day = 1, input_day = 2)
  expect_error(find_columns(d), "differ only by case")
})

test_that("find_columns() errors when Output, Group or Sample is missing", {
  d <- data.frame(Output = 1, Group = "A")
  expect_error(find_columns(d), "Sample")
})

test_that("find_columns() errors on Input together with Input_<name>", {
  d <- data.frame(Output = 1, Group = "A", Sample = "s", Input = 1, Input_day = 2)
  expect_error(find_columns(d), "either a single 'Input'")
})

test_that("find_columns() errors on the former long format Input_ID", {
  d <- data.frame(Output = 1, Group = "A", Sample = "s", Input_ID = 1, Input = 5)
  expect_error(find_columns(d), "Input_ID")
})

test_that("find_columns() ignores a column called ID and an input name without underscore", {
  d <- data.frame(Output = 1, Group = "A", Sample = "s", ID = "x", Inputday = 3)
  expect_identical(names(find_columns(d)), c("output", "group", "sample"))
})

# ---- prepare_data(): output ---------------------------------------------------

test_that("prepare_data() returns standardised data, positions and columns", {
  p <- prepare_data(make_db())
  expect_named(p$data, c("group", "sample", "output", ".id"))
  expect_equal(nrow(p$data), 16)
  expect_equal(nrow(p$positions), 4)
  expect_identical(p$feature, "gene1")
  expect_null(p$block)
  expect_equal(nrow(p$dropped), 0)
})

test_that(".id carries the input names and exact values, independent of column order and case", {
  p1 <- prepare_data(make_db())
  d2 <- make_db(); names(d2) <- sub("input_Day", "INPUT_DAY", names(d2)); d2 <- d2[c(5, 4, 3, 2, 1, 6)]
  p2 <- prepare_data(d2)
  expect_setequal(p1$positions$.id, p2$positions$.id)
  expect_true("input_day=0|input_pos=100" %in% p1$positions$.id)
})

test_that(".id keeps full numeric precision", {
  d <- data.frame(Output = 1:2, Group = "A", Sample = "s", Input = c(0.1 + 0.2, 0.3))
  p <- prepare_data(d)
  expect_equal(nrow(p$positions), 2)
})

test_that("positions are sorted numerically and labelled with the user's names", {
  p <- prepare_data(make_db())
  expect_identical(p$positions$label,
                   c("input_Day=0, Input_pos=100", "input_Day=0, Input_pos=400",
                     "input_Day=30, Input_pos=100", "input_Day=30, Input_pos=400"))
  d <- data.frame(Output = 1:3, Group = "A", Sample = "s", Input = c(10, 2, 30))
  expect_identical(prepare_data(d)$positions$label, c("Input=2", "Input=10", "Input=30"))
})

test_that("shuffling the rows changes nothing", {
  set.seed(1)
  d <- make_db()
  p1 <- prepare_data(d)
  p2 <- prepare_data(d[sample(nrow(d)), ])
  expect_identical(p1$positions, p2$positions)
  key <- function(p) p$data[order(p$data$group, p$data$sample, p$data$.id), ]
  expect_equal(key(p1), key(p2), ignore_attr = TRUE)
})

test_that("group and sample are converted to character", {
  d <- data.frame(Output = 1:4, Group = c(1, 1, 2, 2), Sample = factor(c("a", "b", "a", "b")), Input = 1)
  p <- prepare_data(d)
  expect_type(p$data$group, "character")
  expect_type(p$data$sample, "character")
})

# ---- prepare_data(): univariate ---------------------------------------------

test_that("with no input column, prepare_data() warns and uses a single constant position", {
  d <- data.frame(Output = c(1, 2, 3, 4), Group = rep(c("A", "B"), each = 2), Sample = rep(c("p1", "p2"), 2))
  expect_warning(p <- prepare_data(d), "univariate")
  expect_identical(unique(p$data$.id), "constant")
  expect_identical(p$positions$label, "constant")
})

# ---- prepare_data(): Feature and Block ---------------------------------------

test_that("several Feature values are refused, naming the column", {
  d <- rbind(make_db(), transform(make_db(), Feature = "gene2"))
  expect_error(prepare_data(d), "'Feature' has several values")
})

test_that("several Block values are refused, a single one is returned", {
  d <- make_db(); d$Block <- "exon1"
  expect_identical(prepare_data(d)$block, "exon1")
  d2 <- rbind(d, transform(d, Block = "exon2"))
  expect_error(prepare_data(d2), "'Block' has several values")
})

test_that("a Feature column is not mistaken for an input", {
  d <- data.frame(Output = 1:2, Group = "A", Sample = "s", Feature = c("g1", "g1"), Input = 1:2)
  expect_equal(nrow(prepare_data(d)$positions), 2)
})

# ---- prepare_data(): errors --------------------------------------------------

test_that("Output = NA is an error that suggests removing the rows", {
  d <- make_db(); d$Output[1] <- NA
  expect_error(prepare_data(d), "Missing values.*Output")
})

test_that("non-numeric or infinite Output or input is an error", {
  d <- make_db(); d$Output[2] <- Inf
  expect_error(prepare_data(d), "numeric and finite")
  d <- make_db(); d$Input_pos <- as.character(d$Input_pos)
  expect_error(prepare_data(d), "Input_pos")
})

test_that("an input column given a wrong prefix leads to a duplicate-rows error", {
  d <- make_db(); names(d)[names(d) == "input_Day"] <- "day"
  expect_error(prepare_data(d), "Several rows for the same")
})

test_that("reused Sample labels within a group are caught as duplicates", {
  d <- make_db(); d$SAMPLE <- "p1"
  expect_error(prepare_data(d), "Several rows for the same")
})

test_that("the same Sample label in two different groups is allowed", {
  d <- make_db()
  expect_silent(prepare_data(d))
  expect_equal(nrow(prepare_data(d)$data), 16)
})

# ---- prepare_data(): incomplete replicates ---------------------------------

test_that("an incomplete replicate is an error by default", {
  expect_error(prepare_data(make_db()[-1, ]), "Incomplete replicates")
})

test_that("incomplete = 'drop' removes incomplete replicates and reports them", {
  d <- make_db()[-1, ]
  p <- prepare_data(d, incomplete = "drop")
  expect_equal(nrow(p$dropped), 1)
  expect_identical(p$dropped$n_expected, 4L)
  expect_identical(p$dropped$n_positions, 3L)
  expect_equal(nrow(p$data), 16 - 4)
  expect_equal(nrow(p$positions), 4)
})

test_that("incomplete = 'drop' errors when a group has no complete replicate left", {
  d <- make_db()
  # in group A, p1 lacks one position and p2 another: both are incomplete w.r.t. the group's 4 positions
  d <- d[!(d$group == "A" & d$SAMPLE == "p1" & d$Input_pos == 100 & d$input_Day == 0), ]
  d <- d[!(d$group == "A" & d$SAMPLE == "p2" & d$Input_pos == 400 & d$input_Day == 30), ]
  expect_error(prepare_data(d, incomplete = "drop"), "No complete replicate left")
})

test_that("positions may differ between groups at preparation time", {
  d <- make_db()
  d <- d[!(d$group == "B" & d$input_Day == 30), ]
  p <- prepare_data(d)
  expect_equal(nrow(p$positions), 4)
})

test_that("prepare_data() rejects non-data-frame input", {
  expect_error(prepare_data(list(a = 1)), "data frame")
})
