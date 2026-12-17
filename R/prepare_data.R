# Data preparation for a single analysis (one Feature, one Block).
#
# Not wired into posterior_mean()/fit_kernel() yet (refactor step 1): these are
# internal building blocks. Column names are matched case-insensitively and
# stored in lower case internally; the user's own spelling is kept in
# `columns` for messages. Each distinct set of input values gets a hidden
# position identifier `.id` that the user never has to supply.

#' Locate the recognised columns of a data frame (case-insensitive)
#'
#' @param data A data frame.
#' @return A named character vector: names are the internal (lower-case) names
#'   (`output`, `group`, `sample`, optionally `feature` and `block`, then the
#'   input columns in natural alphabetical order), values the user's spelling.
#' @noRd
find_columns <- function(data) {
  nm  <- names(data)
  low <- tolower(nm)
  inputs <- grep("^input(_.*)?$", low, value = TRUE)
  known  <- low %in% c("output", "group", "sample", "feature", "block", inputs)
  twice  <- unique(low[known][duplicated(low[known])])
  if (length(twice)) {
    stop("Column names that differ only by case: ", paste(nm[low %in% twice], collapse = ", "),
         ". Column names are not case-sensitive, so each must be unique.", call. = FALSE)
  }
  missing_cols <- setdiff(c("output", "group", "sample"), low)
  if (length(missing_cols)) {
    canonical <- c(output = "Output", group = "Group", sample = "Sample")
    stop("The following columns are missing: ", paste(canonical[missing_cols], collapse = ", "),
         " (names are not case-sensitive).", call. = FALSE)
  }
  if ("input_id" %in% inputs) {
    stop("A column 'Input_ID' (former long format) is no longer supported: give one ",
         "column per input, named 'Input' or 'Input_<name>'.", call. = FALSE)
  }
  if ("input_" %in% inputs) {
    stop("Column 'Input_' has an empty input name: use 'Input' or 'Input_<name>'.", call. = FALSE)
  }
  if ("input" %in% inputs && length(inputs) > 1) {
    stop("Use either a single 'Input' column or only 'Input_<name>' columns, not both.", call. = FALSE)
  }
  want <- c("output", "group", "sample", intersect(c("feature", "block"), low), natural_sort(inputs))
  stats::setNames(nm[match(want, low)], want)
}

#' Validate and standardise the data of ONE analysis
#'
#' @param data A data frame with columns `Output`, `Group`, `Sample`, optionally
#'   `Input`/`Input_<name>`, `Feature`, `Block` (names not case-sensitive).
#' @param incomplete `"error"` (default) stops when a replicate lacks some of
#'   the positions of its group; `"drop"` removes those replicates and reports
#'   them in `dropped`.
#' @return A list: `data` (columns `group`, `sample`, `output`, `.id`),
#'   `positions` (one row per `.id`, input columns, human-readable `label`,
#'   numerically sorted), `columns` (internal -> user column names), `feature`
#'   and `block` (their single value, or `NULL`), `dropped` (data frame of
#'   removed replicates, possibly empty).
#' @noRd
prepare_data <- function(data, incomplete = c("error", "drop")) {
  incomplete <- match.arg(incomplete)
  if (!is.data.frame(data)) stop("'data' must be a data frame.", call. = FALSE)
  cols   <- find_columns(data)
  x      <- stats::setNames(as.data.frame(data)[unname(cols)], names(cols))
  inputs <- grep("^input", names(cols), value = TRUE)

  bad <- cols[vapply(x, anyNA, logical(1))]
  if (length(bad)) {
    stop("Missing values (NA) in: ", paste(bad, collapse = ", "),
         ". Remove those rows first, e.g. data[!is.na(data$Output), ].", call. = FALSE)
  }
  num <- c("output", inputs)
  bad <- cols[num][!vapply(x[num], function(v) is.numeric(v) && all(is.finite(v)), logical(1))]
  if (length(bad)) {
    stop("Column(s) must be numeric and finite: ", paste(bad, collapse = ", "), ".", call. = FALSE)
  }
  single <- function(v) {
    if (!v %in% names(x)) return(NULL)
    vals <- unique(as.character(x[[v]]))
    if (length(vals) > 1) {
      stop("Column '", cols[[v]], "' has several values (", paste(utils::head(vals, 5), collapse = ", "),
           if (length(vals) > 5) ", ..." else "",
           "): each analysis handles a single ", cols[[v]], ".", call. = FALSE)
    }
    vals
  }
  feature <- single("feature")
  block   <- single("block")
  for (v in c("group", "sample")) x[[v]] <- as.character(x[[v]])
  if (!all(nzchar(x$group))) {
    stop("Empty names in: ", cols[["group"]], ". Name those groups or remove the rows.", call. = FALSE)
  }

  if (!length(inputs)) {
    warning(univariate_message(), call. = FALSE)
  }
  x$.id <- if (!length(inputs)) {
    rep("constant", nrow(x))
  } else {
    do.call(paste, c(lapply(inputs, function(i) sprintf("%s=%.17g", i, x[[i]])), sep = "|"))
  }
  if (anyDuplicated(x[c("group", "sample", ".id")])) {
    stop("Several rows for the same (", paste(cols[c("group", "sample")], collapse = ", "),
         ", position): is an input column missing, or are Sample labels reused within a group?",
         call. = FALSE)
  }

  # A replicate is complete when it has every position of its group.
  n_expected <- tapply(x$.id, x$group, function(v) length(unique(v)))
  rep_key    <- paste(x$group, x$sample, sep = "\r")
  n_rep      <- table(rep_key)
  rep_group  <- sub("\r.*$", "", names(n_rep))
  incomplete_rep <- n_rep != n_expected[rep_group]
  dropped <- data.frame(
    group = rep_group[incomplete_rep],
    sample = sub("^.*?\r", "", names(n_rep)[incomplete_rep]),
    n_positions = as.integer(n_rep[incomplete_rep]),
    n_expected = as.integer(n_expected[rep_group[incomplete_rep]]),
    stringsAsFactors = FALSE
  )
  if (nrow(dropped)) {
    if (incomplete == "error") {
      shown <- utils::head(paste0(dropped$group, " / ", dropped$sample), 5)
      stop("Incomplete replicates (some positions missing): ", paste(shown, collapse = ", "),
           if (nrow(dropped) > 5) paste0(", ... (", nrow(dropped), " in total)") else "",
           ". Complete them or use incomplete = \"drop\" to remove them.", call. = FALSE)
    }
    x <- x[!rep_key %in% names(n_rep)[incomplete_rep], , drop = FALSE]
    emptied <- setdiff(names(n_expected), unique(x$group))
    if (length(emptied)) {
      stop("No complete replicate left in group(s): ", paste(emptied, collapse = ", "), ".", call. = FALSE)
    }
  }

  positions <- unique(x[c(".id", inputs)])
  if (length(inputs)) positions <- positions[do.call(order, unname(positions[inputs])), , drop = FALSE]
  positions$label <- if (!length(inputs)) {
    "constant"
  } else {
    do.call(paste, c(lapply(inputs, function(i) paste0(cols[[i]], "=", as.character(positions[[i]]))),
                     sep = ", "))
  }
  rownames(positions) <- NULL
  list(data = x[c("group", "sample", "output", ".id")], positions = positions, columns = cols,
       feature = feature, block = block, dropped = dropped)
}

#' @noRd
univariate_message <- function() {
  paste0("No input column ('Input' or 'Input_<name>') found: univariate mode, ",
         "each group is treated as a single position.")
}

## Natural sort: compares the final numeric suffix as a NUMBER rather than character by
## character -- plain sort() would place "Input_10" before "Input_2".
#' @noRd
natural_sort <- function(x) {
  suffix_num <- suppressWarnings(as.numeric(sub("^.*?([0-9]+)$", "\\1", x)))
  prefix <- sub("[0-9]+$", "", x)
  x[order(prefix, ifelse(is.na(suffix_num), Inf, suffix_num), x)]
}
