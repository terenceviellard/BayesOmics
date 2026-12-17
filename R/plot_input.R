## ===========================================================================
## Reading the result of posterior_mean() for a plot.
## ===========================================================================

## One posterior out of a result of posterior_mean(). With several Features and no `feature`,
## the first one is taken. Returns the posterior, its Feature name (NULL without a Feature
## column, to be shown in the title) and the groups of the WHOLE result, so that a group
## keeps its colour from one Feature to the next.
#' @noRd
plot_input <- function(posterior, feature = NULL) {
  if (inherits(posterior, "bayesomics_posterior_set")) {
    features <- names(posterior)
    if (!length(features)) {
      stop("Every Feature failed in posterior_mean(): see the log (posterior$log).", call. = FALSE)
    }
    name <- if (is.null(feature)) features[1] else as.character(feature)
    if (length(name) != 1 || !name %in% features) {
      stop("Feature '", paste(name, collapse = ", "), "' not found in the posterior (see posterior$log ",
           "if it failed); available: ", paste(utils::head(features, 8), collapse = ", "),
           if (length(features) > 8) ", ..." else "", ".", call. = FALSE)
    }
    all_groups <- unique(unlist(lapply(features, function(f) names(posterior[[f]]$groups))))
    one <- posterior[[name]]
  } else if (inherits(posterior, "bayesomics_posterior")) {
    if (!is.null(feature) && !identical(as.character(feature), as.character(posterior$feature))) {
      stop("'feature' was given but this posterior is not indexed by Feature.", call. = FALSE)
    }
    name <- posterior$feature
    all_groups <- names(posterior$groups)
    one <- posterior
  } else {
    stop("'posterior' must be the result of posterior_mean().", call. = FALSE)
  }
  n_input <- length(position_inputs(one$positions))
  if (n_input > 2) {
    stop("Plots handle one or two inputs, this posterior has ", n_input, ".", call. = FALSE)
  }
  list(posterior = one, feature = name, all_groups = sort(all_groups))
}

## The groups to draw and their colours. `groups` selects, it does not reorder. A group keeps
## its colour under a selection as long as the whole result fits in the palette.
#' @noRd
plot_groups <- function(input, groups = NULL) {
  present <- sort(names(input$posterior$groups))
  if (!is.null(groups)) {
    groups <- as.character(groups)
    unknown <- setdiff(groups, present)
    if (length(unknown)) {
      stop("Unknown group(s) in 'groups': ", paste(unknown, collapse = ", "), ". Available: ",
           paste(present, collapse = ", "), ".", call. = FALSE)
    }
    present <- present[present %in% groups]
  }
  if (length(present) > length(.bo_palette)) {
    stop("Cannot plot ", length(present), " groups: at most ", length(.bo_palette),
         " can be told apart by colour. Choose some with groups = c(...) among: ",
         paste(present, collapse = ", "), ".", call. = FALSE)
  }
  reference <- if (length(input$all_groups) <= length(.bo_palette)) input$all_groups else present
  stats::setNames(.bo_palette[match(present, reference)], present)
}
