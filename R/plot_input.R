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

## Title shown on the plot: the Feature, when the posterior has one.
#' @noRd
feature_title <- function(name) if (is.null(name)) NULL else paste("Feature", name)

## Long names are cut after `_` or spaces so that legends and panel titles stay narrow.
#' @noRd
wrap_name <- function(x, width = 15) {
  vapply(as.character(x), function(s) {
    pieces <- regmatches(s, gregexpr("[^_ ]*[_ ]?", s))[[1]]
    lines <- ""
    for (p in pieces[nzchar(pieces)]) {
      last <- length(lines)
      if (nzchar(lines[last]) && nchar(lines[last]) + nchar(p) > width) lines <- c(lines, p)
      else lines[last] <- paste0(lines[last], p)
    }
    paste(trimws(lines), collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
}

## Points get smaller when there are many positions.
#' @noRd
point_size <- function(n) if (n <= 30) 2 else if (n <= 100) 1.2 else 0.6

## Every value on a discrete axis, or about a dozen of them when there are many.
#' @noRd
thin_breaks <- function(levels, most = 15) levels[seq(1, length(levels), by = ceiling(length(levels) / most))]

## Tiles need positions that (nearly) fill the grid of the observed input values.
#' @noRd
is_grid <- function(x, y) nrow(unique(data.frame(x, y))) >= 0.5 * length(unique(x)) * length(unique(y))

## Map of one value over two inputs: tiles on a grid, points otherwise. Blocks become
## separate panels, so the gap between them is visible.
#' @noRd
input_map <- function(table, inputs, columns, panel) {
  ## The input with the most values goes on the x axis.
  inputs <- inputs[order(-vapply(table[inputs], function(v) length(unique(v)), integer(1)))]
  x <- inputs[1]; y <- inputs[2]
  p <- ggplot2::ggplot(table)
  if (is_grid(table[[x]], table[[y]])) {
    table$.x <- factor(table[[x]]); table$.y <- factor(table[[y]])
    p <- ggplot2::ggplot(table, ggplot2::aes(.data$.x, .data$.y)) +
      ggplot2::geom_tile(ggplot2::aes(fill = .data$value)) +
      ggplot2::scale_x_discrete(breaks = thin_breaks) +
      ggplot2::scale_y_discrete(breaks = thin_breaks)
  } else {
    p <- ggplot2::ggplot(table, ggplot2::aes(.data[[x]], .data[[y]])) +
      ggplot2::geom_point(ggplot2::aes(fill = .data$value), shape = 21, colour = "grey60", size = 3)
  }
  layout <- if ("block" %in% names(table)) {
    ggplot2::facet_grid(stats::reformulate("block", panel), scales = "free", space = "free",
                        labeller = ggplot2::labeller(.default = wrap_name))
  } else {
    ggplot2::facet_wrap(stats::reformulate(panel), labeller = ggplot2::labeller(.default = wrap_name))
  }
  p + layout + theme_bayesomics() + ggplot2::theme(panel.grid = ggplot2::element_blank()) +
    ggplot2::labs(x = columns[[x]], y = columns[[y]])
}
