#' @importFrom tibble tibble
#' @importFrom rlang .data
NULL

## Colours and theme shared by every plot_*() function. The group colours are assigned
## in a fixed order and stay distinguishable with the common colour vision deficiencies
## up to six groups; there is no seventh colour on purpose.
.bo_palette <- c("#1d5c96", "#c4622d", "#2a8c6a", "#8a5aab", "#b08400", "#b0436e")
.bo_centre <- .bo_palette[1]   # within the credible interval / first group of a pair
.bo_tail   <- .bo_palette[2]   # outside the credible interval / second group of a pair
.bo_line   <- "grey35"         # neutral reference line
.bo_bar    <- "#4a5568"        # bars and histograms (no group identity)
.bo_alert  <- "#B2182B"        # threshold line, half-of-the-positions line
.bo_low    <- "#f7f7f5"        # light end of the distance / overlap scale
.bo_high   <- "#27384f"        # dark end: the groups differ

#' @noRd
bo_discrete_colours <- function(n) {
  if (n > length(.bo_palette)) {
    stop("Cannot plot ", n, " groups: at most ", length(.bo_palette),
         " can be told apart by colour. Keep fewer groups.", call. = FALSE)
  }
  .bo_palette[seq_len(n)]
}

#' @noRd
theme_bayesomics <- function() {
  ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "plain", size = 11, colour = "grey25"),
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "plain", colour = "grey25")
    )
}

#' @noRd
.same_number <- function(x, v) abs(x - v) <= 1e-9 * pmax(1, abs(v))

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

## The rows of `positions` matching `selection`: NULL (all of them), values of the single
## input, labels, or a named list of values per input or Block (all the names must match).
## An input can be named as in the data ("Input_time") or without its prefix ("time").
#' @noRd
select_positions <- function(posterior, selection = NULL, arg = "position") {
  pos <- posterior$positions
  if (is.null(selection)) return(pos)
  inputs <- position_inputs(pos)
  fields <- c(if ("block" %in% names(pos)) "block", inputs)
  if (!length(fields)) {
    stop("'", arg, "' was given but this posterior has no input or Block column.", call. = FALSE)
  }
  shown <- paste0(paste(utils::head(pos$label, 8), collapse = "; "), if (nrow(pos) > 8) "; ..." else "")
  matches <- function(field, values) {
    if (field == "block") return(pos$block %in% as.character(values))
    Reduce(`|`, lapply(values, function(v) .same_number(pos[[field]], v)), rep(FALSE, nrow(pos)))
  }

  if (is.character(selection) && is.null(names(selection))) {
    hit <- pos$label %in% selection
  } else if (is.numeric(selection) && is.null(names(selection))) {
    if (length(inputs) != 1) {
      stop("'", arg, "' is a number but there are ", length(inputs), " inputs: use a named list, ",
           "e.g. list(", fields[1], " = ...).", call. = FALSE)
    }
    hit <- matches(inputs, selection)
  } else {
    selection <- as.list(selection)
    if (is.null(names(selection)) || any(!nzchar(names(selection)))) {
      stop("'", arg, "' as a list must be named by input, e.g. list(", fields[1], " = 1).", call. = FALSE)
    }
    short <- sub("^input_", "", fields)
    asked <- tolower(names(selection))
    idx <- match(asked, fields)
    idx[is.na(idx)] <- match(asked[is.na(idx)], short)
    if (anyNA(idx)) {
      stop("Unknown input name(s) in '", arg, "': ", paste(names(selection)[is.na(idx)], collapse = ", "),
           ". Available: ", paste(fields, collapse = ", "), ".", call. = FALSE)
    }
    hit <- Reduce(`&`, lapply(seq_along(selection), function(k) matches(fields[idx[k]], selection[[k]])))
  }
  if (!any(hit)) {
    stop("No position matches '", arg, "'. Available positions: ", shown, ".", call. = FALSE)
  }
  pos[hit, , drop = FALSE]
}

## Exactly one position: the first one when `position` is NULL.
#' @noRd
one_position <- function(posterior, position = NULL) {
  pos <- select_positions(posterior, position)
  if (is.null(position)) return(pos[1, , drop = FALSE])
  if (nrow(pos) > 1) {
    stop("'position' matches ", nrow(pos), " positions (",
         paste(utils::head(pos$label, 8), collapse = "; "), "): give more inputs.", call. = FALSE)
  }
  pos
}

## Mean and variance of every group at one position; an error names the groups without it.
#' @noRd
marginals_at <- function(posterior, groups, position) {
  has <- vapply(groups, function(g) position$.id %in% names(posterior$groups[[g]]$muk), logical(1))
  if (!all(has)) {
    stop("No value at ", position$label, " for group(s): ", paste(groups[!has], collapse = ", "), ".",
         call. = FALSE)
  }
  data.frame(
    Group = groups,
    mean = vapply(groups, function(g) posterior$groups[[g]]$muk[[position$.id]], numeric(1)),
    var = vapply(groups, function(g) {
      diag(get_sigmak(posterior$groups[[g]], posterior$kernels))[[position$.id]]
    }, numeric(1)),
    row.names = NULL, stringsAsFactors = FALSE
  )
}
