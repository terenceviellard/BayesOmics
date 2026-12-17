## ===========================================================================
## Before the model (the data), over all Features (the scores) and inside the
## model (the covariance).
## ===========================================================================

#' Plot the observations before any model
#'
#' The replicates and their mean. With one input, points and the mean of every group along it;
#' with two inputs, one map of dots per group, coloured by the mean of the replicates; without
#' input, the points and the mean of every group.
#'
#' @param data A data frame in the format given to \code{\link{posterior_mean}}.
#' @inheritParams plot_trajectory
#' @return A \code{ggplot}.
#' @export
#' @examples
#' plot_data(simu_db(nb_position = 8, nb_group = 2, nb_sample = 5))
plot_data <- function(data, feature = NULL, groups = NULL) {
  if (!is.data.frame(data)) stop("'data' must be a data frame.", call. = FALSE)
  cols <- find_columns(data)
  x <- stats::setNames(as.data.frame(data)[unname(cols)], names(cols))
  inputs <- grep("^input", names(cols), value = TRUE)
  if (length(inputs) > 2) stop("Plots handle one or two inputs, these data have ", length(inputs), ".", call. = FALSE)

  name <- NULL
  if ("feature" %in% names(x)) {
    features <- unique(as.character(x$feature))
    name <- if (is.null(feature)) features[1] else as.character(feature)
    if (!name %in% features) {
      stop("Feature '", name, "' not found; available: ", paste(utils::head(features, 8), collapse = ", "),
           if (length(features) > 8) ", ..." else "", ".", call. = FALSE)
    }
    x <- x[as.character(x$feature) == name, , drop = FALSE]
  } else if (!is.null(feature)) {
    stop("'feature' was given but 'data' has no Feature column.", call. = FALSE)
  }
  if (any(!is.finite(x$output))) {
    warning("Rows without a finite value are not drawn.", call. = FALSE)
    x <- x[is.finite(x$output), , drop = FALSE]
  }
  x$group <- as.character(x$group)
  present <- sort(unique(x$group))
  if (!is.null(groups)) {
    unknown <- setdiff(as.character(groups), present)
    if (length(unknown)) {
      stop("Unknown group(s) in 'groups': ", paste(unknown, collapse = ", "), ". Available: ",
           paste(present, collapse = ", "), ".", call. = FALSE)
    }
    present <- present[present %in% as.character(groups)]
  }
  title <- feature_title(name)
  keys <- c("group", if ("block" %in% names(x)) "block", inputs)
  all_groups <- sort(unique(x$group))
  x <- x[x$group %in% present, , drop = FALSE]
  means <- stats::aggregate(x["output"], x[keys], mean)

  if (length(inputs) == 2) {
    inputs <- inputs[order(-vapply(means[inputs], function(v) length(unique(v)), integer(1)))]
    grid <- is_grid(means[[inputs[1]]], means[[inputs[2]]])
    means$.x <- if (grid) factor(means[[inputs[1]]]) else means[[inputs[1]]]
    means$.y <- if (grid) factor(means[[inputs[2]]]) else means[[inputs[2]]]
    p <- ggplot2::ggplot(means, ggplot2::aes(.data$.x, .data$.y, colour = .data$output)) +
      ggplot2::geom_point(size = if (nrow(means) <= 200) 4 else 2) +
      ggplot2::scale_colour_viridis_c(option = "mako", name = "Mean output")
    if (grid) p <- p + ggplot2::scale_x_discrete(breaks = thin_breaks) + ggplot2::scale_y_discrete(breaks = thin_breaks)
    p <- p + if ("block" %in% names(means)) {
      ggplot2::facet_grid(group ~ block, scales = "free", space = "free",
                          labeller = ggplot2::labeller(.default = wrap_name))
    } else {
      ggplot2::facet_wrap(~ group, labeller = ggplot2::labeller(.default = wrap_name))
    }
    return(p + theme_bayesomics() +
             ggplot2::labs(x = cols[[inputs[1]]], y = cols[[inputs[2]]], title = title))
  }

  colours <- plot_groups(list(posterior = list(groups = stats::setNames(present, present)),
                              all_groups = all_groups))
  colour_scale <- ggplot2::scale_colour_manual(values = colours, labels = wrap_name, name = "Group")
  if (!length(inputs)) {
    facet <- if ("block" %in% names(x)) ggplot2::facet_wrap(~ block)
    return(ggplot2::ggplot(x, ggplot2::aes(.data$group, .data$output, colour = .data$group)) +
             ggplot2::geom_point(alpha = 0.45, size = 1.5) +
             ggplot2::geom_point(data = means, shape = 95, size = 12) +
             facet + ggplot2::scale_x_discrete(labels = wrap_name) + colour_scale + theme_bayesomics() +
             ggplot2::labs(x = NULL, y = cols[["output"]], title = title))
  }

  input <- inputs[1]
  means$series <- if ("block" %in% names(means)) paste(means$group, means$block, sep = "\r") else means$group
  ggplot2::ggplot(x, ggplot2::aes(.data[[input]], .data$output, colour = .data$group)) +
    ggplot2::geom_point(alpha = 0.45, size = point_size(length(unique(x[[input]])))) +
    ggplot2::geom_line(ggplot2::aes(group = .data$series), data = means, linewidth = 0.8) +
    colour_scale + theme_bayesomics() +
    ggplot2::labs(x = cols[[input]], y = cols[["output"]], title = title)
}

#' Plot the distribution of the group differences over all Features
#'
#' One score per Feature and pair of groups (\code{\link{group_diff}}), as a histogram.
#'
#' @inheritParams plot_univariate_comparison
#' @param posterior The result of \code{\link{posterior_mean}} on data with a \code{Feature} column.
#' @param metric A \code{distance_metric}. Default: the normalised 2-Wasserstein distance.
#' @param threshold Optional. Draws a line and gives the number of Features above it.
#' @return A \code{ggplot}; its \code{data} holds the score of every Feature.
#' @export
#' @examples
#' data <- simu_db(nb_feature = 30, nb_position = 4, nb_group = 2, nb_sample = 5)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
#' plot_scores(posterior_mean(data, kern), threshold = 1)
plot_scores <- function(posterior, pairs = NULL, metric = NULL, threshold = NULL) {
  if (!inherits(posterior, "bayesomics_posterior_set")) {
    stop("plot_scores() summarises many Features: give the result of posterior_mean() on data ",
         "with a Feature column.", call. = FALSE)
  }
  if (!is.null(threshold) && !(is.numeric(threshold) && length(threshold) == 1 && is.finite(threshold))) {
    stop("'threshold' must be one number.", call. = FALSE)
  }
  groups <- sort(unique(unlist(lapply(names(posterior), function(f) names(posterior[[f]]$groups)))))
  pairs <- comparison_pairs(groups, pairs)
  if (is.null(metric)) metric <- normalised_metric(wasserstein_metric(), power = 0.5)
  distances <- group_diff(posterior, metric = metric)
  tab <- do.call(rbind, lapply(pairs, function(p) {
    value <- vapply(names(distances), function(f) {
      m <- distances[[f]]
      if (all(p %in% rownames(m))) m[p[1], p[2]] else NA_real_
    }, numeric(1))
    data.frame(Feature = names(distances), pair = paste(p, collapse = " / "), score = unname(value))
  }))
  tab <- tab[is.finite(tab$score), , drop = FALSE]
  if (!nrow(tab)) stop("No Feature has both groups of a pair.", call. = FALSE)
  tab$pair <- factor(tab$pair, levels = unique(tab$pair))

  p <- ggplot2::ggplot(tab, ggplot2::aes(.data$score)) +
    ggplot2::geom_histogram(bins = 35, fill = .bo_bar, colour = "white") +
    theme_bayesomics() +
    ggplot2::labs(x = "Score", y = "Number of Features",
                  title = paste(length(unique(tab$Feature)), "Features"))
  if (!is.null(threshold)) {
    above <- tapply(tab$score > threshold, tab$pair, sum)
    p <- p + ggplot2::geom_vline(xintercept = threshold, colour = .bo_alert, linetype = 2) +
      ggplot2::labs(subtitle = paste0(if (length(above) > 1) paste0(names(above), ": "), above,
                                      " above ", signif(threshold, 3), collapse = "  |  "))
  }
  if (length(pairs) > 1) {
    p <- p + ggplot2::facet_wrap(~ pair, labeller = ggplot2::labeller(.default = wrap_name))
  }
  p
}

## The kernel matrix of a posterior without its noise terms, over `positions`.
#' @noRd
signal_covariance <- function(kernel, positions) {
  signal <- tryCatch(keRnel::drop_terms(kernel, "white_noise_kernel"), error = function(e) {
    stop("This kernel is noise only: every position is independent, there is no covariance to show.",
         call. = FALSE)
  })
  X <- position_matrix(positions[names(positions) != "block"])
  matrix(keRnel::evaluate(signal, X, X), nrow(positions))
}

#' Plot the covariance between positions given by the kernel
#'
#' The kernel matrix \eqn{\Sigma} of a posterior, without its white noise terms, as a
#' covariance (never a correlation). Positions are ordered by Block and by input, with a line
#' between Blocks and, with two inputs, between the values of the second one.
#'
#' @inheritParams plot_trajectory
#' @return A \code{ggplot}; one panel per group when each group has its own kernel.
#' @export
#' @examples
#' data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 10) +
#'   keRnel::white_noise_kernel(noise = 1)
#' plot_covariance(posterior_mean(data, kern))
plot_covariance <- function(posterior, feature = NULL) {
  input <- plot_input(posterior, feature)
  one <- input$posterior
  pos <- one$positions
  inputs <- position_inputs(pos)
  ## Fast input within the slow one: the one with the most values is the fast one.
  inputs <- inputs[order(-vapply(pos[inputs], function(v) length(unique(v)), integer(1)))]
  sorting <- c(if ("block" %in% names(pos)) "block", rev(inputs))
  if (length(sorting)) pos <- pos[do.call(order, unname(pos[sorting])), , drop = FALSE]
  n <- nrow(pos)

  kernel <- one$kernel
  blocks <- if (inherits(kernel, "bayesomics_block_kernels")) unique(pos$block)
  matrix_of <- function(group) {
    pick <- function(k) if (inherits(k, "kernel")) k else k[[group]]
    if (is.null(blocks)) return(signal_covariance(pick(kernel), pos))
    m <- matrix(0, n, n)
    for (b in blocks) {
      here <- which(pos$block == b)
      m[here, here] <- signal_covariance(pick(kernel[[b]]), pos[here, , drop = FALSE])
    }
    m
  }
  per_group <- if (is.null(blocks)) !inherits(kernel, "kernel") else !inherits(kernel[[1]], "kernel")
  groups <- if (per_group) sort(names(one$groups)) else "all"
  tab <- do.call(rbind, lapply(groups, function(g) {
    data.frame(i = rep(seq_len(n), n), j = rep(seq_len(n), each = n), value = as.vector(matrix_of(g)), Group = g)
  }))

  shown <- thin_breaks(seq_len(n), 14)
  labels <- if (length(inputs)) as.character(signif(pos[[inputs[1]]], 3)) else if ("block" %in% names(pos)) pos$block else pos$label
  axis <- if (length(inputs)) one$columns[[inputs[1]]]
  if (length(inputs) == 2) axis <- paste0(axis, ", by ", one$columns[[inputs[2]]])
  ## A line between the values of the second input only makes sense on a grid.
  gridded <- length(inputs) == 2 && is_grid(pos[[inputs[1]]], pos[[inputs[2]]])
  separators <- c(if ("block" %in% names(pos)) "block", if (gridded) inputs[2])
  cuts <- if (length(separators)) {
    key <- do.call(paste, c(unname(pos[separators]), sep = "\r"))
    which(key[-1] != key[-n]) + 0.5
  }

  p <- ggplot2::ggplot(tab, ggplot2::aes(.data$i, .data$j)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$value)) +
    ggplot2::scale_fill_viridis_c(name = "Covariance") +
    ggplot2::scale_x_continuous(breaks = shown, labels = labels[shown], expand = c(0, 0)) +
    ggplot2::scale_y_reverse(breaks = shown, labels = labels[shown], expand = c(0, 0)) +
    ggplot2::coord_equal() + theme_bayesomics() + ggplot2::theme(panel.grid = ggplot2::element_blank()) +
    ggplot2::labs(x = axis, y = axis, title = feature_title(input$feature))
  if (length(cuts)) {
    p <- p + ggplot2::geom_vline(xintercept = cuts, colour = "white", linewidth = 0.6) +
      ggplot2::geom_hline(yintercept = cuts, colour = "white", linewidth = 0.6)
  }
  ## Values are written only while the cells stay large enough to hold them.
  if (n * length(groups) <= 16) {
    middle <- mean(range(tab$value))
    tab$text <- ifelse(tab$value < middle, "white", "black")
    p <- p + ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f", .data$value), colour = .data$text),
                                data = tab, size = 2.6) + ggplot2::scale_colour_identity()
  }
  if (per_group) p <- p + ggplot2::facet_wrap(~ Group, labeller = ggplot2::labeller(.default = wrap_name))
  p
}
