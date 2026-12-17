## ===========================================================================
## Comparisons between groups: distance matrix, densities at a position, and the
## number of positions where a group is above another.
## ===========================================================================

#' Plot the distance between every pair of groups
#'
#' A full group by group matrix, darker where the groups differ more. Over all positions the
#' value is a distance (\code{\link{group_diff}}); at one \code{position} it is the overlapping
#' coefficient of the two posterior distributions (1 = identical), shaded the same way round.
#'
#' @inheritParams plot_trajectory
#' @param groups The groups to compare. By default all of them.
#' @param metric A \code{distance_metric}, over all positions. Default: the normalised
#'   2-Wasserstein distance, \code{normalised_metric(wasserstein_metric(), power = 0.5)}.
#' @param position One position: the value of the single input, a label, or a named list such as
#'   \code{list(time = 8, dose = 1)}. By default all positions are used.
#' @param threshold Optional. Outlines the pairs beyond it: a distance above \code{threshold},
#'   or, with \code{position}, an overlap below it.
#' @return A \code{ggplot}.
#' @export
#' @examples
#' data <- simu_db(nb_position = 8, nb_group = 4, nb_sample = 5, diff_group = 2)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
#' posterior <- posterior_mean(data, kern)
#' plot_group_diff(posterior)
#' plot_group_diff(posterior, position = posterior[[1]]$positions$label[1])
plot_group_diff <- function(posterior, feature = NULL, groups = NULL, metric = NULL,
                            position = NULL, threshold = NULL) {
  input <- plot_input(posterior, feature)
  one <- input$posterior
  present <- sort(names(one$groups))
  if (!is.null(groups)) {
    unknown <- setdiff(as.character(groups), present)
    if (length(unknown)) {
      stop("Unknown group(s) in 'groups': ", paste(unknown, collapse = ", "), ". Available: ",
           paste(present, collapse = ", "), ".", call. = FALSE)
    }
    present <- present[present %in% as.character(groups)]
  }
  if (length(present) < 2) stop("A comparison needs at least two groups.", call. = FALSE)

  if (is.null(position)) {
    if (is.null(metric)) metric <- normalised_metric(wasserstein_metric(), power = 0.5)
    one$groups <- one$groups[present]
    values <- unclass(group_diff(one, metric = metric))[present, present]
    legend <- "Distance"
    subtitle <- "All positions"
  } else {
    if (!is.null(metric)) {
      stop("'metric' is used over all positions: at one 'position' the overlap is shown.", call. = FALSE)
    }
    at <- one_position(one, position)
    m <- marginals_at(one, present, at)
    ovl <- ovl_metric()
    values <- outer(seq_along(present), seq_along(present), Vectorize(function(i, j) {
      if (i == j) return(1)
      as.numeric(evaluate_metric(ovl, m$mean[i], m$mean[j], matrix(m$var[i]), matrix(m$var[j])))
    }))
    legend <- "OVL"
    subtitle <- if (at$label == "constant") NULL else at$label
  }

  tab <- expand.grid(row = present, column = present, stringsAsFactors = FALSE)
  tab$value <- as.vector(values)
  tab$row <- factor(tab$row, levels = rev(present))
  tab$column <- factor(tab$column, levels = present)
  ## How different the two groups look, from 0 (light) to 1 (dark).
  largest <- max(c(tab$value, 0), na.rm = TRUE)
  dark <- if (is.null(position)) tab$value / (if (largest > 0) largest else 1) else 1 - tab$value
  tab$text <- ifelse(!is.na(dark) & dark > 0.5, "white", "black")

  scale <- if (is.null(position)) {
    ggplot2::scale_fill_gradient(low = .bo_low, high = .bo_high, limits = c(0, NA), name = legend)
  } else {
    ggplot2::scale_fill_gradient(low = .bo_high, high = .bo_low, limits = c(0, 1), name = legend)
  }
  p <- ggplot2::ggplot(tab, ggplot2::aes(.data$column, .data$row)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$value), colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", .data$value), colour = .data$text), size = 3) +
    ggplot2::scale_colour_identity() + scale +
    ggplot2::scale_x_discrete(labels = wrap_name) + ggplot2::scale_y_discrete(labels = wrap_name) +
    ggplot2::coord_equal() + theme_bayesomics() + ggplot2::theme(panel.grid = ggplot2::element_blank()) +
    ggplot2::labs(x = NULL, y = NULL, title = feature_title(input$feature), subtitle = subtitle)
  if (!is.null(threshold)) {
    beyond <- if (is.null(position)) tab$value > threshold else tab$value < threshold
    beyond <- tab[which(beyond & as.character(tab$row) != as.character(tab$column)), , drop = FALSE]
    if (nrow(beyond)) {
      p <- p + ggplot2::geom_tile(data = beyond, fill = NA, colour = .bo_alert, linewidth = 0.8)
    }
  }
  p
}

#' Plot the posterior distributions of the groups at one position
#'
#' The densities of the posterior mean of every group on the same panel. With two groups the
#' overlapping coefficient is given in the subtitle.
#'
#' @inheritParams plot_group_diff
#' @param position One position, see \code{\link{plot_group_diff}}. By default the first one.
#' @return A \code{ggplot}.
#' @export
#' @examples
#' data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
#' plot_posterior_overlap(posterior_mean(data, kern))
plot_posterior_overlap <- function(posterior, position = NULL, feature = NULL, groups = NULL) {
  input <- plot_input(posterior, feature)
  colours <- plot_groups(input, groups)
  at <- one_position(input$posterior, position)
  m <- marginals_at(input$posterior, names(colours), at)
  sd <- sqrt(m$var)
  x <- seq(min(m$mean - 4 * sd), max(m$mean + 4 * sd), length.out = 512)
  tab <- do.call(rbind, lapply(seq_len(nrow(m)), function(i) {
    data.frame(x = x, density = stats::dnorm(x, m$mean[i], sd[i]), Group = m$Group[i])
  }))
  subtitle <- c(if (at$label != "constant") at$label, if (nrow(m) == 2) {
    sprintf("OVL = %.2f", as.numeric(evaluate_metric(ovl_metric(), m$mean[1], m$mean[2],
                                                     matrix(m$var[1]), matrix(m$var[2]))))
  })
  ggplot2::ggplot(tab, ggplot2::aes(.data$x, .data$density, colour = .data$Group, fill = .data$Group)) +
    ggplot2::geom_area(alpha = 0.2, position = "identity") +
    ggplot2::scale_colour_manual(values = colours, labels = wrap_name, name = "Group") +
    ggplot2::scale_fill_manual(values = colours, labels = wrap_name, name = "Group") +
    theme_bayesomics() +
    ggplot2::labs(x = "Output", y = "Density", title = feature_title(input$feature),
                  subtitle = if (length(subtitle)) paste(subtitle, collapse = "  |  "))
}

#' Plot the number of positions where a group is above another
#'
#' The multivariate view of a comparison: the distribution of the number of positions at which
#' the second group of a pair is above the first, over joint draws from the two posteriors, so
#' that the correlation between positions is kept. The red line marks half of the positions.
#'
#' @details The distribution is estimated from \code{n} draws: use \code{set.seed()} to
#'   reproduce it. \code{\link{compute_multi_diff}} gives the same numbers as a table, counting
#'   the positions where the \emph{first} group is above.
#' @inheritParams plot_univariate_comparison
#' @param positions Optional: the positions to count over, e.g. \code{list(age = 12)} or
#'   \code{list(time = c(8, 12))}. By default all of them.
#' @param n Number of draws. Default 10000.
#' @return A \code{ggplot}; its \code{data} holds the probability of every count.
#' @export
#' @examples
#' data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5, diff_group = 3)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
#' plot_multi_diff(posterior_mean(data, kern), n = 2000)
plot_multi_diff <- function(posterior, pairs = NULL, feature = NULL, positions = NULL, n = 10000) {
  input <- plot_input(posterior, feature)
  one <- input$posterior
  pairs <- comparison_pairs(sort(names(one$groups)), pairs)
  selected <- select_positions(one, positions, arg = "positions")$.id

  tab <- do.call(rbind, lapply(pairs, function(p) {
    e1 <- one$groups[[p[1]]]
    e2 <- one$groups[[p[2]]]
    ids1 <- intersect(selected, names(e1$muk))
    ids2 <- intersect(selected, names(e2$muk))
    alone <- c(setdiff(ids1, ids2), setdiff(ids2, ids1))
    if (length(alone) || !length(ids1)) {
      labels <- one$positions$label[match(if (length(alone)) alone else selected, one$positions$.id)]
      stop("Groups '", p[1], "' and '", p[2], "' do not share the same positions: ",
           paste(utils::head(labels, 5), collapse = "; "), ".", call. = FALSE)
    }
    draw <- function(e) mvtnorm::rmvnorm(n, e$muk[ids1], get_sigmak(e, one$kernels)[ids1, ids1, drop = FALSE])
    first <- draw(e1)
    count <- rowSums(draw(e2) > first)
    k <- length(ids1)
    data.frame(pair = paste(p[2], "above", p[1]), count = 0:k, proba = tabulate(count + 1, nbins = k + 1) / n,
               half = k / 2)
  }))
  tab$pair <- factor(tab$pair, levels = unique(tab$pair))

  p <- ggplot2::ggplot(tab, ggplot2::aes(.data$count, .data$proba)) +
    ggplot2::geom_col(fill = .bo_bar) +
    ggplot2::geom_vline(ggplot2::aes(xintercept = .data$half), data = unique(tab[c("pair", "half")]),
                        colour = .bo_alert, linewidth = 0.8) +
    theme_bayesomics() +
    ggplot2::labs(x = "Number of positions above", y = "Probability", title = feature_title(input$feature))
  if (length(pairs) > 1) {
    p + ggplot2::facet_wrap(~ pair, labeller = ggplot2::labeller(.default = wrap_name))
  } else {
    p + ggplot2::labs(subtitle = levels(tab$pair))
  }
}
