## Posterior mean, standard deviation and inputs of every position of the chosen groups.
#' @noRd
trajectory_table <- function(posterior, groups) {
  do.call(rbind, lapply(groups, function(g) {
    entry <- posterior$groups[[g]]
    ids <- names(entry$muk)
    pos <- posterior$positions[match(ids, posterior$positions$.id), , drop = FALSE]
    data.frame(pos[setdiff(names(pos), "label")], Group = g, value = unname(entry$muk),
               sd = sqrt(diag(get_sigmak(entry, posterior$kernels))),
               check.names = FALSE, row.names = NULL)
  }))
}

## The observations of `data` for this Feature and these groups, with lower-case names.
#' @noRd
trajectory_observations <- function(data, input, groups, inputs) {
  if (!is.data.frame(data)) stop("'data' must be a data frame.", call. = FALSE)
  names(data) <- tolower(names(data))
  missing <- setdiff(c("output", "group", inputs), names(data))
  if (length(missing)) {
    stop("'data' lacks the column(s): ", paste(missing, collapse = ", "), ".", call. = FALSE)
  }
  if (!is.null(input$feature) && "feature" %in% names(data)) {
    data <- data[as.character(data$feature) == input$feature, , drop = FALSE]
  }
  data$Group <- as.character(data$group)
  data[data$Group %in% groups, , drop = FALSE]
}

#' Plot the posterior mean of every group
#'
#' With one input, one line per group along the input; with two inputs, one map per group on a
#' shared colour scale; without input, one point and its 95\% interval per group. Positions of
#' different Blocks are never joined.
#'
#' @param posterior The result of \code{\link{posterior_mean}}.
#' @param feature The Feature to plot. By default the first one (its name is in the title).
#' @param groups The groups to plot (at most 6). By default all of them.
#' @param bands Add the pointwise 95\% credible band (one input only).
#' @param draws Number of posterior trajectories to add (one input only). Default 0.
#' @param data Optionally the observations, in the format given to \code{posterior_mean()},
#'   to overlay them (not on maps).
#' @return A \code{ggplot}.
#' @export
#' @examples
#' data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
#' posterior <- posterior_mean(data, kern)
#' plot_trajectory(posterior, bands = TRUE, data = data)
plot_trajectory <- function(posterior, feature = NULL, groups = NULL, bands = FALSE, draws = 0,
                            data = NULL) {
  input <- plot_input(posterior, feature)
  one <- input$posterior
  colours <- plot_groups(input, groups)
  inputs <- position_inputs(one$positions)
  tab <- trajectory_table(one, names(colours))
  tab$lower <- tab$value - stats::qnorm(0.975) * tab$sd
  tab$upper <- tab$value + stats::qnorm(0.975) * tab$sd
  obs <- if (!is.null(data)) trajectory_observations(data, input, names(colours), inputs)
  title <- feature_title(input$feature)

  if (length(inputs) == 2) {
    if (bands || draws > 0 || !is.null(data)) {
      stop("'bands', 'draws' and 'data' are only drawn with one input, not on maps.", call. = FALSE)
    }
    return(input_map(tab, inputs, one$columns, "Group") +
             ggplot2::scale_fill_viridis_c(option = "mako", name = "Posterior mean") +
             ggplot2::ggtitle(title))
  }

  colour_scale <- ggplot2::scale_colour_manual(values = colours, labels = wrap_name, name = "Group")
  fill_scale <- ggplot2::scale_fill_manual(values = colours, labels = wrap_name, name = "Group")

  if (!length(inputs)) {
    if (draws > 0) stop("'draws' needs an input column.", call. = FALSE)
    tab$x <- if ("block" %in% names(tab)) tab$block else tab$Group
    dodge <- ggplot2::position_dodge(width = if ("block" %in% names(tab)) 0.6 else 0)
    p <- ggplot2::ggplot(tab, ggplot2::aes(.data$x, .data$value, colour = .data$Group))
    if (!is.null(obs)) {
      obs$x <- if ("block" %in% names(tab)) as.character(obs$block) else obs$Group
      p <- p + ggplot2::geom_point(ggplot2::aes(y = .data$output), data = obs, alpha = 0.35,
                                   position = dodge)
    }
    return(p + ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                                      width = 0.15, position = dodge) +
             ggplot2::geom_point(size = 2.5, position = dodge) +
             ggplot2::scale_x_discrete(labels = wrap_name) + colour_scale + theme_bayesomics() +
             ggplot2::labs(x = NULL, y = "Posterior mean", title = title))
  }

  x <- inputs[1]
  tab$series <- if ("block" %in% names(tab)) paste(tab$Group, tab$block, sep = "\r") else tab$Group
  p <- ggplot2::ggplot(tab, ggplot2::aes(.data[[x]], .data$value, colour = .data$Group,
                                         group = .data$series))
  if (bands) {
    p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper,
                                               fill = .data$Group), alpha = 0.18, colour = NA) + fill_scale
  }
  if (draws > 0) {
    paths <- do.call(rbind, lapply(names(colours), function(g) {
      entry <- one$groups[[g]]
      sample <- mvtnorm::rmvnorm(draws, entry$muk, get_sigmak(entry, one$kernels))
      rows <- tab[tab$Group == g, ]
      do.call(rbind, lapply(seq_len(draws), function(i) {
        rows$value <- sample[i, ]
        rows$series <- paste(rows$series, i, sep = "\r")
        rows
      }))
    }))
    p <- p + ggplot2::geom_line(data = paths, alpha = 0.25, linewidth = 0.3)
  }
  if (!is.null(obs)) {
    p <- p + ggplot2::geom_point(ggplot2::aes(.data[[x]], .data$output, colour = .data$Group),
                                 data = obs, inherit.aes = FALSE, alpha = 0.35, size = 1)
  }
  p + ggplot2::geom_line(linewidth = 1) +
    ggplot2::geom_point(size = point_size(length(unique(tab[[x]])))) +
    colour_scale + theme_bayesomics() +
    ggplot2::labs(x = one$columns[[x]], y = "Posterior mean", title = title)
}
