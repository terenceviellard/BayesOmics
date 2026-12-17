## Comparison of two groups at every position, from the two marginal posteriors.
#' @noRd
compare_positions <- function(posterior, pair, measure) {
  e1 <- posterior$groups[[pair[1]]]
  e2 <- posterior$groups[[pair[2]]]
  ids <- names(e1$muk)
  alone <- c(setdiff(ids, names(e2$muk)), setdiff(names(e2$muk), ids))
  if (length(alone)) {
    labels <- posterior$positions$label[match(alone, posterior$positions$.id)]
    stop("Groups '", pair[1], "' and '", pair[2], "' do not share the same positions: ",
         paste(utils::head(labels, 5), collapse = "; "), ".", call. = FALSE)
  }
  m1 <- e1$muk
  m2 <- e2$muk[ids]
  v1 <- diag(get_sigmak(e1, posterior$kernels))[ids]
  v2 <- diag(get_sigmak(e2, posterior$kernels))[ids]
  value <- if (measure == "probability") {
    stats::pnorm((m2 - m1) / sqrt(v1 + v2))
  } else {
    metric <- ovl_metric()
    vapply(seq_along(ids), function(i) {
      as.numeric(evaluate_metric(metric, m1[i], m2[i], matrix(v1[i]), matrix(v2[i])))
    }, numeric(1))
  }
  pos <- posterior$positions[match(ids, posterior$positions$.id), , drop = FALSE]
  data.frame(pos[setdiff(names(pos), "label")], pair = paste(pair, collapse = " / "),
             value = unname(value), check.names = FALSE, row.names = NULL)
}

## The pairs to compare: the two groups when there are two, `pairs` otherwise.
#' @noRd
comparison_pairs <- function(groups, pairs) {
  example <- paste0("pairs = list(c(\"", groups[1], "\", \"", groups[min(2, length(groups))], "\"))")
  if (is.null(pairs)) {
    if (length(groups) == 2) return(list(groups))
    if (length(groups) < 2) stop("A comparison needs at least two groups.", call. = FALSE)
    stop("With ", length(groups), " groups, say which pairs to compare, e.g. ", example,
         ". Groups: ", paste(groups, collapse = ", "), ".", call. = FALSE)
  }
  if (!is.list(pairs)) pairs <- list(pairs)
  pairs <- lapply(pairs, as.character)
  valid <- vapply(pairs, function(p) length(p) == 2 && p[1] != p[2] && all(p %in% groups), logical(1))
  if (!length(pairs) || !all(valid)) {
    stop("'pairs' must be a list of pairs of different groups, e.g. ", example, ". Groups: ",
         paste(groups, collapse = ", "), ".", call. = FALSE)
  }
  pairs
}

#' Compare two groups position by position
#'
#' Each position is compared on its own, from the two posterior distributions: their
#' overlapping coefficient (default), or the probability that the mean of the second group of
#' the pair exceeds that of the first. With one input the values are drawn along the input;
#' with two inputs as a map. Without input and with several Features (and no \code{feature}),
#' the Features are drawn along the x axis, sorted by the value.
#'
#' @inheritParams plot_trajectory
#' @param pairs A list of pairs of groups, one panel each. Needed with more than two groups.
#' @param measure \code{"ovl"} (default) or \code{"probability"}.
#' @param threshold Optional. Positions beyond it are highlighted: an overlap below
#'   \code{threshold}, or a probability above \code{threshold} or below
#'   \code{1 - threshold}. No threshold by default.
#' @return A \code{ggplot}.
#' @export
#' @examples
#' data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5, diff_group = 3)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
#' plot_univariate_comparison(posterior_mean(data, kern), threshold = 0.2)
plot_univariate_comparison <- function(posterior, pairs = NULL, feature = NULL,
                                       measure = c("ovl", "probability"), threshold = NULL) {
  measure <- match.arg(measure)
  if (!is.null(threshold) && !(is.numeric(threshold) && length(threshold) == 1 &&
                               threshold >= 0 && threshold <= 1)) {
    stop("'threshold' must be one number between 0 and 1.", call. = FALSE)
  }
  input <- plot_input(posterior, feature)
  inputs <- position_inputs(input$posterior$positions)
  by_feature <- is.null(feature) && !length(inputs) && is.null(input$posterior$blocks) &&
    inherits(posterior, "bayesomics_posterior_set") && length(names(posterior)) > 1
  label <- if (measure == "ovl") "OVL" else "P(second > first)"

  if (by_feature) {
    pairs <- comparison_pairs(input$all_groups, pairs)
    tab <- do.call(rbind, lapply(names(posterior), function(f) {
      one <- posterior[[f]]
      here <- Filter(function(p) all(p %in% names(one$groups)), pairs)
      if (!length(here)) return(NULL)
      cbind(do.call(rbind, lapply(here, compare_positions, posterior = one, measure = measure)),
            Feature = f)
    }))
    order_by <- tab[tab$pair == tab$pair[1], ]
    levels <- order_by$Feature[order(order_by$value, decreasing = measure == "probability")]
    tab$x <- factor(tab$Feature, levels = union(levels, tab$Feature))
    x_name <- "Feature"
    title <- NULL
  } else {
    pairs <- comparison_pairs(sort(names(input$posterior$groups)), pairs)
    tab <- do.call(rbind, lapply(pairs, compare_positions, posterior = input$posterior,
                                 measure = measure))
    title <- feature_title(input$feature)
  }
  tab$pair <- factor(tab$pair, levels = unique(tab$pair))
  flagged <- if (is.null(threshold)) rep(FALSE, nrow(tab)) else if (measure == "ovl") {
    tab$value < threshold
  } else {
    tab$value > max(threshold, 1 - threshold) | tab$value < min(threshold, 1 - threshold)
  }

  if (!by_feature && length(inputs) == 2) {
    tab$flagged <- flagged
    p <- input_map(tab, inputs, input$posterior$columns, "pair")
    p <- p + if (measure == "ovl") {
      ggplot2::scale_fill_gradient(low = .bo_high, high = .bo_low, limits = c(0, 1), name = label)
    } else {
      ggplot2::scale_fill_gradient2(low = .bo_palette[1], mid = .bo_low, high = .bo_palette[2],
                                    midpoint = 0.5, limits = c(0, 1), name = label)
    }
    if (any(flagged)) {
      ## Outline the flagged cells, with the same positions as the map they sit on.
      marked <- p$data[p$data$flagged, , drop = FALSE]
      p <- p + if (".x" %in% names(marked)) {
        ggplot2::geom_tile(data = marked, fill = NA, colour = .bo_alert, linewidth = 0.8)
      } else {
        ggplot2::geom_point(data = marked, shape = 21, fill = NA, colour = .bo_alert, size = 4,
                            stroke = 1)
      }
    }
    return(p + ggplot2::ggtitle(title))
  }

  if (!by_feature) {
    if (length(inputs)) {
      tab$x <- tab[[inputs[1]]]
      x_name <- input$posterior$columns[[inputs[1]]]
    } else {
      tab$x <- if ("block" %in% names(tab)) tab$block else "all"
      x_name <- NULL
    }
  }
  tab$status <- factor(ifelse(flagged, "beyond threshold", "other"), c("beyond threshold", "other"))
  p <- ggplot2::ggplot(tab, ggplot2::aes(.data$x, .data$value))
  if (measure == "probability") p <- p + ggplot2::geom_hline(yintercept = 0.5, colour = "grey75")
  if (!is.null(threshold)) {
    at <- if (measure == "ovl") threshold else unique(c(threshold, 1 - threshold))
    p <- p + ggplot2::geom_hline(yintercept = at, linetype = 2, colour = .bo_alert)
  }
  p <- p + ggplot2::geom_point(ggplot2::aes(colour = .data$status), size = point_size(length(unique(tab$x)))) +
    ggplot2::scale_colour_manual(values = c("beyond threshold" = .bo_alert, other = "grey45"),
                                 guide = "none") +
    ggplot2::coord_cartesian(ylim = c(0, 1)) + theme_bayesomics() +
    ggplot2::labs(x = x_name, y = label, title = title)
  if (by_feature) {
    p <- p + if (nlevels(tab$x) > 40) {
      ggplot2::theme(axis.text.x = ggplot2::element_blank(), panel.grid.major.x = ggplot2::element_blank())
    } else {
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
    }
  }
  if (length(pairs) > 1) {
    p <- p + ggplot2::facet_wrap(~ pair, labeller = ggplot2::labeller(.default = wrap_name))
  } else {
    p <- p + ggplot2::labs(subtitle = levels(tab$pair))
  }
  p
}
