#' @importFrom ggplot2 ggplot aes geom_ribbon geom_area geom_vline geom_label geom_point
#' @importFrom ggplot2 geom_line geom_bar geom_tile geom_text facet_wrap
#' @importFrom ggplot2 scale_fill_manual scale_colour_manual scale_fill_gradient
#' @importFrom ggplot2 theme_minimal theme element_blank element_text ylab xlab labs
#' @importFrom ggplot2 xlim ggtitle
#' @importFrom tibble tibble
#' @importFrom gridExtra grid.arrange
#' @importFrom stats density quantile
#' @importFrom rlang .data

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

## ===========================================================================
## Draws handling shared by every plot of a table of draws
## (the output of sample_posterior(): Group, inputs, Iter, Draw).
## ===========================================================================

## Validates a table of draws, selects one Feature, and adds a hidden `.pos` column holding
## the internal position id of every row (same text as the names of `muk`).
#' @noRd
prepare_plot_draws <- function(draws, feature = NULL) {
  if (!is.data.frame(draws)) {
    stop("'draws' must be the data frame returned by sample_posterior().", call. = FALSE)
  }
  check_draws_columns(draws)
  fcol <- names(draws)[tolower(names(draws)) == "feature"]
  if (length(fcol)) {
    vals <- unique(as.character(draws[[fcol[1]]]))
    if (is.null(feature)) {
      if (length(vals) > 1) {
        stop("'draws' contains several Features (", paste(utils::head(vals, 5), collapse = ", "),
             if (length(vals) > 5) ", ..." else "", "): choose one with feature = ...", call. = FALSE)
      }
    } else {
      if (!as.character(feature) %in% vals) {
        stop("Feature '", feature, "' not found in 'draws'; available: ",
             paste(utils::head(vals, 8), collapse = ", "), ".", call. = FALSE)
      }
      draws <- draws[as.character(draws[[fcol[1]]]) == as.character(feature), , drop = FALSE]
    }
  } else if (!is.null(feature)) {
    stop("'feature' was given but 'draws' has no Feature column.", call. = FALSE)
  }
  draws$Group <- as.character(draws$Group)
  draws$.pos  <- draw_row_ids(draws)
  draws
}

#' @noRd
.same_number <- function(x, v) abs(x - v) <= 1e-9 * pmax(1, abs(v))

## Picks ONE position of the draws. `position` is NULL (the first position), a number (the
## value of the single input), a text (the exact label, e.g. "Input_day=14"), or a named list
## of input values (list(Input_day = 14, Input_pos = 1)). Returns the one-row positions table
## (columns .id, inputs, label); an error lists the candidates when nothing or several match.
#' @noRd
resolve_position <- function(draws, position = NULL) {
  pos <- draw_positions(draws)
  if (is.null(position)) return(pos[1, , drop = FALSE])
  inputs <- draws_input_cols(draws)
  bc <- draws_block_col(draws)
  fields <- c(bc, inputs)
  if (!length(fields)) {
    stop("'position' was given but 'draws' has no input or Block column (univariate analysis).", call. = FALSE)
  }
  show <- function(labels) paste0(paste(utils::head(labels, 8), collapse = "; "),
                                  if (length(labels) > 8) "; ..." else "")

  if (is.character(position) && length(position) == 1 && is.null(names(position))) {
    hit <- pos$label == position
  } else if (is.list(position) || (is.numeric(position) && !is.null(names(position)))) {
    position <- as.list(position)
    if (is.null(names(position)) || any(!nzchar(names(position)))) {
      stop("'position' as a list must be named by input, e.g. list(", fields[1], " = 1).", call. = FALSE)
    }
    idx <- match(tolower(names(position)), tolower(fields))
    if (anyNA(idx)) {
      stop("Unknown input name(s) in 'position': ", paste(names(position)[is.na(idx)], collapse = ", "),
           ". Available inputs: ", paste(fields, collapse = ", "), ".", call. = FALSE)
    }
    hit <- Reduce(`&`, lapply(seq_along(position), function(k) {
      col <- fields[idx[k]]
      if (identical(col, bc)) pos[[col]] == as.character(position[[k]]) else .same_number(pos[[col]], position[[k]])
    }))
  } else if (is.numeric(position) && length(position) == 1) {
    if (!length(inputs)) {
      stop("'position' is a single number but there is no input column: use a label such as \"",
           pos$label[1], "\" or list(", bc, " = ...).", call. = FALSE)
    }
    if (length(inputs) != 1) {
      stop("'position' is a single number but there are several inputs (", paste(inputs, collapse = ", "),
           "): use a named list, e.g. list(", inputs[1], " = ", position, ", ...).", call. = FALSE)
    }
    hit <- .same_number(pos[[inputs]], position)
  } else {
    stop("'position' must be a number (one input), a label such as \"", pos$label[1],
         "\", or a named list of input values.", call. = FALSE)
  }
  if (!any(hit)) {
    stop("No position matches 'position'. Available positions: ", show(pos$label), ".", call. = FALSE)
  }
  if (sum(hit) > 1) {
    stop("'position' matches ", sum(hit), " positions (", show(pos$label[hit]), "): give more inputs.", call. = FALSE)
  }
  pos[hit, , drop = FALSE]
}

## The draws of a group at one position, ordered by Iter (columns Iter, Draw).
#' @noRd
draws_at <- function(draws, group, pos_id) {
  sub <- draws[draws$Group == group & draws$.pos == pos_id, c("Iter", "Draw"), drop = FALSE]
  if (!nrow(sub)) stop("No draws for group '", group, "' at this position.", call. = FALSE)
  sub[order(sub$Iter), , drop = FALSE]
}

## Two groups' draws at one position, paired by Iter (so differences are differences of
## joint draws, whatever the row order).
#' @noRd
pair_draws_at <- function(draws, group1, group2, pos_id) {
  a <- draws_at(draws, group1, pos_id)
  b <- draws_at(draws, group2, pos_id)
  if (!identical(a$Iter, b$Iter)) {
    stop("Groups '", group1, "' and '", group2, "' have different draws (Iter values): compare groups ",
         "drawn by a single sample_posterior() call.", call. = FALSE)
  }
  list(x1 = a$Draw, x2 = b$Draw)
}

## Resolves the common arguments of the per-position plots: the validated draws, the selected
## position (.id and label) and the sorted groups.
#' @noRd
plot_setup <- function(draws, position, feature) {
  d   <- prepare_plot_draws(draws, feature)
  pos <- resolve_position(d, position)
  list(draws = d, pos_id = pos$.id, pos_label = pos$label, groups = sort(unique(d$Group)))
}

## Result of a multi-group overview: the plots are kept separate (so each can be extracted,
## modified or saved) and printing stacks them on one page.
#' @noRd
new_bayesomics_plots <- function(plots) structure(plots, class = c("bayesomics_plots", "list"))

#' Print a set of BayesOmics plots
#'
#' Stacks the ggplot elements of the set (for example \code{$heatmap}, \code{$pairs} and \code{$mean}
#' returned by \code{\link{plot_distrib}} with more than two groups) on one page. Each element
#' remains an ordinary \code{ggplot} object.
#'
#' @param x A \code{bayesomics_plots} object.
#' @param ... Unused.
#' @return \code{x}, invisibly.
#' @export
print.bayesomics_plots <- function(x, ...) {
  ## Only the ggplot elements are stacked (an element that is a list of plots, such as the
  ## `$pairs` of plot_multi_diff(), stays available but is not part of the page).
  plots <- Filter(function(p) inherits(p, "ggplot"), unclass(x))
  gridExtra::grid.arrange(grobs = plots, ncol = 1)
  invisible(x)
}

## Shared computation behind every density-of-the-difference panel: the (group1) or
## (group1 - group2) draws at one position, their density, and the credible-interval shading.
#' @noRd
compute_pair_distrib <- function(draws, group1, group2, pos_id, prob_CI) {
  if (is.null(group2)) {
    db  <- draws_at(draws, group1, pos_id)$Draw
    bar <- mean(db)
  } else {
    p   <- pair_draws_at(draws, group1, group2, pos_id)
    db  <- p$x1 - p$x2
    bar <- 0
  }
  dens <- stats::density(db, n = 5000)
  CI   <- stats::quantile(db, prob = c((1 - prob_CI) / 2, (1 + prob_CI) / 2))
  db_plot <- tibble::tibble(x = dens$x, y = dens$y) %>%
    dplyr::mutate(quant = factor(findInterval(.data$x, CI)))
  list(db = db, bar = bar, db_plot = db_plot)
}

## The ONE empirical overlap computation of the package's plots: the area of intersection of
## the density estimates of two 1-D samples, evaluated on a shared grid.
#' @noRd
empirical_overlap <- function(x, y, n = 512) {
  rng <- range(c(x, y))
  d1  <- stats::density(x, from = rng[1], to = rng[2], n = n)
  d2  <- stats::density(y, from = rng[1], to = rng[2], n = n)
  overlap_y <- pmin(d1$y, d2$y)
  area <- sum((overlap_y[-1] + overlap_y[-n]) / 2 * diff(d1$x))
  list(ov = min(max(area, 0), 1), d1 = d1, d2 = d2, overlap_y = overlap_y)
}

#' @noRd
compute_pairwise_overlap <- function(draws, pos_id, groups) {
  k <- length(groups)
  mat <- diag(k)
  rownames(mat) <- colnames(mat) <- groups
  if (k < 2) return(mat)
  samples <- stats::setNames(lapply(groups, function(g) draws_at(draws, g, pos_id)$Draw), groups)
  for (i in seq_len(k - 1)) {
    for (j in seq(i + 1, k)) {
      ov <- empirical_overlap(samples[[i]], samples[[j]])$ov
      mat[i, j] <- ov
      mat[j, i] <- ov
    }
  }
  mat
}

#' @noRd
build_single_distrib <- function(draws, group1, group2, pos_id, prob_CI, show_prob, mean_bar,
                                 index_group1, index_group2) {
  info <- compute_pair_distrib(draws, group1, group2, pos_id, prob_CI)
  db <- info$db
  bar <- info$bar
  db_plot <- info$db_plot

  if (is.null(index_group1)) index_group1 <- group1
  if (is.null(index_group2)) index_group2 <- group2

  gg <- ggplot2::ggplot(db_plot) +
    ggplot2::geom_ribbon(
      ggplot2::aes(x = .data$x, y = .data$y, ymin = 0, ymax = .data$y, fill = .data$quant)
    ) +
    ggplot2::ylab("Density") +
    ggplot2::scale_fill_manual(values = c(.bo_tail, .bo_centre, .bo_tail)) +
    theme_bayesomics() +
    ggplot2::theme(legend.position = "none")

  if (mean_bar) {
    gg <- gg + ggplot2::geom_vline(xintercept = bar, color = .bo_line)
  }

  if (is.null(group2)) {
    gg <- gg + ggplot2::xlab(bquote(mu[.(index_group1)]))
  } else {
    gg <- gg + ggplot2::xlab(bquote(mu[.(index_group1)] - mu[.(index_group2)]))
    if (show_prob) {
      p_inf <- (sum(db < 0) / length(db)) %>% round(2) %>% as.character()
      p_sup <- (sum(db > 0) / length(db)) %>% round(2) %>% as.character()
      exp_l <- bquote(P(mu[.(index_group1)] <= mu[.(index_group2)]) == .(p_inf))
      exp_r <- bquote(P(mu[.(index_group1)] >= mu[.(index_group2)]) == .(p_sup))
      ## Anchored at the panel corners (-Inf/Inf) rather than at `bar`: anchoring at `bar`
      ## clips the right-hand label whenever the groups are well separated.
      gg <- gg +
        ggplot2::geom_label(
          data = tibble::tibble(x = -Inf),
          ggplot2::aes(x = .data$x, y = Inf, label = deparse(exp_l)),
          parse = TRUE, size = 4, hjust = 0, vjust = 1) +
        ggplot2::geom_label(
          data = tibble::tibble(x = Inf),
          ggplot2::aes(x = .data$x, y = Inf, label = deparse(exp_r)),
          parse = TRUE, size = 4, hjust = 1, vjust = 1)
    }
  }
  gg
}

## One ggplot, faceted by group pair, for a curated subset of pairs (e.g. the top_n_pairs most
## differentiated). It shares one legend/scale across facets and stays a constant-size object.
#' @noRd
build_faceted_pairs_distrib <- function(draws, pairs, pos_id, prob_CI, show_prob, mean_bar) {
  panels <- lapply(pairs, function(p) {
    info <- compute_pair_distrib(draws, p[1], p[2], pos_id, prob_CI)
    db_plot <- info$db_plot
    db_plot$pair <- paste0(p[1], " vs ", p[2])
    db <- info$db
    list(
      db_plot = db_plot,
      pair    = db_plot$pair[1],
      p_inf   = (sum(db < 0) / length(db)) %>% round(2) %>% as.character(),
      p_sup   = (sum(db > 0) / length(db)) %>% round(2) %>% as.character(),
      group1  = p[1],
      group2  = p[2]
    )
  })
  combined <- do.call(rbind, lapply(panels, `[[`, "db_plot"))

  gg <- ggplot2::ggplot(combined, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = 0, ymax = .data$y, fill = .data$quant)) +
    ggplot2::facet_wrap(~pair, scales = "free") +
    ggplot2::scale_fill_manual(values = c(.bo_tail, .bo_centre, .bo_tail)) +
    ggplot2::ylab("Density") +
    ggplot2::xlab("Difference of posterior means (group1 - group2)") +
    theme_bayesomics() +
    ggplot2::theme(legend.position = "none")

  if (mean_bar) gg <- gg + ggplot2::geom_vline(xintercept = 0, color = .bo_line)

  if (show_prob) {
    label_df <- do.call(rbind, lapply(panels, function(pp) {
      exp_l <- bquote(P(mu[.(pp$group1)] <= mu[.(pp$group2)]) == .(pp$p_inf))
      exp_r <- bquote(P(mu[.(pp$group1)] >= mu[.(pp$group2)]) == .(pp$p_sup))
      tibble::tibble(pair = pp$pair, label_l = deparse(exp_l), label_r = deparse(exp_r))
    }))
    gg <- gg +
      ggplot2::geom_label(
        data = label_df, ggplot2::aes(x = -Inf, y = Inf, label = .data$label_l),
        parse = TRUE, size = 3, hjust = 0, vjust = 1, inherit.aes = FALSE
      ) +
      ggplot2::geom_label(
        data = label_df, ggplot2::aes(x = Inf, y = Inf, label = .data$label_r),
        parse = TRUE, size = 3, hjust = 1, vjust = 1, inherit.aes = FALSE
      )
  }
  gg
}

## ===========================================================================
## Posterior mean as a function of the input
## ===========================================================================

#' @title Plot the posterior mean as a function of the input
#'
#' @description
#' Display the posterior mean of every group (the mean of its draws) against the input, one
#' coloured line with points per group. This is a region-wide view of the posterior profile,
#' complementing the per-position distribution plots of \code{\link{plot_distrib}}.
#'
#' With several inputs, the first one (or \code{input}) is on the x-axis and there is one
#' panel per value of the others. In a univariate analysis (no input column) there is one
#' point per group.
#'
#' @param draws A data frame from \code{\link{sample_posterior}}.
#' @param feature The Feature to plot, when \code{draws} contains several. Not needed
#'   otherwise.
#' @param input Name of the input column for the x-axis (not case-sensitive). Default: the
#'   first input.
#'
#' @return A \code{ggplot} object.
#' @export
#'
#' @examples
#' data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
#' posterior <- posterior_mean(data, kern)
#' draws <- sample_posterior(posterior, n = 500)
#' plot_posterior_mean(draws)
plot_posterior_mean <- function(draws, feature = NULL, input = NULL) {
  d <- prepare_plot_draws(draws, feature)
  build_posterior_mean_plot(posterior_mean_table(d), input)
}

## Posterior mean of every (Block, position, group) of a table of draws.
#' @noRd
posterior_mean_table <- function(draws) {
  keys <- c(draws_block_col(draws), draws_input_cols(draws), "Group")
  draws %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(keys))) %>%
    dplyr::summarise(Mean = mean(.data$Draw), .groups = "drop")
}

## Shared by plot_posterior_mean() and plot_multi_diff()'s mean panel: both have a table of
## means (input columns, Group, Mean) on hand, so the plot assembly is factored out once.
#' @noRd
build_posterior_mean_plot <- function(mean_db, input = NULL) {
  inputs   <- draws_input_cols(mean_db)
  bc       <- draws_block_col(mean_db)
  n_groups <- length(unique(mean_db$Group))
  colours  <- bo_discrete_colours(n_groups)

  if (!length(inputs)) {
    gg <- ggplot2::ggplot(mean_db, ggplot2::aes(x = factor(.data$Group), y = .data$Mean, colour = factor(.data$Group))) +
      ggplot2::geom_point(size = 2.5) +
      ggplot2::xlab("Group") + ggplot2::ylab("Posterior mean") +
      theme_bayesomics() +
      ggplot2::scale_colour_manual(values = colours, name = "Group")
    if (!is.null(bc)) gg <- gg + ggplot2::facet_wrap(bc, labeller = ggplot2::label_both)
    return(gg)
  }

  x <- if (is.null(input)) inputs[1] else inputs[match(tolower(input), tolower(inputs))]
  if (is.na(x)) {
    stop("Unknown input '", input, "'. Available inputs: ", paste(inputs, collapse = ", "), ".", call. = FALSE)
  }
  others <- c(bc, setdiff(inputs, x))

  gg <- ggplot2::ggplot(
    mean_db,
    ggplot2::aes(x = .data[[x]], y = .data$Mean, colour = factor(.data$Group), group = factor(.data$Group))
  ) +
    ggplot2::geom_line(linewidth = 0.5) +
    ggplot2::geom_point() +
    ggplot2::xlab(x) + ggplot2::ylab("Posterior mean") +
    theme_bayesomics() +
    ggplot2::scale_colour_manual(values = colours, name = "Group")
  if (length(others)) gg <- gg + ggplot2::facet_wrap(others, labeller = ggplot2::label_both)
  gg
}

## ===========================================================================
## Per-position plots
## ===========================================================================

#' @title Plot a heatmap of pairwise group overlap coefficients
#'
#' @description
#' At one position, compute and display an empirical overlapping coefficient (the area of
#' intersection of the two groups' posterior density estimates) between every pair of groups,
#' as a group x group heatmap. It gives a constant-size overview of how differentiated every
#' pair is at that position, whatever the number of groups.
#'
#' @param draws A data frame from \code{\link{sample_posterior}}.
#' @param position The position to plot: \code{NULL} (default, the first one), a number (the
#'   value of the single input), a label such as \code{"Input_day=14"}, or a named list of
#'   input values, \code{list(Input_day = 14, Input_pos = 1)}.
#' @param feature The Feature to plot, when \code{draws} contains several.
#' @param digits Number of decimal digits shown on each tile. Defaults to \code{2}.
#'
#' @return A \code{ggplot} object: a tiled heatmap of groups x groups, filled by the
#'   overlapping coefficient (1 = identical distributions, 0 = fully separated).
#' @export
#'
#' @examples
#' data <- simu_db(nb_position = 8, nb_group = 4, nb_sample = 5, diff_group = 4)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
#' posterior <- posterior_mean(data, kern)
#' draws <- sample_posterior(posterior, n = 500)
#' plot_group_overlap_heatmap(draws, position = unique(draws$Input)[1])
plot_group_overlap_heatmap <- function(draws, position = NULL, feature = NULL, digits = 2) {
  s <- plot_setup(draws, position, feature)
  heatmap_overlap(s$draws, s$pos_id, s$pos_label, s$groups, digits)
}

#' @noRd
heatmap_overlap <- function(draws, pos_id, pos_label, groups, digits = 2) {
  mat  <- compute_pairwise_overlap(draws, pos_id, groups)
  long <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
  names(long) <- c("Group1", "Group2", "Overlap")

  ggplot2::ggplot(long, ggplot2::aes(x = .data$Group1, y = .data$Group2, fill = .data$Overlap)) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::geom_text(ggplot2::aes(label = sprintf(paste0("%.", digits, "f"), .data$Overlap)), size = 3) +
    ggplot2::scale_fill_gradient(low = "#F2F3F8", high = "#5E72A4", limits = c(0, 1), name = "Overlap") +
    ggplot2::labs(title = paste0("Pairwise group overlap (", pos_label, ")"), x = NULL, y = NULL) +
    theme_bayesomics() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

#' @title Plot each pairwise group comparison separately
#'
#' @description
#' Return one difference-of-means posterior plot per pair of groups, as a named list of
#' \code{ggplot} objects, with no summary or selection logic whatever the number of groups. Use
#' it to inspect or save every pairwise comparison (e.g. one figure per pair in a report), as
#' opposed to the automatic top-N summary of \code{\link{plot_distrib}}.
#'
#' @param draws A data frame from \code{\link{sample_posterior}}.
#' @param position The position to plot, see \code{\link{plot_group_overlap_heatmap}}.
#' @param feature The Feature to plot, when \code{draws} contains several.
#' @param prob_CI A number between 0 and 1, the level of the credible interval. See
#'   \code{\link{plot_distrib}}.
#' @param show_prob Whether to display the probability labels. See \code{\link{plot_distrib}}.
#' @param mean_bar Whether to display the vertical bar at 0. See \code{\link{plot_distrib}}.
#'
#' @return A named list of \code{ggplot} objects, one per group pair, named
#'   \code{"<group1>_vs_<group2>"}.
#' @export
#'
#' @examples
#' data <- simu_db(nb_position = 8, nb_group = 4, nb_sample = 5, diff_group = 4)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
#' posterior <- posterior_mean(data, kern)
#' draws <- sample_posterior(posterior, n = 500)
#' plots <- plot_distrib_each_pair(draws, position = unique(draws$Input)[1])
#' names(plots)
plot_distrib_each_pair <- function(draws, position = NULL, feature = NULL, prob_CI = 0.95,
                                   show_prob = TRUE, mean_bar = TRUE) {
  s <- plot_setup(draws, position, feature)
  if (length(s$groups) < 2) {
    stop("plot_distrib_each_pair() requires at least two groups in 'draws'.", call. = FALSE)
  }
  # One full ggplot per pair (O(choose(G, 2))), with no cap: fine for the documented use case
  # (2-5 groups); plot_group_overlap_heatmap() is the safer overview for many groups.
  pairs <- utils::combn(s$groups, 2, simplify = FALSE)
  plots <- lapply(pairs, function(p) {
    build_single_distrib(s$draws, p[1], p[2], s$pos_id, prob_CI, show_prob, mean_bar, NULL, NULL)
  })
  names(plots) <- vapply(pairs, function(p) paste0(p[1], "_vs_", p[2]), character(1))
  plots
}

## Constant-size multi-group overview: a pairwise-overlap heatmap (every pair, however many
## groups), a faceted detail grid limited to the top_n_pairs most differentiated pairs, and
## (optionally) the posterior-mean panel -- three separate plots.
#' @noRd
plot_distrib_multi_group <- function(draws, groups, pos_id, pos_label, prob_CI, show_prob, mean_bar,
                                     plot_mean, top_n_pairs, input = NULL) {
  heatmap_gg <- heatmap_overlap(draws, pos_id, pos_label, groups)

  overlap_mat  <- compute_pairwise_overlap(draws, pos_id, groups)
  all_pairs    <- utils::combn(groups, 2, simplify = FALSE)
  overlap_vals <- vapply(all_pairs, function(p) overlap_mat[p[1], p[2]], numeric(1))
  ## Ascending overlap = most differentiated pairs first.
  selected <- all_pairs[order(overlap_vals)[seq_len(min(top_n_pairs, length(all_pairs)))]]

  out <- list(
    heatmap = heatmap_gg,
    pairs   = build_faceted_pairs_distrib(draws, selected, pos_id, prob_CI, show_prob, mean_bar)
  )
  if (plot_mean) {
    out$mean <- build_posterior_mean_plot(posterior_mean_table(draws), input)
  }
  new_bayesomics_plots(out)
}

#' @title Plot the posterior distribution(s) of the difference of means
#'
#' @description
#' Display, at one position, the posterior distribution of the difference of means between
#' groups. Behaviour depends on how many groups are involved:
#' \itemize{
#'   \item a single group (\code{group2} is \code{NULL} and only one group is present): the
#'     posterior distribution of the mean of that group;
#'   \item exactly two groups (\code{group1}/\code{group2} given, or exactly two present): the
#'     posterior distribution of the difference of means, with reference at 0 on the x-axis and
#'     the probabilities of \code{group1} > \code{group2} (and conversely);
#'   \item more than two groups (neither \code{group1} nor \code{group2} given): a constant-size
#'     overview made of three separate plots -- a heatmap of the empirical pairwise overlaps
#'     (see \code{\link{plot_group_overlap_heatmap}}), a faceted grid of the \code{top_n_pairs}
#'     most differentiated pairs, and (if \code{plot_mean = TRUE}) the posterior mean against
#'     the input. They are returned as one object whose elements are ordinary \code{ggplot}s
#'     (\code{$heatmap}, \code{$pairs}, \code{$mean}) and whose printing stacks them on one
#'     page. To inspect \emph{every} pair, use \code{\link{plot_distrib_each_pair}}.
#' }
#'
#' @param draws A data frame from \code{\link{sample_posterior}}.
#' @param group1 The group whose posterior distribution of the mean is plotted. If \code{NULL}
#'   (default) and \code{group2} is also \code{NULL}, the groups are inferred from \code{draws}.
#' @param group2 The group compared to \code{group1}. If \code{NULL} (default), see Description.
#' @param position The position to plot: \code{NULL} (default, the first one), a number (the
#'   value of the single input), a label such as \code{"Input_day=14"}, or a named list of input
#'   values, \code{list(Input_day = 14, Input_pos = 1)}. With a \code{Block} column in
#'   \code{draws}, the label is \code{"exon1 / Input_day=14"} and the list may name the block,
#'   \code{list(Block = "exon1", Input_day = 14)}. No match, or several, is an error that
#'   lists the candidates.
#' @param feature The Feature to plot, when \code{draws} contains several.
#' @param prob_CI A number between 0 and 1, the level of the credible interval (CI), shown as
#'   the side regions (in red) of the distribution. Default 0.95: the central region (in blue)
#'   holds 95 percent of the probability.
#' @param show_prob Whether to display the probability comparisons between two groups (ignored
#'   for a single group).
#' @param mean_bar Whether to display the vertical bar at 0 (two groups) or at the mean (one
#'   group).
#' @param index_group1,index_group2 Index of \code{group1} / \code{group2} in the axis labels.
#'   Default: the group names. Only used for one or two groups.
#' @param plot_mean Whether to add the posterior-mean plot when more than two groups are
#'   involved.
#' @param top_n_pairs Number of most-differentiated pairs detailed in the grid when more than
#'   two groups are involved. Defaults to 3.
#'
#' @return A single \code{ggplot} (one or two groups), or a \code{bayesomics_plots} object (more
#'   than two groups).
#' @export
#'
#' @examples
#' data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
#' posterior <- posterior_mean(data, kern)
#' draws <- sample_posterior(posterior, n = 500)
#' plot_distrib(draws, group1 = "1", group2 = "2", position = unique(draws$Input)[1])
plot_distrib <- function(draws, group1 = NULL, group2 = NULL, position = NULL, feature = NULL,
                         prob_CI = 0.95, show_prob = TRUE, mean_bar = TRUE,
                         index_group1 = NULL, index_group2 = NULL, plot_mean = TRUE,
                         top_n_pairs = 3) {
  s <- plot_setup(draws, position, feature)

  ## Without explicit groups, dispatch on the number of groups present.
  if (is.null(group1) && is.null(group2)) {
    if (length(s$groups) > 2) {
      return(plot_distrib_multi_group(s$draws, s$groups, s$pos_id, s$pos_label,
                                      prob_CI, show_prob, mean_bar, plot_mean, top_n_pairs))
    }
    group1 <- s$groups[1]
    if (length(s$groups) == 2) group2 <- s$groups[2]
  }
  if (is.null(group1)) {
    stop("'group2' was given without 'group1'.", call. = FALSE)
  }
  group1 <- as.character(group1)
  if (!is.null(group2)) group2 <- as.character(group2)

  build_single_distrib(s$draws, group1, group2, s$pos_id, prob_CI, show_prob, mean_bar,
                       index_group1, index_group2)
}
