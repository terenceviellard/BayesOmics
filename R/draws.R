#' Draw from the Posterior Distribution of Each Group
#'
#' Samples \code{n} draws from the (multivariate normal) posterior of every group and
#' returns them in long format, one row per group, position and draw.
#'
#' @importFrom mvtnorm rmvnorm
#' @param results The object returned by \code{\link{posterior_mean}}: one posterior or, for
#'   data with a \code{Feature} column, the posteriors of all the Features (their draws are
#'   stacked in one table).
#' @param n Number of draws per group (default 500).
#'
#' @return A data frame with columns \code{Feature} (only if the data had one),
#'   \code{Group}, one column per input (named as in the data; none in univariate mode),
#'   \code{Iter} (the draw number, \code{1} to \code{n}) and \code{Draw} (the sampled
#'   value). The draws of one group at all its positions come from the same joint draw
#'   when they share the same \code{Iter}, so the row order does not matter.
#' @export
#'
#' @examples
#' data <- simu_db(nb_position = 8, nb_group = 2, nb_sample = 5)
#' kern <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
#' posterior <- posterior_mean(data, kern)
#' draws <- sample_posterior(posterior, n = 100)
#' head(draws)
sample_posterior <- function(results, n = 500) {
  if (!inherits(results, c("bayesomics_posterior", "bayesomics_posterior_set"))) {
    stop("'results' must be the object returned by posterior_mean().", call. = FALSE)
  }
  if (!is.numeric(n) || length(n) != 1 || !is.finite(n) || n <= 0 || n != as.integer(n)) {
    stop("'n' must be a positive integer.", call. = FALSE)
  }
  if (inherits(results, "bayesomics_posterior_set")) {
    if (!length(results)) stop("'results' has no posterior (every Feature failed): see results$log.", call. = FALSE)
    return(draws_table(unname(unclass(results)), n))
  }
  draws_table(list(results), n)
}

#' @noRd
#' @details The `n` draws of one group, position after position (in the order of
#'   `names(entry$muk)`). With a single position this is `mvtnorm::rmvnorm()` without the
#'   decomposition of a 1 x 1 matrix: same random numbers, same values.
draw_group <- function(entry, kernels, n) {
  sigma <- get_sigmak(entry, kernels)
  if (length(entry$muk) == 1L) return(stats::rnorm(n) * sqrt(max(sigma[1L], 0)) + unname(entry$muk))
  as.vector(mvtnorm::rmvnorm(n = n, mean = entry$muk, sigma = sigma))
}

#' @noRd
#' @details Draws every group of every posterior of `posts`, then builds the table of draws
#'   once, column by column.
draws_table <- function(posts, n) {
  first  <- posts[[1L]]
  inputs <- position_inputs(first$positions)
  has_block <- "block" %in% names(first$positions)

  # One element per posterior: its draws, and the group and position of each block of `n` draws.
  parts <- lapply(posts, function(p) {
    draws <- lapply(p$groups, draw_group, kernels = p$kernels, n = n)
    idx <- lapply(p$groups, function(entry) match(names(entry$muk), p$positions$.id))
    i <- unlist(idx, use.names = FALSE)
    list(draws = unlist(draws, use.names = FALSE), group = rep(names(p$groups), lengths(idx)),
         block = if (has_block) p$positions$block[i],
         inputs = lapply(stats::setNames(inputs, inputs), function(k) p$positions[[k]][i]))
  })
  gather <- function(get) unlist(lapply(parts, get), use.names = FALSE)
  n_pos <- vapply(parts, function(x) length(x$group), integer(1))

  cols <- list()
  if (!is.null(first$feature)) {
    name <- if (!is.null(first$columns[["feature"]])) first$columns[["feature"]] else "Feature"
    cols[[name]] <- rep(vapply(posts, function(p) p$feature, character(1)), n_pos * n)
  }
  if (has_block) cols[[first$columns[["block"]]]] <- rep(as.character(gather(function(x) x$block)), each = n)
  cols$Group <- rep(gather(function(x) x$group), each = n)
  for (k in inputs) cols[[first$columns[[k]]]] <- rep(gather(function(x) x$inputs[[k]]), each = n)
  cols$Iter <- rep(seq_len(n), times = sum(n_pos))
  cols$Draw <- gather(function(x) x$draws)
  list2DF(cols)
}

## ===========================================================================
## Reading draws back: positions and Iter x position matrices
## ===========================================================================

#' @noRd
#' @details The input columns of a table of draws (`Input` or `Input_<name>`, any case),
#'   in the same order as `prepare_data()` uses internally.
draws_input_cols <- function(draws) {
  nm <- names(draws)
  inputs <- nm[grepl("^input(_.*)?$", tolower(nm))]
  if (length(inputs) > 1) inputs <- inputs[match(natural_sort(tolower(inputs)), tolower(inputs))]
  inputs
}

#' @noRd
#' @details The Block column of a table of draws (any case), or `NULL`.
draws_block_col <- function(draws) {
  nm <- names(draws)
  bc <- nm[tolower(nm) == "block"]
  if (length(bc)) bc[1] else NULL
}

#' @noRd
#' @details Local id of positions from their input values (`constant` with no input).
local_ids <- function(df, inputs) {
  if (!length(inputs)) return(rep("constant", nrow(df)))
  do.call(paste, c(lapply(inputs, function(i) sprintf("%s=%.17g", tolower(i), df[[i]])), sep = "|"))
}

#' @noRd
#' @details One row per distinct position of `draws`: its internal `.id` (the same text
#'   `posterior_mean()` builds, so it matches the names of `muk`: the input values, prefixed by
#'   `<block> / ` when the draws have a Block column), the Block and input columns (as the
#'   user named them) and a readable `label`, ordered by Block (in order of appearance) and
#'   then by the input values.
draw_positions <- function(draws) {
  inputs <- draws_input_cols(draws)
  bc <- draws_block_col(draws)
  if (!length(inputs) && is.null(bc)) {
    return(data.frame(.id = "constant", label = "constant", stringsAsFactors = FALSE))
  }
  pos <- unique(draws[c(bc, inputs)])
  keys <- unname(pos[inputs])
  if (!is.null(bc)) {
    pos[[bc]] <- as.character(pos[[bc]])
    keys <- c(list(match(pos[[bc]], unique(as.character(draws[[bc]])))), keys)
  }
  pos <- pos[do.call(order, keys), , drop = FALSE]
  local <- local_ids(pos, inputs)
  lab <- if (!length(inputs)) rep(NA_character_, nrow(pos)) else
    do.call(paste, c(lapply(inputs, function(i) paste0(i, "=", as.character(pos[[i]]))), sep = ", "))
  if (is.null(bc)) {
    pos$.id <- local
    pos$label <- lab
  } else {
    pos$.id <- block_id(pos[[bc]], local)
    pos$label <- ifelse(is.na(lab), pos[[bc]], block_id(pos[[bc]], lab))
  }
  rownames(pos) <- NULL
  pos
}

#' @noRd
#' @details Internal ids of the rows of `draws`, to be compared with `draw_positions()`.
draw_row_ids <- function(draws) {
  bc <- draws_block_col(draws)
  local <- local_ids(draws, draws_input_cols(draws))
  if (is.null(bc)) local else block_id(as.character(draws[[bc]]), local)
}

#' @noRd
#' @details The draws of one group as an `Iter x position` matrix (rows named by `Iter`,
#'   columns by the internal position id, in the order of the input values). Built from
#'   the `Iter` and input columns, so it does not depend on the row order of `draws`.
check_draws_columns <- function(draws) {
  needed <- c("Group", "Iter", "Draw")
  if (!all(needed %in% names(draws))) {
    stop("The following columns are missing: ", paste(setdiff(needed, names(draws)), collapse = ", "),
         " (a table of draws comes from sample_posterior()).", call. = FALSE)
  }
  invisible(draws)
}

#' @noRd
draws_matrix <- function(draws, group) {
  check_draws_columns(draws)
  sub <- draws[draws$Group == group, , drop = FALSE]
  if (!nrow(sub)) stop("No draws for group '", group, "'.", call. = FALSE)
  pos   <- draw_positions(sub)
  ids   <- draw_row_ids(sub)
  iters <- sort(unique(sub$Iter))
  mat   <- matrix(NA_real_, nrow = length(iters), ncol = nrow(pos), dimnames = list(as.character(iters), pos$.id))
  mat[cbind(match(sub$Iter, iters), match(ids, pos$.id))] <- sub$Draw
  if (anyNA(mat) || anyDuplicated(data.frame(i = sub$Iter, p = ids))) {
    stop("Group '", group, "': every position must have exactly one draw per Iter.", call. = FALSE)
  }
  mat
}

#' @noRd
#' @details `mats`: the draws matrices of all the groups (a list named by group, from
#'   `draws_matrix()`), to build each of them once when many pairs are compared.
#'   The draws of two groups as two matrices with the same rows (`Iter`) and
#'   columns (positions), after checking that both groups cover the same positions and the
#'   same `Iter` values.
paired_draws <- function(draws, g1, g2, mats = NULL) {
  m1 <- if (is.null(mats)) draws_matrix(draws, g1) else mats[[g1]]
  m2 <- if (is.null(mats)) draws_matrix(draws, g2) else mats[[g2]]
  if (!setequal(colnames(m1), colnames(m2))) {
    pos <- draw_positions(draws)   # the labels are only needed for this message
    lab <- stats::setNames(pos$label, pos$.id)
    show <- function(ids) paste(utils::head(lab[ids], 5), collapse = "; ")
    stop("Groups '", g1, "' and '", g2, "' do not share the same positions: only in '", g1, "': [",
         show(setdiff(colnames(m1), colnames(m2))), "]; only in '", g2, "': [",
         show(setdiff(colnames(m2), colnames(m1))), "].", call. = FALSE)
  }
  if (!identical(rownames(m1), rownames(m2))) {
    stop("Groups '", g1, "' and '", g2, "' have different draws (", nrow(m1), " vs ", nrow(m2),
         " Iter values): compare groups drawn by a single sample_posterior() call.", call. = FALSE)
  }
  list(m1 = m1, m2 = m2[, colnames(m1), drop = FALSE])
}
