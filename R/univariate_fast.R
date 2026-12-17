# Fast path of the univariate analysis (no input column) on data with many Features.
#
# Each Feature is a single position, so counts, sums and the closed-form noise variance of all
# Features are computed in one pass over the whole table; the posterior objects built from them
# are the same as those of the Feature loop (R/loop.R).
#
# A Feature that would fail (missing value, duplicated row, zero variance, ...) is "irregular":
# its rows are handed to the Feature loop, which produces the usual error message.

#' @noRd
#' @details Groups the rows of a univariate table by Feature and by (Feature, group), a "cell".
#'   Returns `NULL` when the fast path does not apply to the whole table. Otherwise a list:
#'   `features` (order of appearance), `column` (the user's name of the Feature column),
#'   `columns`, `irregular` (one logical per Feature), and, for the rows of the regular
#'   Features, `y`, `row_feature`, `row_cell`, plus, per cell, `cell_feature`, `cell_group`,
#'   `cell_n`. Cells are ordered by Feature, then by appearance of the group in the Feature.
univariate_cells <- function(data) {
  if (!is.data.frame(data) || !nrow(data)) return(NULL)
  cols <- tryCatch(find_columns(data), error = function(e) NULL)
  if (is.null(cols) || !"feature" %in% names(cols) || "block" %in% names(cols) ||
      any(grepl("^input", names(cols)))) {
    return(NULL)
  }
  feature <- data[[cols[["feature"]]]]
  y       <- data[[cols[["output"]]]]
  group   <- data[[cols[["group"]]]]
  sample  <- data[[cols[["sample"]]]]
  if (anyNA(feature) || !is.numeric(y)) return(NULL)

  feature  <- as.character(feature)
  if (!all(nzchar(feature))) return(NULL)   # the Feature loop gives the error
  features <- unique(feature)
  f <- match(feature, features)
  group <- as.character(group)
  levels_group <- unique(group)
  g <- match(group, levels_group)
  sample <- as.character(sample)
  s <- match(sample, unique(sample))

  cell <- (f - 1) * length(levels_group) + g
  bad <- !is.finite(y) | is.na(group) | !nzchar(group) | is.na(sample) |
    duplicated((cell - 1) * max(s) + s)
  irregular <- tabulate(f[bad], nbins = length(features)) > 0

  ok    <- !irregular[f]
  cells <- unique(cell[ok])
  cell_feature <- (cells - 1) %/% length(levels_group) + 1
  o <- order(cell_feature, method = "radix")   # stable: groups keep their order of appearance
  cells <- cells[o]
  cell_feature <- as.integer(cell_feature[o])
  row_cell <- match(cell[ok], cells)

  list(features = features, column = cols[["feature"]], columns = cols, irregular = irregular,
       y = y[ok], row_feature = f[ok], row_cell = row_cell, cell_feature = cell_feature,
       cell_group = levels_group[(cells - 1) %% length(levels_group) + 1],
       cell_n = tabulate(row_cell, nbins = length(cells)))
}

#' @noRd
#' @details `sum` (or `mean`) of `x` within each of `n` codes; `NA` for an absent code. Computed
#'   with the base functions so that the values are those of the one-Feature code.
by_code <- function(x, code, n, fun) {
  out <- rep(NA_real_, n)
  parts <- split(x, code)
  out[as.integer(names(parts))] <- vapply(parts, fun, numeric(1))
  out
}

#' @noRd
#' @details Closed-form noise variance (see `closed_form_noise_kernel()`) of every Feature
#'   (`pooled`) or of every cell, and the number of replicates or residual degrees of freedom
#'   `df` behind it. `irregular` flags the Features for which no variance can be estimated.
univariate_variance <- function(u, mu, lambda_0, pooled, reml) {
  nf <- length(u$features)
  nc <- length(u$cell_n)
  code <- if (pooled) u$row_feature else u$row_cell
  n_code <- if (pooled) nf else nc
  n_obs <- tabulate(code, nbins = n_code)
  groups <- if (pooled) tabulate(u$cell_feature, nbins = nf) else rep(1L, nc)

  if (reml) {
    resid <- u$y - by_code(u$y, u$row_cell, nc, mean)[u$row_cell]
    v  <- by_code(resid^2, code, n_code, sum) / (n_obs - groups)
    df <- n_obs - groups
  } else {
    resid <- u$y - mu[u$row_feature]
    v  <- 1 / marginal_scale(lambda_0) * by_code(resid^2, code, n_code, sum) / n_obs
    df <- n_obs
  }
  zero <- tabulate(code[resid != 0], nbins = n_code) == 0
  irregular <- n_obs > 0 & (zero | !is.finite(v) | v <= 0)
  if (!pooled) irregular <- tabulate(u$cell_feature[irregular], nbins = nf) > 0
  # REML needs two replicates in every group (with one, the usual message or error applies)
  if (reml) irregular <- irregular | tabulate(u$cell_feature[u$cell_n < 2], nbins = nf) > 0
  list(v = v, df = df, irregular = irregular)
}

#' @noRd
is_white_noise <- function(k) inherits(k, "white_noise_kernel") && inherits(k, "kernel")

#' @noRd
#' @details Noise variance of a `white_noise_kernel()`, read without evaluating the kernel.
white_noise_value <- function(k) {
  v <- keRnel::get_trainable_params(k)
  if ("noise" %in% names(v)) return(v[["noise"]])
  x <- matrix(0, 1, 1)
  keRnel::evaluate(k, x, x)[1, 1]   # frozen noise is not a trainable parameter
}

#' @noRd
#' @details The closed-form kernel(s) of the Feature whose cells are `cells`, from the output
#'   `var` of `univariate_variance()`, with the value of each one and the warnings about few
#'   replicates. With `pooled = FALSE` the kernels are named by group, in the order `split()`
#'   gives to the groups (`levels_group`).
univariate_closed_form <- function(u, var, i, cells, pooled, df_warn, reml, template, levels_group) {
  noise_kernel <- function(v) keRnel::set_free_params(template, log(v))
  if (pooled) {
    messages <- if (var$df[i] < df_warn) replicates_text(var$df[i], df_warn, "all groups", pooled, reml)
    return(list(kernel = noise_kernel(var$v[i]), value = exp(log(var$v[i])), messages = messages))
  }
  groups <- u$cell_group[cells]
  sorted <- cells[order(match(groups, levels_group))]
  kernel <- lapply(var$v[sorted], noise_kernel)
  names(kernel) <- u$cell_group[sorted]
  few <- sorted[var$df[sorted] < df_warn]
  messages <- if (length(few)) {
    replicates_text(var$df[few], df_warn, paste0("group '", u$cell_group[few], "'"), pooled, reml)
  }
  list(kernel = kernel, value = exp(log(var$v[cells])), messages = messages)
}

#' @noRd
is_flag <- function(x) isTRUE(x) || isFALSE(x)

#' @noRd
#' @details Records of one Feature of the fast path, as `run_logged()` returns them.
warning_records <- function(feature, messages) {
  list(feature = feature, types = rep("warning", length(messages)), messages = messages,
       blocks = rep(NA_character_, length(messages)))
}

#' @noRd
#' @details Indices of the cells of the Feature `i`, as a function of `i`.
cells_by_feature <- function(u) {
  first <- match(seq_along(u$features), u$cell_feature)
  n <- tabulate(u$cell_feature, nbins = length(u$features))
  function(i) seq.int(first[i], length.out = n[i])
}

#' @noRd
#' @details The rows of the irregular Features, split by Feature for the Feature loop.
irregular_features <- function(data, u, irregular) {
  feature <- as.character(data[[u$column]])
  split_by_feature(data[feature %in% u$features[irregular], , drop = FALSE])
}

#' @noRd
#' @details `posterior_mean()` of univariate data with a Feature column. Handles `kern = NULL`
#'   and white noise kernels (one, one per group, or the result of `fit_kernel()`). Returns a
#'   `bayesomics_posterior_set` identical to that of the Feature loop, or `NULL` when the fast
#'   path does not apply (the caller then runs the loop).
posterior_univariate <- function(data, kern, mu_0, lambda_0, pooled, df_warn, reml, incomplete) {
  if (!is_flag(pooled) || !is_flag(reml) || !is.numeric(df_warn) || length(df_warn) != 1 || is.na(df_warn) ||
      length(mu_0) > 1) {
    return(NULL)
  }
  from_fit <- inherits(kern, "bayesomics_fit_set")
  white_list <- function(k) is.list(k) && !inherits(k, "kernel") && length(k) > 0 &&
    all(vapply(k, is_white_noise, logical(1)))
  if (!is.null(kern) && !from_fit && !is_white_noise(kern) && !white_list(kern)) return(NULL)

  u <- univariate_cells(data)
  if (is.null(u)) return(NULL)
  nf <- length(u$features)
  nc <- length(u$cell_n)
  check_loop_args(kern, lambda_0, mu_0, nf)

  mu <- if (is.null(mu_0)) by_code(u$y, u$row_feature, nf, mean) else rep(mu_0, nf)
  irregular <- u$irregular
  cells_of <- cells_by_feature(u)

  fitted <- NULL
  if (is.null(kern)) {
    var <- univariate_variance(u, mu, lambda_0, pooled, reml)
    irregular <- irregular | var$irregular
    template <- keRnel::white_noise_kernel(noise = 1)
    levels_group <- levels(factor(u$cell_group))   # the order split() gives to the groups
  } else if (from_fit) {
    fitted <- unclass(kern)
    at <- match(u$features, names(fitted))
    for (i in which(!irregular)) {
      k <- if (is.na(at[i])) NULL else fitted[[at[i]]]
      if (!(is_white_noise(k) || (white_list(k) && all(u$cell_group[cells_of(i)] %in% names(k))))) {
        irregular[i] <- TRUE
      }
    }
  } else if (!is_white_noise(kern)) {
    missing <- !u$cell_group %in% names(kern)
    irregular <- irregular | tabulate(u$cell_feature[missing], nbins = nf) > 0
  }

  # Sum, scale and posterior mean of every cell
  sums  <- by_code(u$y, u$row_cell, nc, sum)
  scale <- u$cell_n + lambda_0
  muk   <- (lambda_0 * mu[u$cell_feature] + sums) / scale

  # Parts shared by all Features
  positions <- data.frame(.id = "constant", label = "constant", stringsAsFactors = FALSE)
  groups_all <- unique(u$cell_group)
  key_shared <- rlang::hash("constant")
  key_group  <- vapply(groups_all, function(g) rlang::hash(paste0(g, "\r", "constant")), "")
  as_matrix  <- function(v) matrix(v, 1L, 1L, dimnames = list("constant", "constant"))
  shared_value <- if (!is.null(kern) && is_white_noise(kern)) white_noise_value(kern)
  note_univariate <- univariate_message()

  results <- vector("list", nf)
  names(results) <- u$features
  outs <- vector("list", nf)

  for (i in which(!irregular)) {
    cells  <- cells_of(i)
    groups <- u$cell_group[cells]
    messages <- note_univariate

    if (is.null(kern)) {
      closed <- univariate_closed_form(u, var, i, cells, pooled, df_warn, reml, template, levels_group)
      kernel <- closed$kernel
      value <- closed$value
      messages <- c(messages, closed$messages)
    } else {
      kernel <- if (from_fit) fitted[[at[i]]] else kern
      value <- if (!is.null(shared_value)) shared_value
        else if (is_white_noise(kernel)) white_noise_value(kernel)
        else vapply(kernel[groups], white_noise_value, numeric(1))
    }

    if (inherits(kernel, "kernel")) {
      keys <- rep(key_shared, length(cells))
      matrices <- list(as_matrix(value[[1L]]))
      names(matrices) <- key_shared
    } else {
      keys <- unname(key_group[groups])
      matrices <- lapply(unname(value), as_matrix)
      names(matrices) <- keys
    }

    entries <- lapply(seq_along(cells), function(j) {
      cl <- cells[j]
      list(muk = c(constant = muk[[cl]]), kernel_key = keys[j], scale = scale[[cl]], n_obs = u$cell_n[[cl]])
    })
    names(entries) <- groups

    results[[i]] <- structure(
      list(kernels = matrices, groups = entries, positions = positions,
           prior = list(mu_0 = c(constant = mu[[i]]), lambda_0 = lambda_0), kernel = kernel,
           feature = u$features[i], block = NULL, columns = u$columns),
      class = "bayesomics_posterior"
    )
    outs[[i]] <- warning_records(u$features[i], messages)
  }

  # Irregular Features go through the Feature loop, which gives their errors and warnings
  if (any(irregular)) {
    rest <- irregular_features(data, u, irregular)
    for (f in names(rest)) {
      i <- match(f, u$features)
      out <- run_logged(f, function(note) {
        posterior_cell(rest[[f]], f, note, kern, mu_0, lambda_0, pooled, df_warn, reml, incomplete)
      })
      if (!is.null(out$result)) results[[i]] <- out$result
      outs[[i]] <- out
    }
  }

  ok <- !vapply(results, is.null, logical(1))
  warn_if_all_failed(results, "posterior computation")
  results <- results[ok]
  prior <- data.frame(Feature = names(results), Block = rep(NA_character_, length(results)),
                      mu_0 = vapply(results, function(p) p$prior$mu_0[[1L]], numeric(1), USE.NAMES = FALSE),
                      lambda_0 = rep(lambda_0, length(results)), stringsAsFactors = FALSE)
  structure(results, class = "bayesomics_posterior_set", log = build_log(outs), prior = prior,
            features = u$features, feature_column = u$column)
}

#' @noRd
#' @details `fit_kernel(kern = NULL)` of univariate data with a Feature column. Returns a
#'   `bayesomics_fit_set` identical to that of the Feature loop, or `NULL` when the fast path
#'   does not apply.
fit_univariate <- function(data, kern, mu_0, lambda_0, reml, pooled, pen_diag, verbose, max_iter,
                           factr, pgtol, track_trace, df_warn, incomplete) {
  if (!is.null(kern) || !is_flag(pooled) || !is_flag(reml) || !is.numeric(df_warn) ||
      length(df_warn) != 1 || is.na(df_warn) || length(mu_0) > 1) {
    return(NULL)
  }
  u <- univariate_cells(data)
  if (is.null(u)) return(NULL)
  nf <- length(u$features)
  check_loop_args(kern, lambda_0, mu_0, nf, fitting = TRUE)

  mu <- if (is.null(mu_0)) by_code(u$y, u$row_feature, nf, mean) else rep(mu_0, nf)
  var <- univariate_variance(u, mu, lambda_0, pooled, reml)
  irregular <- u$irregular | var$irregular
  cells_of <- cells_by_feature(u)
  template <- keRnel::white_noise_kernel(noise = 1)
  levels_group <- levels(factor(u$cell_group))
  note_univariate <- univariate_message()

  fits <- vector("list", nf)
  names(fits) <- u$features
  outs <- vector("list", nf)

  for (i in which(!irregular)) {
    closed <- univariate_closed_form(u, var, i, cells_of(i), pooled, df_warn, reml, template, levels_group)
    fits[[i]] <- closed$kernel
    outs[[i]] <- warning_records(u$features[i], c(note_univariate, closed$messages))
  }

  if (any(irregular)) {
    rest <- irregular_features(data, u, irregular)
    for (f in names(rest)) {
      i <- match(f, u$features)
      out <- run_logged(f, function(note) {
        fit_cell(rest[[f]], f, note, kern, mu_0, lambda_0, reml, pooled, pen_diag, verbose, max_iter,
                 factr, pgtol, track_trace, df_warn, incomplete)
      })
      if (!is.null(out$result)) fits[[i]] <- out$result
      outs[[i]] <- out
    }
  }

  warn_if_all_failed(fits, "kernel fit")
  fits <- fits[!vapply(fits, is.null, logical(1))]
  structure(fits, class = "bayesomics_fit_set", log = build_log(outs),
            table = white_noise_table(fits, pooled), features = u$features, feature_column = u$column)
}

#' @noRd
#' @details `fit_table()` of closed-form fits, built in one go.
white_noise_table <- function(fits, pooled) {
  if (!length(fits)) return(fit_table(fits))
  kernels <- if (pooled) unname(fits) else unlist(unname(fits), recursive = FALSE)
  tab <- data.frame(Feature = if (pooled) names(fits) else rep(names(fits), lengths(fits)),
                    Block = rep(NA_character_, length(kernels)), stringsAsFactors = FALSE)
  if (!pooled) tab$Group <- names(kernels)
  tab$noise <- vapply(kernels, white_noise_value, numeric(1), USE.NAMES = FALSE)
  tab$converged <- rep(NA, length(kernels))
  tab
}
