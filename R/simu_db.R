#' @noRd
check_positive_integer <- function(x, name, min = 1) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x < min || x != round(x)) {
    stop("'", name, "' must be a single ", if (min == 0) "non-negative" else "positive", " integer.", call. = FALSE)
  }
}

#' @noRd
validate_simu_db_common <- function(nb_feature, nb_position, nb_input, nb_group, range_output,
                                     var_sample, var_sample_strictly_positive = FALSE) {
  check_positive_integer(nb_feature, "nb_feature")
  check_positive_integer(nb_position, "nb_position")
  check_positive_integer(nb_input, "nb_input", min = 0)
  check_positive_integer(nb_group, "nb_group")
  if (!is.numeric(range_output) || length(range_output) != 2 || range_output[1] > range_output[2]) {
    stop("'range_output' must be a numeric vector of length 2 with range_output[1] <= range_output[2].",
         call. = FALSE)
  }
  if (var_sample_strictly_positive) {
    if (!is.numeric(var_sample) || length(var_sample) != 1 || var_sample <= 0) {
      stop("'var_sample' must be a single positive number.", call. = FALSE)
    }
  } else if (!is.numeric(var_sample) || length(var_sample) != 1 || var_sample < 0) {
    stop("'var_sample' must be a single non-negative number.", call. = FALSE)
  }
}

#' Names of the input columns: none, `Input`, or `Input_1`, `Input_2`, ...
#' @noRd
simu_input_names <- function(nb_input) {
  if (nb_input == 0) character(0) else if (nb_input == 1) "Input" else paste0("Input_", seq_len(nb_input))
}

#' One range per input: a vector of length 2 (shared) or a list with one such vector per input
#' @noRd
resolve_range_input <- function(range_input, nb_input) {
  if (nb_input == 0) return(list())
  ranges <- if (is.list(range_input)) {
    if (length(range_input) != nb_input) {
      stop("'range_input' as a list must have one element per input (", nb_input, ").", call. = FALSE)
    }
    range_input
  } else {
    rep(list(range_input), nb_input)
  }
  for (r in ranges) {
    if (!is.numeric(r) || length(r) != 2 || r[1] > r[2]) {
      stop("Each 'range_input' must be a numeric vector of length 2 with range_input[1] <= range_input[2].",
           call. = FALSE)
    }
  }
  ranges
}

#' @importFrom stats rnorm runif
#' @importFrom methods is

#' @noRd
#'
#' @details Draws one column of `nb_position` input values (continuous, or
#'   integer grid/sample), independently of any other input.
simu_db_kernel_input_col <- function(nb_position, range_input, integer_input, input_grid) {
  if (!integer_input) {
    return(runif(nb_position, range_input[1], range_input[2]))
  }
  low  <- as.integer(ceiling(range_input[1]))
  high <- as.integer(floor(range_input[2]))
  if (input_grid) {
    # Regular grid: nb_position evenly spaced integer values across [low, high]
    grid <- unique(round(seq(low, high, length.out = nb_position)))
    if (length(grid) < nb_position) {
      stop("Cannot generate ", nb_position, " distinct integers on a regular grid in [",
           low, ", ", high, "]; try a wider 'range_input'.", call. = FALSE)
    }
    return(as.numeric(sort(grid)))
  }
  # Random sampling without replacement from all integers in [low, high]
  pool <- seq(low, high)
  if (length(pool) < nb_position) {
    stop("'range_input' [", low, ", ", high, "] contains only ", length(pool),
         " distinct integer(s); cannot sample ", nb_position, " distinct values.", call. = FALSE)
  }
  as.numeric(sort(sample(pool, nb_position)))
}

#' Positions table: one row per position, one column per input
#' @noRd
simu_positions <- function(nb_position, nb_input, ranges, integer_input = FALSE, input_grid = FALSE) {
  if (nb_input == 0) return(data.frame(row.names = seq_len(nb_position)))
  cols <- lapply(ranges, function(r) simu_db_kernel_input_col(nb_position, r, integer_input, input_grid))
  stats::setNames(as.data.frame(cols), simu_input_names(nb_input))
}

#' @title Generate a Synthetic Dataset for BayesOmics
#'
#' @description
#' Simulate a basic complete training dataset.
#' Several flexible arguments allow adjustment of the number of features,
#' positions, inputs, groups and samples in each experiment.
#' The values of several parameters controlling the data generation process can be modified.
#'
#' @param nb_feature An integer, the number of features (independent analyses). All
#'   features share the same positions.
#' @param nb_position An integer, the number of positions (distinct input values) at which
#'   each feature is observed. Leave at its default (`NULL`, resolved to `5`, or `1` in
#'   univariate mode).
#' @param nb_input An integer, the number of input columns (`0` = no input, univariate mode).
#'   Defaults to `NULL`, resolved to `1` (a single column `Input`) or `0` in univariate mode.
#'   With `nb_input > 1` the columns are `Input_1`, `Input_2`, ...
#' @param nb_group An integer, indicating the number of groups/conditions.
#' @param nb_sample An integer, indicating the number of samples (replicates) per group.
#' @param range_output A 2-sized vector, indicating the range of values for output from which to
#'   pick a mean value for each (feature, position).
#' @param range_input Range from which the input values are drawn: a vector of length 2 applied
#'   to every input, or a list with one such vector per input. Ignored in univariate mode.
#' @param diff_group A number, indicating the mean difference between consecutive groups.
#' @param var_sample A number, the **variance** of the noise of each new sample (the standard
#'   deviation used is its square root, consistently with [simu_db_kernel()]).
#' @param univariate Logical. If `TRUE`, simulate a single position per feature and no input
#'   column (`nb_input = 0`, `nb_position = 1`) -- the format the univariate mode of
#'   [posterior_mean()] expects. Defaults to `FALSE`.
#'
#' @return A data frame with columns `Feature`, `Group`, `Sample`, the input column(s)
#'   (`Input`, or `Input_1`, `Input_2`, ...; none in univariate mode) and `Output`, one row
#'   per (feature, group, sample, position).
#' @export
#'
#' @examples
#' data <- simu_db()
#'
#' # Several features, two inputs:
#' data2 <- simu_db(nb_feature = 3, nb_input = 2)
#'
#' # Univariate mode: a single position per feature, no input column:
#' data_uni <- simu_db(univariate = TRUE)
simu_db <- function(
    nb_feature = 1,
    nb_position = NULL,
    nb_input = NULL,
    nb_group = 2,
    nb_sample = 5,
    range_output = c(0, 50),
    range_input = c(0, 50),
    diff_group = 3,
    var_sample = 2,
    univariate = FALSE) {

  if (!is.logical(univariate) || length(univariate) != 1 || is.na(univariate)) {
    stop("'univariate' must be a single TRUE/FALSE value.", call. = FALSE)
  }
  univariate <- univariate || (!is.null(nb_input) && identical(as.numeric(nb_input), 0))
  if (univariate) {
    if (!is.null(nb_input) && !identical(as.numeric(nb_input), 0)) {
      stop("'univariate = TRUE' has no input; leave 'nb_input' unset or set it to 0.", call. = FALSE)
    }
    if (!is.null(nb_position) && !identical(as.numeric(nb_position), 1)) {
      stop("Univariate mode requires 'nb_position = 1' (a single position per feature); ",
           "leave it unset or set it to 1.", call. = FALSE)
    }
    nb_input <- 0
    nb_position <- 1
  } else {
    if (is.null(nb_input)) nb_input <- 1
    if (is.null(nb_position)) nb_position <- 5
  }

  validate_simu_db_common(nb_feature, nb_position, nb_input, nb_group, range_output, var_sample)
  check_positive_integer(nb_sample, "nb_sample")
  if (!is.numeric(diff_group) || length(diff_group) != 1) {
    stop("'diff_group' must be a single number.", call. = FALSE)
  }
  ranges <- resolve_range_input(range_input, nb_input)

  positions   <- simu_positions(nb_position, nb_input, ranges)
  base_output <- matrix(runif(nb_feature * nb_position, range_output[1], range_output[2]),
                        nrow = nb_feature, ncol = nb_position)

  # One row per (Feature, Group, Sample, position); position varies fastest.
  grid <- expand.grid(position = seq_len(nb_position), Sample = seq_len(nb_sample),
                      Group = seq_len(nb_group), feature = seq_len(nb_feature))
  db <- data.frame(Feature = paste0("Feature_", grid$feature), Group = grid$Group, Sample = grid$Sample,
                   stringsAsFactors = FALSE)
  for (nm in names(positions)) db[[nm]] <- positions[[nm]][grid$position]
  db$Output <- base_output[cbind(grid$feature, grid$position)] +
    diff_group * (grid$Group - 1) +  # Group 1 = reference (effect 0)
    rnorm(nrow(grid), 0, sqrt(var_sample))
  rownames(db) <- NULL
  db
}

#' @title Generate a Synthetic Dataset with Kernel-Structured Covariance
#'
#' @description
#' Simulate a complete training dataset, similar to \code{simu_db()}, but consistent
#' with the generative model underlying \code{\link{posterior_mean}}: for each
#' feature and group, the vector of Output values across the \code{nb_position}
#' positions is drawn jointly from a multivariate normal distribution whose
#' covariance is given by the kernel applied pairwise to the (shared) positions,
#' plus independent measurement noise. Each replicate is an independent draw
#' of that same distribution:
#' \deqn{y_n \mid \mu_g \sim \mathcal{N}(\mu_g,\ \Sigma_\theta + \sigma^2 I), \quad n = 1,\dots,N_g}
#' where \eqn{\Sigma_\theta} is the kernel matrix over the positions and
#' \eqn{\sigma^2} is \code{var_sample}. \eqn{\Sigma_\theta} is shared across every group.
#'
#' By default (\code{mu_random = FALSE}) the per-group mean \eqn{\mu_g} is a
#' constant baseline shifted by the corresponding element of \code{diff_group}.
#' Setting \code{mu_random = TRUE} instead draws \eqn{\mu_g} from the conjugate prior,
#' \eqn{\mu_g \sim \mathcal{N}(\mu_0,\ \Sigma_\theta/\lambda_0)} (plus the group shift)
#' -- useful for validating the posterior's frequentist coverage against the true \eqn{\mu_g}.
#'
#' @param nb_feature An integer, the number of features (independent analyses, same positions).
#' @param nb_position An integer, the number of positions at which each feature is observed.
#' @param nb_input An integer, the number of input columns (at least 1 here: a kernel needs
#'   an input). \code{1} gives a column \code{Input}, more give \code{Input_1}, \code{Input_2}, ....
#'   The kernel is evaluated on the \code{nb_position x nb_input} matrix of positions (isotropic
#'   by default, unless \code{kernel} is an \code{ard_kernel()} or similar).
#' @param nb_group An integer, indicating the number of groups/conditions.
#' @param nb_sample An integer or a vector of length \code{nb_group}. When a scalar,
#'   all groups receive the same number of replicates. When a vector, element \code{g}
#'   sets the number of replicates for group \code{g} independently, enabling unbalanced
#'   designs.
#' @param range_output A 2-element vector; its midpoint is used as the default baseline
#'   mean (\code{mu_0}) when \code{mu_0} is not supplied.
#' @param range_input Range from which the input values are drawn: a vector of length 2 applied
#'   to every input, or a list with one such vector per input. Each input is drawn
#'   independently. Ignored for the integer dimension when \code{integer_input = TRUE}.
#' @param diff_group A numeric scalar or a vector of length \code{nb_group}. When a
#'   scalar, group \code{g} receives a shift of \code{diff_group * (g - 1)} (linear
#'   dose-response, group 1 = reference). When a vector, element \code{g} is the absolute
#'   offset applied to group \code{g}, allowing arbitrary non-linear group contrasts.
#' @param var_sample A positive number, the variance of the independent measurement noise
#'   added on top of the kernel-induced covariance.
#' @param kernel A kernel object (from the keRnel package). Defaults to
#'   \code{variance_kernel(variance = 1) * se_kernel(length_scale = 1)} when
#'   \code{NULL}.
#' @param mu_random If \code{TRUE}, draw each group's mean vector from the conjugate prior
#'   \eqn{\mathcal{N}(\mu_0, \Sigma_\theta/\lambda_0)} instead of a deterministic constant
#'   baseline. Defaults to \code{FALSE}.
#' @param mu_0 Baseline mean shared by every position (deterministic case) or prior mean
#'   (\code{mu_random = TRUE}); defaults to the midpoint of \code{range_output}.
#' @param lambda_0 Prior precision scaling (only used when \code{mu_random = TRUE});
#'   must be a single positive number. Defaults to \code{1}.
#' @param pen_diag Jitter added to the diagonal of the kernel-induced covariance matrix
#'   for numerical stability. Defaults to \code{1e-6}.
#' @param group_labels A character or numeric vector of length \code{nb_group} providing
#'   custom labels for the \code{Group} column. Defaults to \code{NULL}, which uses
#'   \code{"1"}, \code{"2"}, \ldots, \code{"nb_group"}.
#' @param integer_input Logical. If \code{TRUE}, input values are distinct integers drawn
#'   from \code{[ceiling(range_input[1]), floor(range_input[2])]}. If \code{FALSE}
#'   (default), input values are continuous uniform draws. See also \code{input_grid}.
#' @param input_grid Logical. Only used when \code{integer_input = TRUE}. If \code{FALSE}
#'   (default), integers are sampled uniformly without replacement (random positions). If
#'   \code{TRUE}, integers are placed on a regular grid of \code{nb_position} evenly spaced
#'   values across the integer range (deterministic layout).
#'
#' @return A data frame with columns \code{Feature}, \code{Group}, \code{Sample}, the input
#'   column(s) and \code{Output}. Two attributes are attached, both data frames:
#'   \describe{
#'     \item{\code{mu_true}}{One row per (Feature, Group, position): columns \code{Feature},
#'       \code{Group}, the input column(s) and \code{mu} (the true mean).}
#'     \item{\code{base_input}}{The positions: one row per position, one column per input.}
#'   }
#' @export
#'
#' @examples
#' # Default kernel (variance = 1, length_scale = 1):
#' data <- simu_db_kernel()
#'
#' # Custom kernel:
#' ker <- keRnel::variance_kernel(variance = 2) * keRnel::se_kernel(length_scale = 3)
#' data <- simu_db_kernel(kernel = ker)
#'
#' # Unbalanced design: 3 replicates for group 1, 15 for group 2:
#' data <- simu_db_kernel(nb_sample = c(3, 15))
#'
#' # Arbitrary group contrasts (non-linear dose-response):
#' data <- simu_db_kernel(nb_group = 4, diff_group = c(0, 5, 5, 10))
#'
#' # Custom group labels:
#' data <- simu_db_kernel(nb_group = 2, group_labels = c("Control", "Treatment"))
#'
#' # Integer inputs on a regular grid:
#' data <- simu_db_kernel(nb_position = 10, integer_input = TRUE, input_grid = TRUE,
#'                        range_input = c(0, 100))
#'
#' # Two inputs, one range each, isotropic kernel:
#' data <- simu_db_kernel(nb_input = 2, range_input = list(c(0, 10), c(0, 100)))
simu_db_kernel <- function(
    nb_feature = 1,
    nb_position = 5,
    nb_input = 1,
    nb_group = 2,
    nb_sample = 5,
    range_output = c(0, 50),
    range_input = c(0, 50),
    diff_group = 3,
    var_sample = 2,
    kernel = NULL,
    mu_random = FALSE,
    mu_0 = NULL,
    lambda_0 = 1,
    pen_diag = 1e-6,
    group_labels = NULL,
    integer_input = FALSE,
    input_grid = FALSE) {

  # === Validation of common scalar parameters ===
  validate_simu_db_common(nb_feature, nb_position, nb_input, nb_group, range_output, var_sample,
                           var_sample_strictly_positive = TRUE)
  if (nb_input < 1) {
    stop("'nb_input' must be at least 1: the kernel is evaluated on the input values.", call. = FALSE)
  }
  ranges <- resolve_range_input(range_input, nb_input)

  # nb_sample: scalar (same for all groups) or vector (one value per group)
  if (!is.numeric(nb_sample) || any(!is.finite(nb_sample)) ||
      any(nb_sample < 1) || any(nb_sample != round(nb_sample))) {
    stop("'nb_sample' must be a positive integer or a vector of positive integers.", call. = FALSE)
  }
  if (length(nb_sample) == 1) {
    nb_sample <- rep(as.integer(nb_sample), nb_group)
  } else if (length(nb_sample) == nb_group) {
    nb_sample <- as.integer(nb_sample)
  } else {
    stop("'nb_sample' must be a scalar or a vector of length 'nb_group'.", call. = FALSE)
  }

  # diff_group: scalar -> linear dose-response; vector -> explicit per-group offsets
  if (!is.numeric(diff_group) || any(!is.finite(diff_group))) {
    stop("'diff_group' must be a numeric scalar or a vector of length 'nb_group'.", call. = FALSE)
  }
  if (length(diff_group) == 1) {
    diff_group <- diff_group * (seq_len(nb_group) - 1)
  } else if (length(diff_group) == nb_group) {
    diff_group <- as.numeric(diff_group)
  } else {
    stop("'diff_group' must be a scalar or a vector of length 'nb_group'.", call. = FALSE)
  }

  # kernel: NULL -> default variance_kernel(1) * se_kernel(1)
  if (is.null(kernel)) {
    kernel <- keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 1)
  } else if (!inherits(kernel, "kernel")) {
    stop("'kernel' must be a valid kernel object from the keRnel package (inheriting from 'kernel').",
         call. = FALSE)
  }

  if (!is.numeric(pen_diag) || length(pen_diag) != 1 || pen_diag < 0) {
    stop("'pen_diag' must be a single non-negative number.", call. = FALSE)
  }
  if (!is.logical(mu_random) || length(mu_random) != 1 || is.na(mu_random)) {
    stop("'mu_random' must be a single TRUE/FALSE value.", call. = FALSE)
  }
  if (mu_random && (!is.numeric(lambda_0) || length(lambda_0) != 1 || lambda_0 <= 0)) {
    stop("'lambda_0' must be a single positive number when mu_random = TRUE.", call. = FALSE)
  }
  if (!is.logical(integer_input) || length(integer_input) != 1 || is.na(integer_input)) {
    stop("'integer_input' must be a single TRUE/FALSE value.", call. = FALSE)
  }
  if (!is.logical(input_grid) || length(input_grid) != 1 || is.na(input_grid)) {
    stop("'input_grid' must be a single TRUE/FALSE value.", call. = FALSE)
  }

  # group_labels: NULL -> "1", "2", ...; otherwise must be unique and of length nb_group
  if (is.null(group_labels)) {
    labels <- as.character(seq_len(nb_group))
  } else {
    if (length(group_labels) != nb_group) {
      stop("'group_labels' must have length 'nb_group'.", call. = FALSE)
    }
    if (any(duplicated(as.character(group_labels)))) {
      stop("'group_labels' must contain unique values.", call. = FALSE)
    }
    labels <- as.character(group_labels)
  }

  # === Positions: shared by every feature and group, so the kernel matrix is the same ===
  positions <- simu_positions(nb_position, nb_input, ranges, integer_input, input_grid)
  input_names <- names(positions)

  # === Kernel matrix ===
  Sigma_theta <- keRnel::evaluate(kernel, as.matrix(positions), as.matrix(positions))

  # Per-replicate observation covariance: kernel structure + independent measurement noise
  Sigma_obs <- chol_inv_jitter_diag(Sigma_theta + var_sample * diag(nb_position), pen_diag)
  L_obs     <- t(base::chol(Sigma_obs))

  mu_0_val <- if (is.null(mu_0)) mean(range_output) else mu_0
  if (mu_random) {
    L_prior <- t(base::chol(chol_inv_jitter_diag(Sigma_theta / lambda_0, pen_diag)))
  }

  # === Simulate one block of rows per (feature, group) ===
  features <- paste0("Feature_", seq_len(nb_feature))
  blocks <- vector("list", nb_feature * nb_group)
  means  <- vector("list", nb_feature * nb_group)
  k <- 0L
  for (f in seq_len(nb_feature)) for (g in seq_len(nb_group)) {
    k <- k + 1L
    mu_g <- if (mu_random) {
      as.vector(mu_0_val + L_prior %*% rnorm(nb_position))
    } else {
      rep(mu_0_val, nb_position)
    } + diff_group[g]

    ns <- nb_sample[g]
    y  <- unlist(lapply(seq_len(ns), function(s) mu_g + as.vector(L_obs %*% rnorm(nb_position))))
    blk <- data.frame(Feature = features[f], Group = labels[g],
                      Sample = rep(seq_len(ns), each = nb_position), stringsAsFactors = FALSE)
    for (nm in input_names) blk[[nm]] <- rep(positions[[nm]], ns)
    blk$Output <- y
    blocks[[k]] <- blk

    mu_row <- data.frame(Feature = features[f], Group = labels[g], stringsAsFactors = FALSE)
    means[[k]] <- cbind(mu_row[rep(1, nb_position), , drop = FALSE], positions, mu = mu_g)
  }

  result <- do.call(rbind, blocks)
  rownames(result) <- NULL
  mu_true <- do.call(rbind, means)
  rownames(mu_true) <- NULL
  attr(result, "mu_true")    <- mu_true
  attr(result, "base_input") <- positions
  result
}

#' @noRd
chol_inv_jitter_diag <- function(mat, pen_diag, max_tries = 20, warn_ratio = 100) {
  jitter_until_pd(mat, pen_diag, function(m) { chol(m); m },
                  max_tries, warn_ratio, label = "chol_inv_jitter_diag")
}
