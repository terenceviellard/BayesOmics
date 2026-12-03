library(methods)

# Prevent plotting tests from opening a real graphics device (Rplots.pdf)
# during devtools::test()/R CMD check.
grDevices::pdf(NULL)

# -- Kernel ------------------------------------------------------------------

# hp = c(variance, length_scale), matching the old make_kernel()'s
# c(variance_se, length_scale_se) positional convention.
make_kernel <- function(hp = c(1.0, 1.0)) {
  keRnel::variance_kernel(variance = hp[1]) * keRnel::se_kernel(length_scale = hp[2])
}

# -- Data ---------------------------------------------------------------------

make_data <- function(nb_id = 5, nb_group = 2, nb_sample = 1, seed = 42) {
  set.seed(seed)
  simu_db(nb_position = nb_id, nb_group = nb_group, nb_sample = nb_sample)
}

# -- Posteriors ---------------------------------------------------------------

make_posteriors <- function(nb_id = 5, nb_group = 2, seed = 42) {
  # One analysis (the Feature loop has its own tests): the posterior of the single Feature.
  data <- make_data(nb_id = nb_id, nb_group = nb_group, seed = seed)
  posterior_mean(data, make_kernel())[[1]]
}

# -- sample_distrib (for plot_distrib) ----------------------------------------

make_sample_distrib <- function(groups = c("G1", "G2"),
                                ids    = c("ID_1", "ID_2"),
                                n      = 200,
                                seed   = 1) {
  set.seed(seed)
  do.call(rbind, lapply(seq_along(groups), function(gi) {
    g <- groups[gi]
    do.call(rbind, lapply(ids, function(id) {
      data.frame(
        ID      = id,
        Group   = g,
        Sample  = stats::rnorm(n, mean = gi * 3),
        stringsAsFactors = FALSE
      )
    }))
  }))
}

# -- Hand-crafted posterior list (posterior_mean() output format) -------
# Format: list(kernels = <named list of matrices keyed by Input value strings>,
#              groups  = <named list per group with muk, kernel_key, scale>)

make_simple_results <- function(n_groups = 2, n_ids = 2) {
  groups   <- paste0("g", seq_len(n_groups))
  ids      <- paste0("ID_", seq_len(n_ids))
  inputs   <- seq_len(n_ids) * 1.0
  kern_mat <- diag(n_ids)
  dimnames(kern_mat) <- list(ids, ids)

  list(
    kernels = list(k = kern_mat),
    groups  = stats::setNames(
      lapply(seq_len(n_groups), function(g) {
        list(
          muk         = stats::setNames(seq_len(n_ids) * g * 1.0, ids),
          kernel_key  = "k",
          scale       = 1
        )
      }),
      groups
    )
  )
}

# -- multi_diff (for plot_multi_diff / compute_multi_diff dispatch tests) -----

make_multi_diff <- function(nb_id = 5, nb_group = 3, n = 300, seed = 42) {
  data      <- make_data(nb_id = nb_id, nb_group = nb_group, nb_sample = 5, seed = seed)
  posterior <- posterior_mean(data, make_kernel())
  draws     <- sample_posterior(posterior, n = n)
  compute_multi_diff(draws)
}

# -- Custom posterior list from explicit (muk, sigma) pairs per group ---------
# groups_spec: named list, each element = list(
#   muk   = named numeric vector,
#   sigma = the RAW kernel matrix (rows/cols in the same order as names(muk)),
#   scale = optional divisor applied to `sigma` to get the posterior covariance
#           (defaults to 1, i.e. sigma IS the posterior covariance).
# )
# Groups whose `sigma` matrices are numerically equal are assigned the SAME
# kernel_key (mirroring posterior_mean()'s deduplication-by-Input-set),
# so that scale-only differences between groups exercise the c != 1 branch of
# calculate_group_overlaps() while still sharing one raw kernel matrix. Groups
# with genuinely different `sigma` values get distinct keys, which is what
# triggers calculate_group_overlaps()'s "different kernel_key" error.

make_custom_results <- function(groups_spec) {
  kernels <- list()
  groups  <- list()
  for (gname in names(groups_spec)) {
    spec   <- groups_spec[[gname]]
    ids    <- names(spec$muk)
    inputs <- seq_along(ids) * 1.0
    raw    <- spec$sigma
    scale  <- if (!is.null(spec$scale)) spec$scale else 1

    key <- NULL
    for (existing_key in names(kernels)) {
      existing <- kernels[[existing_key]]
      if (identical(dim(existing), dim(raw)) && identical(rownames(existing), ids) &&
          isTRUE(all.equal(unname(existing), unname(raw)))) {
        key <- existing_key
        break
      }
    }
    if (is.null(key)) {
      key  <- paste0("k", length(kernels) + 1)
      kmat <- raw
      dimnames(kmat) <- list(ids, ids)
      kernels[[key]] <- kmat
    }

    groups[[gname]] <- list(
      muk         = spec$muk,
      kernel_key  = key,
      scale       = scale
    )
  }
  list(kernels = kernels, groups = groups)
}

# -- Draws in the sample_posterior() format (Group, Input, Iter, Draw) ---------

# One group's draws from a matrix (n_iter x n_positions): Input = 1..n_positions.
draws_from_matrix <- function(group, mat) {
  p <- ncol(mat); n <- nrow(mat)
  data.frame(Group = group, Input = rep(seq_len(p), each = n), Iter = rep(seq_len(n), times = p),
             Draw = as.vector(mat), stringsAsFactors = FALSE)
}

# Independent normal draws for several groups (group i has mean means[i]).
make_draws <- function(groups = c("G1", "G2"), n_pos = 2, n = 100, means = 3 * seq_along(groups), seed = 1) {
  set.seed(seed)
  do.call(rbind, lapply(seq_along(groups), function(i) {
    draws_from_matrix(groups[i], matrix(stats::rnorm(n * n_pos, means[i]), n, n_pos))
  }))
}

# A real posterior in which group B lacks the last position (Input = 9).
make_new_post_missing_position <- function() {
  set.seed(1)
  d <- expand.grid(Input = c(0, 3, 6, 9), Sample = paste0("s", 1:4), Group = c("A", "B"), stringsAsFactors = FALSE)
  d$Output <- rnorm(nrow(d))
  d <- d[!(d$Group == "B" & d$Input == 9), ]
  posterior_mean(d, make_kernel() + keRnel::white_noise_kernel(noise = 0.5))
}
