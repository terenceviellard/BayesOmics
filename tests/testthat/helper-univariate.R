# Data and snapshot shared by test-reference_univariate.R and
# fixtures/make_reference_univariate.R: both must compute exactly the same thing.

# Feature names are deliberately not in alphabetical order and rows are shuffled.
univariate_data <- function() {
  set.seed(2026)
  one <- function(feature, n, shift = 0, sd = 1) {
    d <- do.call(rbind, lapply(seq_along(n), function(i) {
      data.frame(Feature = feature, Group = names(n)[i], Sample = seq_len(n[[i]]),
                 Output = stats::rnorm(n[[i]], (i - 1) * shift, sd), stringsAsFactors = FALSE)
    }))
    d
  }
  cases <- c(
    lapply(1:8, function(i) one(paste0("two_", 21 - i), c(A = 6, B = 6), shift = i / 4)),
    lapply(1:4, function(i) one(paste0("unbalanced_", i), c(A = 3 + i, B = 9), sd = i)),
    lapply(1:4, function(i) one(paste0("three_", i), c(A = 5, B = 4, C = 7), shift = 1)),
    list(one("single_replicate", c(A = 1, B = 1)),
         one("group_missing", c(A = 5)),
         one("only_B_C", c(B = 4, C = 4)))
  )
  constant <- one("constant", c(A = 4, B = 4))
  constant$Output <- 2.5
  d <- do.call(rbind, c(cases[1:5], list(constant), cases[-(1:5)]))
  d <- d[sample(nrow(d)), ]
  rownames(d) <- NULL
  d
}

univariate_block_data <- function() {
  set.seed(2027)
  d <- expand.grid(Sample = 1:5, Group = c("A", "B"), Block = c("b2", "b1", "b3"),
                   Feature = c("z", "a"), stringsAsFactors = FALSE)
  d$Output <- stats::rnorm(nrow(d))
  d <- d[!(d$Block == "b3" & d$Sample > 3), ]      # fewer replicates in one Block
  d$Output[d$Feature == "a" & d$Block == "b1"] <- 1 # one constant Block: fails alone
  d <- d[sample(nrow(d)), ]
  rownames(d) <- NULL
  d
}

# Kernel objects are reduced to their class and hyperparameters; the kernel matrices are
# sorted by name (their order in the list carries no meaning).
plain_result <- function(x) {
  if (inherits(x, "kernel")) {
    return(list(kernel = class(x), hp = keRnel::get_trainable_params(x)))
  }
  if (!is.list(x) || is.data.frame(x)) return(x)
  a <- attributes(x)
  y <- lapply(unclass(x), plain_result)
  attributes(y) <- a
  if (!is.null(y[["kernels"]])) y[["kernels"]] <- y[["kernels"]][sort(names(y[["kernels"]]))]
  y
}

# Everything that a univariate analysis returns, for every variant that is frozen.
univariate_snapshot <- function() {
  quiet <- function(expr) suppressWarnings(suppressMessages(expr))
  d <- univariate_data()
  blocks <- univariate_block_data()
  single <- d[d$Feature == "three_1", names(d) != "Feature"]
  noise <- keRnel::white_noise_kernel(noise = 0.5)
  per_group <- lapply(c(A = 0.5, B = 1, C = 2), function(v) keRnel::white_noise_kernel(noise = v))

  downstream <- function(post) {
    set.seed(99)
    draws <- quiet(sample_posterior(post, n = 40))
    list(draws = draws,
         diff = quiet(group_diff(post)),
         ovl = quiet(group_diff(post, ovl_metric())),
         multi = quiet(compute_multi_diff(draws)))
  }
  posts <- quiet(list(
    default = posterior_mean(d),
    by_group = posterior_mean(d, pooled = FALSE),
    reml = posterior_mean(d, reml = TRUE),
    mu0 = posterior_mean(d, mu_0 = 0.3, lambda_0 = 2),
    kernel = posterior_mean(d, noise),
    blocks = posterior_mean(blocks),
    single = posterior_mean(single)
  ))
  fits <- quiet(list(
    pooled = fit_kernel(d),
    by_group = fit_kernel(d, pooled = FALSE),
    reml = fit_kernel(d, reml = TRUE),
    blocks = fit_kernel(blocks),
    single = fit_kernel(single)
  ))
  chained <- quiet(list(
    from_fit = posterior_mean(d, fits$pooled),
    from_block_fit = posterior_mean(blocks, fits$blocks),
    per_group_kernel = posterior_mean(single, per_group)
  ))
  list(posterior = plain_result(c(posts, chained)),
       fit = plain_result(fits),
       downstream = plain_result(lapply(posts[c("default", "by_group", "blocks", "single")], downstream)))
}
