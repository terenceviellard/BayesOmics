kern_b <- function() make_kernel() + keRnel::white_noise_kernel(noise = 0.5)

## Two Features, six positions each, split in two Blocks of three positions.
blocked <- function(nb_feature = 2, nb_sample = 6, seed = 1) {
  set.seed(seed)
  d <- simu_db(nb_feature = nb_feature, nb_position = 6, nb_group = 2, nb_sample = nb_sample)
  d$Block <- NA_character_
  for (f in unique(d$Feature)) {
    i <- d$Feature == f
    cut <- sort(unique(d$Input[i]))[3]
    d$Block[i] <- ifelse(d$Input[i] <= cut, "exon1", "exon2")
  }
  d
}
cell <- function(d, f, b) {
  x <- d[d$Feature == f & d$Block == b, ]
  x$Feature <- NULL; x$Block <- NULL
  x
}
no_feature <- function(d, f = "Feature_1") { x <- d[d$Feature == f, ]; x$Feature <- NULL; x }

# -- concatenation of the Blocks of one Feature ----------------------------------------------------------

test_that("the posterior of a Feature with Blocks is the concatenation of the posteriors of its Blocks", {
  d <- blocked()
  p <- posterior_mean(d, kern_b())[["Feature_1"]]
  expect_s3_class(p, "bayesomics_posterior")
  expect_identical(p$blocks, c("exon1", "exon2"))
  expect_equal(nrow(p$positions), 6)
  for (b in c("exon1", "exon2")) {
    alone <- posterior_mean(cell(d, "Feature_1", b), kern_b())
    for (g in c("1", "2")) {
      ids <- names(p$groups[[g]]$muk)[p$groups[[g]]$blocks == b]
      expect_equal(unname(p$groups[[g]]$muk[ids]), unname(alone$groups[[g]]$muk))
      expect_equal(unname(get_sigmak(p$groups[[g]], p$kernels)[ids, ids]),
                   unname(get_sigmak(alone$groups[[g]], alone$kernels)))
    }
  }
})

test_that("the covariance is block-diagonal: exactly zero between Blocks", {
  p <- posterior_mean(blocked(), kern_b())[["Feature_1"]]
  g <- p$groups[["1"]]
  S <- get_sigmak(g, p$kernels)
  same <- outer(g$blocks[rownames(S)], g$blocks[colnames(S)], "==")
  expect_true(all(S[!same] == 0))
  expect_true(all(diag(S) > 0))
  expect_true(isSymmetric(S))
  expect_true(all(eigen(S, only.values = TRUE)$values > 0))
})

test_that("positions are named '<block> / <id>', carry the Block and a readable label", {
  p <- posterior_mean(blocked(), kern_b())[["Feature_2"]]
  expect_true(all(grepl("^exon[12] / input=", p$positions$.id)))
  expect_identical(p$positions$block, rep(c("exon1", "exon2"), each = 3))
  expect_true(all(grepl("^exon[12] / Input=", p$positions$label)))
  expect_named(p$positions, c(".id", "block", "input", "label"))
  expect_setequal(names(p$groups[["1"]]$muk), p$positions$.id)
})

test_that("mu_0 = NULL is the mean of each Block and prior is reported per Feature and Block", {
  d <- blocked()
  post <- posterior_mean(d, kern_b())
  pr <- post$prior
  expect_equal(nrow(pr), 4)
  expect_identical(pr$Block, rep(c("exon1", "exon2"), 2))
  expect_equal(pr$mu_0[1], mean(d$Output[d$Feature == "Feature_1" & d$Block == "exon1"]))
  expect_equal(pr$mu_0[2], mean(d$Output[d$Feature == "Feature_1" & d$Block == "exon2"]))
  expect_false(isTRUE(all.equal(pr$mu_0[1], pr$mu_0[2])))
})

test_that("Blocks may have different numbers of replicates: each Block has its own scale and n_obs", {
  d <- blocked()
  d <- d[!(d$Block == "exon2" & d$Group == "1" & d$Sample == 6), ]
  p <- posterior_mean(d, kern_b())[["Feature_1"]]
  g <- p$groups[["1"]]
  expect_equal(g$n_obs, c(exon1 = 6, exon2 = 5))
  expect_equal(g$scale, c(exon1 = 7, exon2 = 6))
  alone <- posterior_mean(cell(d, "Feature_1", "exon2"), kern_b())
  ids <- names(g$muk)[g$blocks == "exon2"]
  expect_equal(unname(get_sigmak(g, p$kernels)[ids, ids]), unname(get_sigmak(alone$groups[["1"]], alone$kernels)))
  expect_output(print(p), "5-6 replicate")
})

test_that("a group may be absent from a Block", {
  d <- blocked()
  d <- d[!(d$Block == "exon2" & d$Group == "2"), ]
  p <- posterior_mean(d, kern_b())[["Feature_1"]]
  expect_length(p$groups[["1"]]$muk, 6)
  expect_length(p$groups[["2"]]$muk, 3)
  expect_equal(nrow(get_sigmak(p$groups[["2"]], p$kernels)), 3)
})

test_that("Blocks that share the same input values keep separate kernels and positions", {
  d <- blocked()
  d$Input[d$Block == "exon2"] <- d$Input[d$Block == "exon1"][seq_len(sum(d$Block == "exon2"))]
  p <- posterior_mean(d, fit_kernel(d, kern_b()))[["Feature_1"]]
  expect_equal(nrow(p$positions), 6)
  expect_false(anyDuplicated(p$positions$.id) > 0)
  expect_length(p$kernels, 2)
})

test_that("univariate Blocks: each Block is one position named by the Block", {
  set.seed(2)
  d <- data.frame(Block = rep(c("b1", "b2"), each = 12), Group = rep(rep(c("A", "B"), each = 6), 2),
                  Sample = rep(1:6, 4), Output = rnorm(24))
  p <- suppressWarnings(posterior_mean(d))
  expect_identical(p$positions$label, c("b1", "b2"))
  expect_identical(names(p$groups[["A"]]$muk), c("b1 / constant", "b2 / constant"))
})

# -- Block without Feature --------------------------------------------------------------------------------------

test_that("a Block column without Feature gives one concatenated posterior with its log", {
  d1 <- no_feature(blocked())
  p <- posterior_mean(d1, kern_b())
  expect_s3_class(p, "bayesomics_posterior")
  expect_null(p$feature)
  expect_identical(p$blocks, c("exon1", "exon2"))
  expect_s3_class(p$log, "data.frame")
  expect_equal(nrow(p$log), 0)
  expect_equal(unclass(p$groups[["1"]]$muk), unclass(posterior_mean(blocked(), kern_b())[["Feature_1"]]$groups[["1"]]$muk))
  expect_output(print(p), "log: empty")
})

test_that("every Block failing without Feature is an error with the first message", {
  d1 <- no_feature(blocked()); d1$Output <- 1
  expect_error(posterior_mean(d1), "Every Block failed")
})

test_that("a Block with a missing value is an error, not a Block called NA", {
  d1 <- no_feature(blocked()); d1$Block[1] <- NA
  expect_error(posterior_mean(d1, kern_b()), "Block")
  d <- blocked(); d$Block[1] <- NA
  expect_error(posterior_mean(d, kern_b()), "Missing values.*Block")
})

# -- failures --------------------------------------------------------------------------------------------------

test_that("a failing Block is logged with its Block and the others are assembled", {
  d <- blocked()
  d <- d[!(d$Feature == "Feature_1" & d$Block == "exon2" & d$Group == "1" & d$Sample == 1 &
             d$Input == max(d$Input[d$Feature == "Feature_1"])), ]
  post <- posterior_mean(d, kern_b())
  lg <- post$log
  expect_equal(nrow(lg), 1)
  expect_identical(c(lg$Feature, lg$Block, lg$type), c("Feature_1", "exon2", "error"))
  expect_match(lg$message, "Incomplete replicates")
  p <- post[["Feature_1"]]
  expect_identical(p$blocks, "exon1")
  expect_equal(nrow(p$positions), 3)
  expect_identical(post[["Feature_2"]]$blocks, c("exon1", "exon2"))
  out <- capture.output(print(post))
  expect_true(any(grepl("Feature_1 .*1 block\\(s\\) failed", out)))
})

test_that("a Feature whose every Block fails is absent, as a Feature that fails", {
  d <- blocked(); d$Output[d$Feature == "Feature_1"] <- 1
  post <- posterior_mean(d)
  expect_named(post, "Feature_2")
  expect_equal(sum(post$log$Feature == "Feature_1" & post$log$type == "error"), 2)
  expect_true(all(post$log$Block[post$log$Feature == "Feature_1"] %in% c("exon1", "exon2")))
  expect_true(any(grepl("Feature_1 .*failed", capture.output(print(post)))))
})

test_that("mu_0 per position is refused with several Blocks", {
  expect_error(posterior_mean(blocked(), kern_b(), mu_0 = rep(1, 3)), "mu_0")
  expect_error(fit_kernel(no_feature(blocked()), kern_b(), mu_0 = rep(1, 3)), "mu_0")
})

# -- fit_kernel with Blocks -----------------------------------------------------------------------------------------

test_that("fit_kernel fits one kernel per Block, equal to the fit of that Block alone", {
  d <- blocked()
  fit <- fit_kernel(d, kern_b())
  fb <- fit[["Feature_1"]]
  expect_s3_class(fb, "bayesomics_block_kernels")
  expect_named(unclass(fb), c("exon1", "exon2"))
  alone <- fit_kernel(cell(d, "Feature_1", "exon2"), kern_b())
  expect_equal(keRnel::get_free_params(unclass(fb)[["exon2"]]), keRnel::get_free_params(alone))
  tab <- fit$table
  expect_equal(nrow(tab), 4)
  expect_identical(tab$Block, rep(c("exon1", "exon2"), 2))
  expect_false(isTRUE(all.equal(tab$variance[1], tab$variance[2])))
})

test_that("posterior_mean(data, fit) uses each Block's own kernel", {
  d <- blocked()
  fit <- fit_kernel(d, kern_b())
  p <- posterior_mean(d, fit)[["Feature_1"]]
  alone <- posterior_mean(cell(d, "Feature_1", "exon2"), unclass(fit[["Feature_1"]])[["exon2"]])
  g <- p$groups[["1"]]
  ids <- names(g$muk)[g$blocks == "exon2"]
  expect_equal(unname(get_sigmak(g, p$kernels)[ids, ids]), unname(get_sigmak(alone$groups[["1"]], alone$kernels)))
})

test_that("Block without Feature: fit_kernel gives block kernels with a table and a log, usable in posterior_mean", {
  d1 <- no_feature(blocked())
  fb <- fit_kernel(d1, kern_b())
  expect_s3_class(fb, "bayesomics_block_kernels")
  expect_identical(fb$table$Block, c("exon1", "exon2"))
  expect_false("Feature" %in% names(capture.output(print(fb))))
  expect_s3_class(fb$log, "data.frame")
  expect_s3_class(posterior_mean(d1, fb), "bayesomics_posterior")
  expect_output(print(fb), "2 Block\\(s\\) fitted")
  expect_error(posterior_mean(cell(blocked(), "Feature_1", "exon1"), fb), "no fitted kernel for this Block")
})

test_that("a failed Block fit has no kernel: its posterior is logged, the other Blocks go on", {
  d1 <- no_feature(blocked())
  d1 <- d1[!(d1$Block == "exon2" & d1$Group == "1" & d1$Sample == 1 & d1$Input == max(d1$Input)), ]
  fb <- fit_kernel(d1, kern_b())
  expect_named(unclass(fb), "exon1")
  expect_equal(fb$log$Block, "exon2")
  d2 <- d1[d1$Block == "exon1" | !(d1$Group == "1" & d1$Sample == 1), ]
  p <- posterior_mean(d2, fb)
  expect_identical(p$blocks, "exon1")
  expect_match(p$log$message, "no fitted kernel for this Block")
})

# -- draws ----------------------------------------------------------------------------------------------------------

test_that("sample_posterior with Blocks adds the Block column, in the user's spelling, after Feature", {
  d <- blocked(); names(d)[names(d) == "Block"] <- "block"
  post <- posterior_mean(d, kern_b())
  dr <- sample_posterior(post[["Feature_1"]], 10)
  expect_named(dr, c("Feature", "block", "Group", "Input", "Iter", "Draw"))
  expect_equal(nrow(dr), 10 * 6 * 2)
  expect_identical(sort(unique(dr$block)), c("exon1", "exon2"))
  expect_named(sample_posterior(posterior_mean(no_feature(blocked()), kern_b()), 5),
               c("Block", "Group", "Input", "Iter", "Draw"))
})

test_that("draws reproduce the posterior: block means, and independence between Blocks", {
  p <- posterior_mean(blocked(), kern_b())[["Feature_1"]]
  set.seed(9)
  dr <- sample_posterior(p, 4000)
  g1 <- dr[dr$Group == "1", ]
  m <- tapply(g1$Draw, list(g1$Input, g1$Block), mean)
  muk <- p$groups[["1"]]$muk
  pos <- p$positions
  for (i in seq_len(nrow(pos))) {
    sd_i <- sqrt(get_sigmak(p$groups[["1"]], p$kernels)[pos$.id[i], pos$.id[i]])
    mean_i <- mean(g1$Draw[g1$Block == pos$block[i] & g1$Input == pos$input[i]])
    expect_lt(abs(mean_i - unname(muk[pos$.id[i]])), 4 * sd_i / sqrt(4000))
  }
  a <- g1$Draw[g1$Block == "exon1" & g1$Input == pos$input[1]]
  b <- g1$Draw[g1$Block == "exon2" & g1$Input == pos$input[4]]
  expect_lt(abs(stats::cor(a, b)), 0.06)
})

# -- distances on a concatenated posterior ------------------------------------------------------------------------------

test_that("group_diff on a concatenated posterior: the squared Wasserstein is the sum over Blocks", {
  d <- blocked()
  p <- posterior_mean(d, kern_b())[["Feature_1"]]
  w <- compute_group_diff(p, wasserstein_metric())["1", "2"]
  parts <- vapply(c("exon1", "exon2"), function(b) {
    a <- posterior_mean(cell(d, "Feature_1", b), kern_b())
    compute_group_diff(a, wasserstein_metric())["1", "2"]
  }, 0)
  expect_equal(w^2, sum(parts^2), tolerance = 1e-8)
})

# -- print --------------------------------------------------------------------------------------------------------------------

test_that("print of a posterior set with Blocks has a blocks column", {
  out <- capture.output(print(posterior_mean(blocked(), kern_b())))
  expect_true(any(grepl("blocks positions replicates status", out)))
  expect_true(any(grepl("Feature_1 +2 +6 +6 / 6 +ok", out)))
})

test_that("print of a concatenated posterior names the Blocks and labels positions with them", {
  p <- posterior_mean(blocked(), kern_b())[["Feature_1"]]
  out <- capture.output(print(p))
  expect_match(out[1], "Feature Feature_1, 2 Blocks")
  expect_true(any(grepl("exon1 / Input=", out)))
})

# -- reading draws with Blocks: positions, matrices, comparisons ------------------------------------------------

block_draws <- function(n = 60, block_name = "Block") {
  p <- posterior_mean(blocked(), kern_b())[["Feature_1"]]
  set.seed(4)
  d <- sample_posterior(p, n)
  names(d)[names(d) == "Block"] <- block_name
  d$Feature <- NULL
  d
}

test_that("draw_positions / draw_row_ids give the ids of the posterior, ordered by Block then input", {
  post <- posterior_mean(blocked(), kern_b())[["Feature_1"]]
  d <- sample_posterior(post, 5)
  pos <- BayesOmics:::draw_positions(d)
  expect_equal(pos$.id, post$positions$.id)
  expect_equal(pos$label, post$positions$label)
  expect_setequal(BayesOmics:::draw_row_ids(d), post$positions$.id)
  expect_equal(BayesOmics:::draw_row_ids(d)[1], post$positions$.id[1])
})

test_that("draws_matrix and paired_draws work per position with Blocks, whatever the row order", {
  d <- block_draws()
  m <- BayesOmics:::draws_matrix(d, "1")
  expect_equal(dim(m), c(60, 6))
  set.seed(1)
  sh <- d[sample(nrow(d)), ]
  expect_equal(BayesOmics:::draws_matrix(sh, "1"), m)
  pr <- BayesOmics:::paired_draws(d, "1", "2")
  expect_equal(colnames(pr$m1), colnames(pr$m2))
})

test_that("the same input value in two Blocks is two positions", {
  d <- data.frame(Block = rep(c("a", "b"), each = 4), Group = "G", Input = rep(rep(c(1, 2), each = 2), 2),
                  Iter = rep(1:2, 4), Draw = rnorm(8))
  expect_equal(nrow(BayesOmics:::draw_positions(d)), 4)
  expect_equal(BayesOmics:::draw_positions(d)$label, c("a / Input=1", "a / Input=2", "b / Input=1", "b / Input=2"))
})

test_that("compute_multi_diff counts over every position of every Block and keeps Block in the means", {
  d <- block_draws()
  md <- compute_multi_diff(d)
  expect_equal(md$Diff_proba$Nb_position, 0:6)
  expect_true("Block" %in% names(md$Diff_mean))
  expect_equal(nrow(md$Diff_mean), 6 * 2)
})

# -- plots with Blocks ------------------------------------------------------------------------------------------------

test_that("position = label or list naming the Block selects one position; a bare value matching two is an error", {
  d <- block_draws()
  pd <- BayesOmics:::prepare_plot_draws(d)
  lab <- BayesOmics:::draw_positions(pd)$label
  expect_identical(BayesOmics:::resolve_position(pd, lab[4])$label, lab[4])
  v <- BayesOmics:::draw_positions(pd)$Input[4]
  expect_identical(BayesOmics:::resolve_position(pd, list(Block = "exon2", Input = v))$label, lab[4])
  expect_error(BayesOmics:::resolve_position(pd, list(block = "exon1")), "matches 3 positions")
  expect_error(BayesOmics:::resolve_position(pd, list(Block = "nope")), "No position matches")
  expect_error(BayesOmics:::resolve_position(pd, list(Blok = "exon1")), "Unknown input.*Blok.*Block, Input")
  expect_identical(BayesOmics:::resolve_position(pd, v)$label, lab[4])
})

test_that("a Block column is found whatever its case in plots", {
  d <- block_draws(block_name = "block")
  pd <- BayesOmics:::prepare_plot_draws(d)
  expect_equal(nrow(BayesOmics:::resolve_position(pd, NULL)), 1)
  expect_s3_class(plot_distrib(d, "1", "2", position = list(block = "exon2", Input = BayesOmics:::draw_positions(pd)$Input[4])), "ggplot")
})

test_that("plot_distrib, heatmap and overlap work at a position of a Block", {
  d <- block_draws()
  lab <- BayesOmics:::draw_positions(d)$label[5]
  expect_s3_class(plot_distrib(d, "1", "2", position = lab), "ggplot")
  expect_match(plot_group_overlap_heatmap(d, position = lab)$labels$title, "exon2 / Input=")
  expect_s3_class(plot_posterior_overlap(d, "1", "2", position = lab), "ggplot")
  expect_length(plot_distrib_each_pair(d, position = lab), 1)
})

test_that("plot_posterior_mean: one panel per Block, input on the x-axis", {
  gg <- plot_posterior_mean(block_draws())
  expect_s3_class(gg$facet, "FacetWrap")
  expect_equal(nrow(gg$data), 6 * 2)
  expect_identical(gg$labels$x, "Input")
  expect_no_error(print(gg))
  expect_no_error(print(plot_multi_diff(compute_multi_diff(block_draws()))))
})

test_that("univariate Blocks: positions are the Blocks and plots still work", {
  set.seed(3)
  d <- data.frame(Block = rep(c("b1", "b2", "b3"), each = 40), Group = rep(rep(c("A", "B"), each = 20), 3),
                  Iter = rep(1:20, 6), Draw = rnorm(120))
  pos <- BayesOmics:::draw_positions(d)
  expect_identical(pos$label, c("b1", "b2", "b3"))
  expect_identical(pos$.id, c("b1 / constant", "b2 / constant", "b3 / constant"))
  expect_s3_class(plot_distrib(d, "A", "B", position = "b2"), "ggplot")
  expect_error(plot_distrib(d, "A", "B", position = 2), "no input column")
  expect_s3_class(plot_posterior_mean(d)$facet, "FacetWrap")
})

test_that("end to end with Features and Blocks: posterior -> draws -> plots, one Feature at a time", {
  post <- posterior_mean(blocked(), fit_kernel(blocked(), kern_b()))
  dr <- sample_posterior(post[["Feature_2"]], 50)
  expect_s3_class(plot_distrib(dr, position = BayesOmics:::draw_positions(dr)$label[2]), "ggplot")  # two groups
})
