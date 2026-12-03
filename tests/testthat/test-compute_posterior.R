# -- fit_block_posterior(): partition strategies -----------------------------

test_that("resolve_partition() resolves each strategy correctly", {
  skip("etape 6: partitions et blocs");
  ids <- paste0("ID_", 1:6)
  manual <- stats::setNames(rep(c("A", "B", "C"), 2), ids)
  expect_equal(unname(resolve_partition(partition_by_id(manual), ids)), unname(manual[ids]))

  expect_equal(unname(resolve_partition(NULL, ids)), rep("ALL", length(ids)))
  expect_equal(unname(resolve_partition(partition_dense(), ids)), rep("ALL", length(ids)))
  expect_equal(length(unique(resolve_partition(partition_diagonal(ids), ids))), length(ids))

  annot <- data.frame(ID = ids, Block = rep(c("X", "Y"), 3))
  res_annot <- resolve_partition(partition_from_annotation(annot), ids)
  expect_equal(unname(res_annot[annot$ID]), annot$Block)
})

test_that("resolve_partition() errors clearly on missing/ambiguous input", {
  skip("etape 6: partitions et blocs");
  ids <- paste0("ID_", 1:4)
  expect_error(resolve_partition(partition_by_id(c(ID_1 = "A")), ids), "missing")

  data_2d <- data.frame(
    ID = rep(ids, 2), Input_ID = rep(1:2, each = 4), Input = rnorm(8)
  )
  expect_error(resolve_partition(partition_by_range(n_bins = 2), ids, data_2d), "input_id")
  expect_error(resolve_partition(partition_dbscan(eps = 1, minPts = 3), ids), "not implemented")
})

# -- fit_block_posterior(): numerical equivalence with direct posterior_mean() --

test_that("fit_block_posterior() with nothing specified stays agnostic to the non-partitioned baseline", {
  skip("etape 6: partitions et blocs");
  data <- make_data(nb_id = 8, nb_group = 2, nb_sample = 5)
  data$Group <- as.character(data$Group)
  fit <- fit_block_posterior(data, partition_dense())
  direct <- posterior_mean(data)
  for (g in unique(data$Group)) {
    expect_equal(fit$block_results[["ALL"]]$groups[[g]]$muk, direct$groups[[g]]$muk)
  }
})

test_that("fit_block_posterior() pooled = FALSE matches posterior_mean() called directly per (Group, block)", {
  skip("etape 6: partitions et blocs");
  data <- make_data(nb_id = 9, nb_group = 2, nb_sample = 5)
  data$Group <- as.character(data$Group)
  ids <- unique(data$ID)
  partition <- partition_by_id(stats::setNames(rep(c("b1", "b2", "b3"), length.out = length(ids)), ids))
  fit <- fit_block_posterior(data, partition, kern = NULL, pooled = FALSE)

  for (g in unique(data$Group)) {
    for (b in fit$blocks) {
      ids_b <- names(fit$block_of_id)[fit$block_of_id == b]
      sub_direct <- data[data$ID %in% ids_b & data$Group == g, , drop = FALSE]
      if (nrow(sub_direct) == 0) next
      direct <- posterior_mean(sub_direct, kern = NULL, pooled = FALSE)
      from_wrapper <- fit$block_results[[paste(b, g, sep = "__")]]
      expect_equal(from_wrapper$groups[[g]]$muk[ids_b], direct$groups[[g]]$muk[ids_b])
    }
  }
})

test_that("fit_block_posterior() pooled = TRUE matches posterior_mean(pooled = TRUE) called directly per block", {
  skip("etape 6: partitions et blocs");
  data <- make_data(nb_id = 9, nb_group = 2, nb_sample = 5)
  data$Group <- as.character(data$Group)
  ids <- unique(data$ID)
  partition <- partition_by_id(stats::setNames(rep(c("b1", "b2"), length.out = length(ids)), ids))
  fit <- fit_block_posterior(data, partition, kern = NULL, pooled = TRUE)

  for (b in fit$blocks) {
    ids_b <- names(fit$block_of_id)[fit$block_of_id == b]
    sub_direct <- data[data$ID %in% ids_b, , drop = FALSE]
    direct <- posterior_mean(sub_direct, kern = NULL, pooled = TRUE)
    for (g in unique(sub_direct$Group)) {
      expect_equal(fit$block_results[[b]]$groups[[g]]$muk[ids_b], direct$groups[[g]]$muk[ids_b])
    }
  }
})

test_that("partition_diagonal() gives the same result as one posterior_mean() call per ID", {
  skip("etape 6: partitions et blocs");
  data <- make_data(nb_id = 5, nb_group = 2, nb_sample = 5)
  data$Group <- as.character(data$Group)
  ids <- unique(data$ID)
  fit <- fit_block_posterior(data, partition_diagonal(ids), kern = NULL, pooled = FALSE)

  id <- ids[1]; g <- unique(data$Group)[1]
  sub_direct <- data[data$ID == id & data$Group == g, , drop = FALSE]
  direct <- posterior_mean(sub_direct, kern = NULL, pooled = FALSE)
  from_wrapper <- fit$block_results[[paste(id, g, sep = "__")]]
  expect_equal(unname(from_wrapper$groups[[g]]$muk[id]), unname(direct$groups[[g]]$muk[id]))
})

test_that("fit_block_posterior() works with an un-coerced integer Group column (simu_db()'s raw output)", {
  skip("etape 6: partitions et blocs");
  data <- make_data(nb_id = 6, nb_group = 2, nb_sample = 5)
  expect_true(is.integer(data$Group) || is.numeric(data$Group))
  ids <- unique(data$ID)
  partition <- partition_by_id(stats::setNames(rep(c("b1", "b2"), length.out = length(ids)), ids))

  fit <- fit_block_posterior(data, partition, kern = NULL, pooled = FALSE)
  for (g in unique(data$Group)) {
    for (b in fit$blocks) {
      from_wrapper <- fit$block_results[[paste(b, g, sep = "__")]]
      expect_true(as.character(g) %in% names(from_wrapper$groups))
    }
  }
})

# -- fit_block_posterior(): downstream consumers -----------------------------

test_that("get_sigmak_block()/get_muk_block()/as_block_diag_matrix() reconstruct a valid block-diagonal covariance", {
  skip("etape 6: partitions et blocs");
  data <- make_data(nb_id = 8, nb_group = 2, nb_sample = 5)
  data$Group <- as.character(data$Group)
  ids <- unique(data$ID)
  partition <- partition_by_id(stats::setNames(rep(c("b1", "b2"), length.out = length(ids)), ids))
  fit <- fit_block_posterior(data, partition, kern = NULL, pooled = FALSE)

  g <- unique(data$Group)[1]
  Sigma_blocks <- get_sigmak_block(fit, g)
  muk <- get_muk_block(fit, g)
  expect_equal(length(muk), length(ids))
  expect_equal(sort(names(muk)), sort(ids))

  Sigma_dense <- as_block_diag_matrix(Sigma_blocks)
  expect_equal(dim(Sigma_dense), c(length(ids), length(ids)))
  n1 <- nrow(Sigma_blocks[[1]])
  n_total <- nrow(Sigma_dense)
  expect_true(all(Sigma_dense[1:n1, (n1 + 1):n_total] == 0))
  expect_true(all(diag(Sigma_dense) > 0))
})
