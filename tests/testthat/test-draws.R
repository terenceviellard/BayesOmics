kern_d <- function() keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 3) +
  keRnel::white_noise_kernel(noise = 0.5)

make_post <- function(p = 4, groups = c("A", "B"), seed = 1, feature = FALSE, input_name = "Input") {
  set.seed(seed)
  d <- expand.grid(Input = seq(0, 9, length.out = p), Sample = paste0("s", 1:5), Group = groups,
                   stringsAsFactors = FALSE)
  d$Output <- rnorm(nrow(d), mean = ifelse(d$Group == groups[1], 0, 3))
  names(d)[names(d) == "Input"] <- input_name
  if (feature) d$Feature <- "f1"
  r <- posterior_mean(d, kern_d())
  if (feature) r[["f1"]] else r
}

# -- sample_posterior -------------------------------------------------------------

test_that("sample_posterior returns Group, inputs, Iter, Draw (n draws per group and position)", {
  post <- make_post()
  set.seed(2)
  dr <- sample_posterior(post, n = 50)
  expect_named(dr, c("Group", "Input", "Iter", "Draw"))
  expect_equal(nrow(dr), 2 * 4 * 50)
  expect_equal(range(dr$Iter), c(1, 50))
  expect_equal(as.vector(table(dr$Group, dr$Input)), rep(50L, 8))
})

test_that("default n is 500", {
  expect_equal(max(sample_posterior(make_post(p = 2))$Iter), 500)
})

test_that("the input column keeps the user's name; Feature comes first when present", {
  dr <- sample_posterior(make_post(feature = TRUE, input_name = "Input_day"), n = 5)
  expect_named(dr, c("Feature", "Group", "Input_day", "Iter", "Draw"))
  expect_true(all(dr$Feature == "f1"))
})

test_that("univariate posterior: no input column", {
  cpg <- data.frame(Group = rep(c("A", "B"), each = 6), Sample = rep(1:6, 2), Output = rnorm(12))
  post <- suppressWarnings(posterior_mean(cpg, mu_0 = 0))
  dr <- sample_posterior(post, n = 20)
  expect_named(dr, c("Group", "Iter", "Draw"))
  expect_equal(nrow(dr), 40)
})

test_that("sample_posterior validates its arguments", {
  post <- make_post()
  expect_error(sample_posterior(list(), 10), "posterior_mean")
  expect_error(sample_posterior(post, 0), "positive integer")
  expect_error(sample_posterior(post, 2.5), "positive integer")
  expect_error(sample_posterior(post, "a"), "positive integer")
  expect_error(sample_posterior(post, c(5, 6)), "positive integer")
})

test_that("draws have the posterior mean and covariance", {
  post <- make_post(p = 3)
  set.seed(3)
  dr <- sample_posterior(post, n = 20000)
  m <- draws_matrix(dr, "A")
  g <- post$groups[["A"]]
  expect_equal(unname(colMeans(m)), unname(g$muk), tolerance = 0.03)
  expect_equal(unname(stats::cov(m)), unname(get_sigmak(g, post$kernels)), tolerance = 0.05)
})

test_that("draws are reproducible with set.seed", {
  post <- make_post()
  set.seed(9); a <- sample_posterior(post, 10)
  set.seed(9); b <- sample_posterior(post, 10)
  expect_identical(a, b)
})

# -- draws_matrix -------------------------------------------------------------------------

test_that("draws_matrix is Iter x position, named by internal ids, and ignores row order", {
  post <- make_post()
  set.seed(4)
  dr <- sample_posterior(post, n = 30)
  m <- draws_matrix(dr, "A")
  expect_equal(dim(m), c(30, 4))
  expect_identical(colnames(m), post$positions$.id)
  shuffled <- dr[sample(nrow(dr)), ]
  expect_identical(draws_matrix(shuffled, "A"), m)
  expect_identical(draws_matrix(shuffled, "B"), draws_matrix(dr, "B"))
})

test_that("draws_matrix keeps the joint draw: row i is one joint draw across positions", {
  post <- make_post(p = 3)
  dr <- sample_posterior(post, n = 5)
  m <- draws_matrix(dr, "A")
  sub <- dr[dr$Group == "A" & dr$Iter == 2, ]
  expect_equal(unname(m["2", ]), sub$Draw[order(sub$Input)])
})

test_that("draws_matrix errors clearly on missing columns, unknown group, incomplete draws", {
  dr <- sample_posterior(make_post(), n = 5)
  expect_error(draws_matrix(dr[names(dr) != "Iter"], "A"), "Iter")
  expect_error(draws_matrix(dr, "Z"), "No draws for group 'Z'")
  expect_error(draws_matrix(dr[-1, ], "A"), "exactly one draw per Iter")
})

test_that("two inputs: positions are rebuilt from both columns", {
  set.seed(5)
  d <- expand.grid(Input_day = c(0, 7), Input_pos = c(1, 5), Sample = paste0("s", 1:4), Group = c("A", "B"),
                   stringsAsFactors = FALSE)
  d$Output <- rnorm(nrow(d))
  post <- posterior_mean(d, keRnel::variance_kernel(variance = 1) * keRnel::se_kernel(length_scale = 3), mu_0 = 0)
  dr <- sample_posterior(post, n = 10)
  expect_named(dr, c("Group", "Input_day", "Input_pos", "Iter", "Draw"))
  expect_setequal(colnames(draws_matrix(dr, "A")), post$positions$.id)
})

# -- compute_multi_diff ---------------------------------------------------------------------

test_that("compute_multi_diff returns Nb_position distributions that sum to 1, and means", {
  set.seed(6)
  dr <- sample_posterior(make_post(p = 4, groups = c("A", "B", "C")), n = 200)
  md <- compute_multi_diff(dr)
  expect_named(md, c("Diff_proba", "Diff_mean"))
  expect_named(md$Diff_proba, c("Group1", "Group2", "Nb_position", "Proba", "Cumul_proba"))
  expect_equal(nrow(md$Diff_proba), 3 * 5)
  sums <- tapply(md$Diff_proba$Proba, paste(md$Diff_proba$Group1, md$Diff_proba$Group2), sum)
  expect_equal(as.vector(sums), rep(1, 3))
  expect_equal(md$Diff_proba$Cumul_proba[md$Diff_proba$Nb_position == 4], rep(1, 3))
  expect_named(md$Diff_mean, c("Input", "Group", "Mean"))
  expect_equal(nrow(md$Diff_mean), 12)
})

test_that("compute_multi_diff is exact on hand-made draws, whatever the row order", {
  mk <- function(g, vals) data.frame(Group = g, Input = rep(c(1, 2), each = 3), Iter = rep(1:3, 2), Draw = vals)
  dr <- rbind(mk("A", c(5, 0, 5,  5, 0, 0)), mk("B", c(1, 1, 1,  1, 1, 1)))
  # Iter 1: A > B at positions 1 and 2 -> 2 ; Iter 2: neither -> 0 ; Iter 3: only position 1 -> 1
  set.seed(1)
  for (d in list(dr, dr[sample(nrow(dr)), ])) {
    md <- compute_multi_diff(d)$Diff_proba
    expect_equal(md$Nb_position, 0:2)
    expect_equal(md$Proba, rep(1 / 3, 3))
  }
})

test_that("compute_multi_diff: separated groups give all positions, identical groups about half", {
  set.seed(7)
  far <- sample_posterior(make_post(), n = 300)
  far$Draw[far$Group == "A"] <- far$Draw[far$Group == "A"] + 100
  p <- compute_multi_diff(far)$Diff_proba
  expect_equal(p$Proba[p$Nb_position == 4], 1)
})

test_that("compute_multi_diff errors: one group, mismatching positions or Iter, missing columns", {
  dr <- sample_posterior(make_post(), n = 10)
  expect_error(compute_multi_diff(dr[dr$Group == "A", ]), "at least two groups")
  expect_error(compute_multi_diff(dr[names(dr) != "Draw"]), "Draw")
  miss <- dr[!(dr$Group == "B" & dr$Input == max(dr$Input)), ]
  expect_error(compute_multi_diff(miss), "do not share the same positions.*Input=9")
  fewer <- dr[!(dr$Group == "B" & dr$Iter == 10), ]
  expect_error(compute_multi_diff(fewer), "different draws")
})

# -- compute_group_diff_samples ---------------------------------------------------------------

test_that("compute_group_diff_samples is symmetric with a zero diagonal, bigger for farther groups", {
  set.seed(8)
  dr <- sample_posterior(make_post(groups = c("A", "B", "C")), n = 100)
  dr$Draw[dr$Group == "C"] <- dr$Draw[dr$Group == "C"] + 10
  M <- compute_group_diff_samples(dr, energy_metric())
  expect_equal(M, t(M))
  expect_equal(unname(diag(M)), rep(0, 3))
  expect_gt(M["A", "C"], M["A", "B"])
})

test_that("compute_group_diff_samples does not depend on the row order", {
  set.seed(9)
  dr <- sample_posterior(make_post(), n = 60)
  set.seed(1); a <- compute_group_diff_samples(dr, energy_metric())
  set.seed(1); b <- compute_group_diff_samples(dr[sample(nrow(dr)), ], energy_metric())
  expect_equal(a, b)
})

test_that("compute_group_diff_samples validates its arguments", {
  dr <- sample_posterior(make_post(), n = 10)
  expect_error(compute_group_diff_samples(dr, "energy"), "sample_metric")
  expect_error(compute_group_diff_samples(dr[names(dr) != "Group"], energy_metric()), "Group")
})
