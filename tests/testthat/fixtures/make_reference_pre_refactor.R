# Valeurs de reference du code AVANT la refonte Feature/.id (tag git `pre-feature-refactor`).
# A lancer depuis la racine du package, sur le tag : git checkout pre-feature-refactor
#   Rscript tests/testthat/fixtures/make_reference_pre_refactor.R
# Ecrit : tests/testthat/fixtures/reference_pre_refactor.rds (donnees d'entree a l'ancien format + sorties).
# Usage : les etapes 3 a 6 recalculent les memes quantites avec le nouveau code (donnees converties) et comparent.
# NB : `fixed_kernel` ne depend pas de REML ; `closed_form` (kern = NULL) et `fit_kernel` sont REML : NON comparables apres l'etape 2.
suppressMessages({devtools::load_all(".", quiet = TRUE); library(keRnel)})
ref <- list(meta = list(commit = system("git rev-parse --short HEAD", intern = TRUE), date = as.character(Sys.Date())))

set.seed(101); d_multi <- simu_db(nb_id = 6, nb_group = 3, nb_sample = 8, nb_dim = 1)        # 1 entree, 6 positions
set.seed(102); d_uni   <- simu_db(nb_id = 1, nb_group = 2, nb_sample = 10, univariate = TRUE)  # univarie
set.seed(103); d_2d    <- simu_db(nb_id = 4, nb_group = 2, nb_sample = 6, nb_dim = 2)          # 2 entrees
ref$data <- list(multi = d_multi, uni = d_uni, two_d = d_2d)

kern <- variance_kernel(variance = 1) * se_kernel(length_scale = 10) + white_noise_kernel(noise = 0.5)
snapshot <- function(post) lapply(post$groups, function(g)
  list(muk = g$muk, scale = g$scale, sigma = get_sigmak(g, post$kernels)))

## 1. Postereure a noyau fixe (identique apres refonte, a ~1e-15)
fixed <- function(d) posterior_mean(d, kern, mu_0 = 0, lambda_0 = 1)
ref$fixed_kernel <- list(multi = snapshot(fixed(d_multi)), two_d = snapshot(fixed(d_2d)))
ref$fixed_kernel_obs_noise <- snapshot(posterior_mean(d_multi, kern, mu_0 = 0, lambda_0 = 1, obs_noise = 0.2))

## 2. Metriques (toutes), sur la postereure `multi` (3 groupes)
post <- fixed(d_multi)
metrics <- list(ovl = ovl_metric(), mahalanobis = mahalanobis_metric(), kl = kl_metric(), jeffreys = jeffreys_metric(),
                bhattacharyya = bhattacharyya_metric(), hellinger = hellinger_metric(), wasserstein = wasserstein_metric(),
                wass_norm = per_feature_metric(wasserstein_metric(), power = 0.5))
ref$metrics <- lapply(metrics, function(m) unclass(compute_group_diff(post, m)))

## 3. Tirages avec graine (comparables colonne a colonne apres renommage ID -> position, Sample -> Iter, valeur -> Draw)
set.seed(7); ref$draws <- sample_posterior(post, n = 50)
set.seed(8); ref$multi_diff <- compute_multi_diff(sample_posterior(post, n = 50))
ref$sample_metrics <- {
  set.seed(9); s <- sample_posterior(post, n = 100)
  list(energy = compute_group_diff_samples(s, energy_metric()), mmd = compute_group_diff_samples(s, mmd_metric()))
}

## 4. Forme fermee (kern = NULL) : REML, valeurs historiques seulement
ref$closed_form <- list(pooled = snapshot(posterior_mean(d_multi, mu_0 = 0)), unpooled = snapshot(posterior_mean(d_multi, mu_0 = 0, pooled = FALSE)))

## 5. Ajustement du noyau (REML) : valeurs historiques seulement
set.seed(104); ref$fit_kernel <- suppressWarnings(
  fit_kernel(kern, d_multi[d_multi$Group == unique(d_multi$Group)[1], ], prior_mean = 0, prior_cov = 0, group_col = "Group", verbose = TRUE))

saveRDS(ref, "tests/testthat/fixtures/reference_pre_refactor.rds")
cat("ecrit :", file.size("tests/testthat/fixtures/reference_pre_refactor.rds"), "octets ; commit", ref$meta$commit, "\n")
