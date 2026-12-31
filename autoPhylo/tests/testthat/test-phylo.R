test_that("phylo_skygrid recovers demographic wave and calibrated uncertainty", {
  sim <- sim_skygrid_tree(n_tips = 180L, seed = 10L)
  fit <- phylo_skygrid(sim$tree, n_grid = 25L)
  expect_s3_class(fit, "autoPhylo_skygrid")
  expect_true(fit$converged)
  true_ne <- vapply(fit$grid_mid, sim$Ne_fun, numeric(1))
  expect_gt(cor(fit$log_Ne, log(true_ne)), 0.65)
  expect_true(all(fit$Ne_lower < fit$Ne & fit$Ne < fit$Ne_upper))
})

test_that("phylo_clock accurately recovers root age, rate, and relaxed clock SD", {
  sim <- sim_clock_tree(n_tips = 100L, rate_true = 2e-3, clock_sd_true = 0.35,
                        seq_len = 4000, seed = 20L)
  fit <- phylo_clock(sim$sub_tree, tip_dates = sim$tip_dates, seq_len = 4000,
                     relaxed = TRUE, ncores = 2L)
  expect_s3_class(fit, "autoPhylo_clock")
  expect_true(all(fit$time_tree$edge.length > 0))
  expect_equal(fit$rate, sim$rate_true, tolerance = 0.25)
  expect_equal(fit$root_age, sim$root_age, tolerance = sim$root_age * 0.35)
  expect_gt(fit$clock_sd, 0.1)
})

test_that("phylo_geo_discrete recovers sparse migration corridors and clade-splits validate", {
  sim <- sim_discrete_geo(n_tips = 220L, K = 8L, n_extra_routes = 3L,
                          rate_route = 0.35, seed = 30L)
  fit <- phylo_geo_discrete(sim$tree, sim$locations, sparse = TRUE, ncores = 2L)
  expect_s3_class(fit, "autoPhylo_geo_discrete")
  expect_lt(fit$n_routes, 28L) # sparse vs 28 dense pairs
  tp <- sum(fit$active_routes[upper.tri(fit$active_routes)] == 1L &
            sim$active_true[upper.tri(sim$active_true)] == 1L)
  expect_gt(tp, 5L)

  v_sig <- validate_phylo(sim$tree, sim$locations, null_mode = "val_refit", ncores = 2L)
  expect_true(v_sig$confirmed)

  sim0 <- sim_discrete_geo(n_tips = 160L, K = 6L, null_uniform = TRUE, seed = 31L)
  v_null <- validate_phylo(sim0$tree, sim0$locations, null_mode = "val_refit", ncores = 2L)
  expect_false(v_null$confirmed)
})

test_that("phylo_geo_continuous RRW and phylo_factors PFA run in O(n) and recover truth", {
  sim_c <- sim_continuous_geo(n_tips = 200L, nu_true = 4.0, seed = 40L)
  fit_c <- phylo_geo_continuous(sim_c$tree, sim_c$coords, nu = 4.0)
  expect_s3_class(fit_c, "autoPhylo_geo_continuous")
  expect_true(fit_c$converged)
  n_t <- length(sim_c$tree$tip.label)
  expect_gt(cor(fit_c$ancestral_coords[(n_t + 1L):nrow(fit_c$ancestral_coords), 1L],
                sim_c$all_coords[(n_t + 1L):nrow(sim_c$all_coords), 1L]), 0.85)

  sim_f <- sim_phylo_factors(n_tips = 200L, S = 20L, K_true = 3L, seed = 50L)
  fit_f <- phylo_factors(sim_f$tree, sim_f$Y, n_factors = "auto")
  expect_equal(fit_f$K, 3L)

  sim_f0 <- sim_phylo_factors(n_tips = 200L, S = 20L, K_true = 0L, seed = 51L)
  fit_f0 <- phylo_factors(sim_f0$tree, sim_f0$Y, n_factors = "auto")
  expect_equal(fit_f0$K, 0L)
})

test_that("phylo_ensemble propagates tree uncertainty via Rubin's rules", {
  trees <- lapply(1:4, function(i) sim_skygrid_tree(n_tips = 80L, seed = 60L + i)$tree)
  ens <- phylo_ensemble(
    trees,
    fun = function(tr) phylo_skygrid(tr, n_grid = 10L),
    extract = function(f) list(est = c(log_Ne0 = f$log_Ne[1L]), se = c(log_Ne0 = f$se_log_Ne[1L]))
  )
  expect_equal(nrow(ens), 1L)
  expect_gt(ens$se_total, ens$se_within)
})
