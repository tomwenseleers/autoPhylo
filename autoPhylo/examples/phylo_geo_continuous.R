# Heavy-tailed Relaxed Random Walk (RRW) continuous outbreak phylogeography
Sigma_true <- matrix(c(1.2, 0.5, 0.5, 0.9), nrow = 2L)
sim <- sim_continuous_geo(
  n_tips = 160L, Sigma_true = Sigma_true,
  nu_true = 3.0, seed = 42L
)

# Fit heavy-tailed Student-t RRW (nu = 3) vs. homogeneous Brownian motion (nu = Inf)
fit_rrw <- phylo_geo_continuous(sim$tree, sim$coords, nu = 3.0, max_iter = 35L)
fit_bm <- phylo_geo_continuous(sim$tree, sim$coords, nu = Inf, max_iter = 35L)
fit_rrw

# Estimated 2-D diffusion covariance matrix and root spatial coordinates
round(fit_rrw$Sigma, 2)
round(fit_rrw$root_coords, 2)

# Ancestral internal-node accuracy (RRW vs. Brownian motion RMSE) & jump-branch detection
int_idx <- (length(sim$tree$tip.label) + 1L):nrow(sim$all_coords)
c(
  rmse_rrw = round(sqrt(mean((fit_rrw$ancestral_coords[int_idx, ] - sim$all_coords[int_idx, ])^2)), 3),
  rmse_bm  = round(sqrt(mean((fit_bm$ancestral_coords[int_idx, ] - sim$all_coords[int_idx, ])^2)), 3),
  branch_scale_cor = round(cor(log(fit_rrw$branch_scales), log(sim$tau_true)), 2)
)
