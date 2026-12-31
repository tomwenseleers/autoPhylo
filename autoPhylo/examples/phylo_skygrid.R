# Reconstruct a viral epidemic boom-and-bust wave via coalescent Skygrid REML
Ne_wave <- function(t) 4.0 + 45.0 * exp(-((t - 2.0)^2) / 0.9)
sim <- sim_skygrid_tree(
  n_tips = 120L, Ne_fun = Ne_wave,
  sampling_span = 3.0, seed = 42L
)

# 1st-order GMRF random-walk Skygrid (Fellner-Schall REML smoothing)
fit_rw1 <- phylo_skygrid(sim$tree, n_grid = 25L, order = 1L)
fit_rw1

# Compare with 2nd-order GMRF smoothing (curvature penalty)
fit_rw2 <- phylo_skygrid(sim$tree, n_grid = 25L, order = 2L)
c(edf_rw1 = round(fit_rw1$edf, 2), edf_rw2 = round(fit_rw2$edf, 2),
  tau_rw1 = round(fit_rw1$tau, 2), tau_rw2 = round(fit_rw2$tau, 2))

# Evaluate 95% confidence-band coverage of the true epidemic trajectory Ne(t)
true_Ne <- Ne_wave(fit_rw1$grid_mid)
c(
  peak_true_Ne = round(max(true_Ne), 1),
  peak_est_Ne = round(max(fit_rw1$Ne), 1),
  ci95_coverage = round(mean(fit_rw1$Ne_lower <= true_Ne & true_Ne <= fit_rw1$Ne_upper), 2)
)
