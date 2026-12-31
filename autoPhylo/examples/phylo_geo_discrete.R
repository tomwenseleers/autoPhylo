# Sparse viral migration-network discovery across 6 geographic regions (fast L0 BSSVS)
sim <- sim_discrete_geo(
  n_tips = 200L, K = 6L, n_extra_routes = 2L,
  rate_route = 0.20, seed = 17L
)
regions <- c("North", "South", "East", "West", "Central", "Coastal")
loc_named <- setNames(regions[match(sim$locations, paste0("L", 1:6))], names(sim$locations))
true_adj <- sim$active_true
dimnames(true_adj) <- list(regions, regions)

# Fit Fisher-calibrated L0 sparse CTMC vs. dense equal-support CTMC
fit_sp <- phylo_geo_discrete(sim$tree, loc_named, sparse = TRUE, penalty = "bic", ncores = 1L)
fit_dn <- phylo_geo_discrete(sim$tree, loc_named, sparse = FALSE, ncores = 1L)
fit_sp

# Corridor recovery accuracy and BIC improvement over the dense CTMC
true_adj <- true_adj[fit_sp$states, fit_sp$states]
ut <- upper.tri(true_adj)
tp <- sum(fit_sp$active_routes[ut] == 1L & true_adj[ut] == 1L)
fp <- sum(fit_sp$active_routes[ut] == 1L & true_adj[ut] == 0L)
c(
  true_routes = sum(true_adj[ut]),
  selected_routes = fit_sp$n_routes,
  TP = tp, FP = fp,
  delta_bic = round(fit_dn$bic - fit_sp$bic, 1)
)

# Ancestral geographic posterior probabilities at the shallowest internal nodes
round(tail(fit_sp$ancestral_probs, 4L), 3)
