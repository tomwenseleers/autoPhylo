# Unified simulation suite across all five autoPhylo phylogenetic workflows

# 1. Heterochronous coalescent epidemic wave (for phylo_skygrid)
s_sky <- sim_skygrid_tree(n_tips = 60L, sampling_span = 3.0, seed = 1L)
c(tips = length(s_sky$tree$tip.label), root_age = round(s_sky$root_age, 2))

# 2. Relaxed UCLN molecular clock substitution tree (for phylo_clock)
s_clk <- sim_clock_tree(n_tips = 60L, rate_true = 2e-3, clock_sd_true = 0.35, seed = 2L)
c(date_range = round(range(s_clk$tip_dates), 2),
  mean_branch_rate = signif(mean(s_clk$branch_rates), 3))

# 3. Sparse discrete CTMC phylogeography across 6 regions (for phylo_geo_discrete)
s_disc <- sim_discrete_geo(tree = s_sky$tree, K = 6L, n_extra_routes = 2L, seed = 3L)
table(s_disc$locations)

# 4. Heavy-tailed Student-t RRW continuous spatial dispersal (for phylo_geo_continuous)
s_cont <- sim_continuous_geo(tree = s_sky$tree, nu_true = 4.0, seed = 4L)
head(round(s_cont$coords, 2), 4L)

# 5. Low-rank multivariate evolutionary traits (for phylo_factors)
s_pfa <- sim_phylo_factors(tree = s_sky$tree, S = 12L, K_true = 2L, seed = 5L)
dim(s_pfa$Y)
