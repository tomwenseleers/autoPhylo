# Linear-time automatic-rank Phylogenetic Factor Analysis (PFA) of 16 species traits
sim <- sim_phylo_factors(n_tips = 150L, S = 16L, K_true = 3L, seed = 42L)
Y <- sim$Y
colnames(Y) <- paste0("MorphTrait", sprintf("%02d", seq_len(ncol(Y))))

# Exact O(n S) independent contrasts + automatic BIC evolutionary factor selection
fit <- phylo_factors(sim$tree, Y, n_factors = "auto", max_factors = 6L, standardize = TRUE)
fit

# Inspect BIC rank-selection curve across candidate factor dimensions K = 0..6
round(fit$bic_path, 1)

# Top trait loadings on the discovered evolutionary axes
round(fit$loadings[1:6, , drop = FALSE], 2)

# Correlation between estimated and ground-truth evolutionary trait covariance
cor(as.numeric(fit$Sigma_evolutionary), as.numeric(sim$Sigma_true))

# Estimated ancestral trait means at the root
round(head(fit$root_mean, 5L), 2)
