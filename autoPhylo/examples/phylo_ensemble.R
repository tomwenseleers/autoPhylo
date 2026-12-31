# Propagate phylogenetic tree uncertainty across a bootstrap/posterior tree ensemble
set.seed(42L)
base_sim <- sim_skygrid_tree(n_tips = 100L, sampling_span = 3.0, seed = 42L)

# Emulate an ensemble of 6 candidate dated trees (e.g. from fast ML bootstrap)
tree_ensemble <- lapply(seq_len(6L), function(b) {
  tr <- base_sim$tree
  tr$edge.length <- tr$edge.length * exp(rnorm(length(tr$edge.length), 0, 0.10))
  tr
})

# Fit Skygrid to each tree and extract recent & mid-epidemic log(Ne) + SE
fit_one <- function(tr) phylo_skygrid(tr, n_grid = 16L, order = 1L)
extract_ne <- function(f) {
  idx <- c(1L, 8L)
  list(
    est = setNames(f$log_Ne[idx], c("logNe_recent", "logNe_mid")),
    se  = setNames(f$se_log_Ne[idx], c("logNe_recent", "logNe_mid"))
  )
}

# 1. Uniform bootstrap Rubin's rules combining within-tree SE and between-tree SD
ens_unif <- phylo_ensemble(tree_ensemble, fun = fit_one, extract = extract_ne,
                           weighting = "uniform")
ens_unif

# 2. Log-likelihood / Laplace-evidence-weighted ensemble summary
ens_evid <- phylo_ensemble(tree_ensemble, fun = fit_one, extract = extract_ne,
                           weighting = "evidence")
ens_evid
