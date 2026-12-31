# Clade-disjoint Universal Inference validation of discrete viral migration corridors

# 1. Structured outbreak spreading along sparse regional corridors
sim_struct <- sim_discrete_geo(
  n_tips = 320L, K = 8L, n_extra_routes = 1L,
  rate_route = 0.55, null_uniform = FALSE, seed = 42L
)

# Exact composite-null Universal Inference e-value on strictly disjoint clades
val_ui <- validate_phylo(
  sim_struct$tree, sim_struct$locations,
  null_mode = "val_refit", alpha = 0.05, ncores = 1L
)
unlist(val_ui[c("log_e", "p_value", "confirmed", "n_train", "n_val")])

# Prior-matched train-refit out-of-sample clade likelihood ratio
val_tr <- validate_phylo(
  sim_struct$tree, sim_struct$locations,
  null_mode = "train_refit", alpha = 0.05, ncores = 1L
)
unlist(val_tr[c("log_e", "p_value", "confirmed")])

# 2. Panmictic uniform-rate null check (no preferential corridors -> not confirmed)
sim_null <- sim_discrete_geo(
  n_tips = 240L, K = 8L, rate_route = 0.55,
  null_uniform = TRUE, seed = 42L
)
val_null <- validate_phylo(
  sim_null$tree, sim_null$locations,
  null_mode = "val_refit", alpha = 0.05, ncores = 1L
)
unlist(val_null[c("log_e", "p_value", "confirmed")])
