suppressPackageStartupMessages({
  library(autoPhylo)
  library(ape)
  library(ggplot2)
  library(patchwork)
})

out_dir <- "C:/Users/bherr/Documents/Github/autoPhylo/benchmarks"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== autoPhylo Benchmark 1: Adversarial 5-Module Validation & Coverage ===\n")

# ---------------------------------------------------------------------------
# Module 1: Coalescent Skygrid Demographic Wave (20 reps, n_tips = 200)
# ---------------------------------------------------------------------------
cat("\n--- Module 1: Coalescent Skygrid Wave Coverage (20 reps, n=200) ---\n")
Ne_wave <- function(t) 4.0 + 40.0 * exp(-((t - 2.5)^2) / 1.2)
sg_cov <- numeric(20L); sg_cor <- numeric(20L); sg_time <- numeric(20L)
for (r in seq_len(20L)) {
  sim <- sim_skygrid_tree(n_tips = 200L, Ne_fun = Ne_wave, sampling_span = 3.5, seed = 100L + r)
  fit <- phylo_skygrid(sim$tree, n_grid = 25L, cutoff = 5.0)
  true_lne <- log(vapply(fit$grid_mid, Ne_wave, numeric(1)))
  sg_cov[r] <- mean(true_lne >= log(fit$Ne_lower) & true_lne <= log(fit$Ne_upper))
  sg_cor[r] <- cor(fit$log_Ne, true_lne)
  sg_time[r] <- fit$elapsed
}
cat(sprintf("Skygrid (20 reps): mean pointwise 95%% cov = %.1f%% | mean cor(log Ne) = %.3f | mean time = %.4f s\n",
            100 * mean(sg_cov), mean(sg_cor), mean(sg_time)))

# ---------------------------------------------------------------------------
# Module 2: Heterochronous UCLN Relaxed Molecular Clock (20 reps, n=120)
# ---------------------------------------------------------------------------
cat("\n--- Module 2: UCLN Relaxed Molecular Clock Recovery (20 reps, n=120) ---\n")
cl_root_rel <- numeric(20L); cl_rate_rel <- numeric(20L)
cl_rate_cov <- logical(20L); cl_root_cov <- logical(20L)
cl_sd <- numeric(20L); cl_time <- numeric(20L)
for (r in seq_len(20L)) {
  sim <- sim_clock_tree(n_tips = 120L, rate_true = 2e-3, clock_sd_true = 0.35,
                        seq_len = 3000, sampling_span = 4.0, seed = 200L + r)
  fit <- phylo_clock(sim$sub_tree, tip_dates = sim$tip_dates, seq_len = 3000,
                     relaxed = TRUE, ncores = 4L)
  cl_root_rel[r] <- (fit$root_age - sim$root_age) / sim$root_age
  cl_rate_rel[r] <- (fit$rate - sim$rate_true) / sim$rate_true
  cl_root_cov[r] <- abs(fit$root_age - sim$root_age) <= 1.96 * fit$se_root_age
  cl_rate_cov[r] <- abs(fit$rate - sim$rate_true) <= 1.96 * fit$se_rate
  cl_sd[r] <- fit$clock_sd
  cl_time[r] <- fit$elapsed
}
cat(sprintf("UCLN Clock (20 reps): root rel RMSE=%.3f (cov=%.1f%%) | rate rel RMSE=%.3f (cov=%.1f%%) | clock_sd=%.3f (true 0.35) | time=%.2fs\n",
            sqrt(mean(cl_root_rel^2)), 100 * mean(cl_root_cov),
            sqrt(mean(cl_rate_rel^2)), 100 * mean(cl_rate_cov),
            mean(cl_sd), mean(cl_time)))

# ---------------------------------------------------------------------------
# Module 3: Sparse Discrete Phylogeography (K=10) + 100-Rep Clade-Disjoint Null FWER
# ---------------------------------------------------------------------------
cat("\n--- Module 3: Sparse CTMC Discrete Phylogeography (K=10) & 100-Rep Null FWER ---\n")
dg_f1 <- numeric(15L); dg_prec <- numeric(15L); dg_rec <- numeric(15L)
dg_bic_gain <- numeric(15L); dg_time <- numeric(15L)
for (r in seq_len(15L)) {
  sim <- sim_discrete_geo(n_tips = 300L, K = 10L, n_extra_routes = 4L, rate_route = 0.40, seed = 300L + r)
  fit_sp <- phylo_geo_discrete(sim$tree, sim$locations, sparse = TRUE, ncores = 4L)
  fit_dn <- phylo_geo_discrete(sim$tree, sim$locations, sparse = FALSE, ncores = 4L)
  st_c <- rownames(fit_sp$active_routes)
  tr_sub <- sim$active_true[st_c, st_c, drop = FALSE]
  ut <- upper.tri(tr_sub)
  tr_e <- tr_sub[ut] == 1L
  es_e <- fit_sp$active_routes[ut] == 1L
  tp <- sum(tr_e & es_e); fp <- sum(!tr_e & es_e); fn <- sum(tr_e & !es_e)
  dg_prec[r] <- tp / max(1, tp + fp)
  dg_rec[r] <- tp / max(1, tp + fn)
  dg_f1[r] <- 2 * tp / max(1, 2 * tp + fp + fn)
  dg_bic_gain[r] <- fit_dn$bic - fit_sp$bic
  dg_time[r] <- fit_sp$elapsed
}
cat(sprintf("Sparse CTMC (15 reps, K=10, 45 pairs): F1=%.3f (Prec=%.3f, Rec=%.3f) | mean BIC gain over dense=%.1f | time=%.2fs\n",
            mean(dg_f1), mean(dg_prec), mean(dg_rec), mean(dg_bic_gain), mean(dg_time)))

# 100-Rep Clade-Disjoint Universal Inference Null FWER (uniform CTMC) & 25-Rep Signal Power
null_ui <- logical(100L); null_tr <- logical(100L)
for (r in seq_len(100L)) {
  sim0 <- sim_discrete_geo(n_tips = 160L, K = 6L, null_uniform = TRUE, rate_route = 0.4, seed = 400L + r)
  v_ui <- validate_phylo(sim0$tree, sim0$locations, null_mode = "val_refit", ncores = 4L)
  v_tr <- validate_phylo(sim0$tree, sim0$locations, null_mode = "train_refit", ncores = 4L)
  null_ui[r] <- v_ui$confirmed; null_tr[r] <- v_tr$confirmed
}
sig_ui <- logical(25L); sig_tr <- logical(25L)
for (r in seq_len(25L)) {
  sim1 <- sim_discrete_geo(n_tips = 240L, K = 8L, n_extra_routes = 2L, rate_route = 0.45, seed = 600L + r)
  v_ui <- validate_phylo(sim1$tree, sim1$locations, null_mode = "val_refit", ncores = 4L)
  v_tr <- validate_phylo(sim1$tree, sim1$locations, null_mode = "train_refit", ncores = 4L)
  sig_ui[r] <- v_ui$confirmed; sig_tr[r] <- v_tr$confirmed
}
cat(sprintf("100-Rep Clade-Disjoint Null FWER: val_refit (UI) = %d/100 (%.1f%%) | train_refit = %d/100 (%.1f%%)\n",
            sum(null_ui), 100 * mean(null_ui), sum(null_tr), 100 * mean(null_tr)))
cat(sprintf("25-Rep Signal Power: val_refit (UI) = %d/25 (%.1f%%) | train_refit = %d/25 (%.1f%%)\n",
            sum(sig_ui), 100 * mean(sig_ui), sum(sig_tr), 100 * mean(sig_tr)))

# ---------------------------------------------------------------------------
# Module 4: Heavy-Tailed RRW Continuous Phylogeography (20 reps, nu = 3.0)
# ---------------------------------------------------------------------------
cat("\n--- Module 4: Heavy-Tailed RRW vs Brownian Continuous Phylogeography (20 reps) ---\n")
rrw_rmse <- numeric(20L); bm_rmse <- numeric(20L)
rrw_cor <- numeric(20L); rrw_time <- numeric(20L)
for (r in seq_len(20L)) {
  sim <- sim_continuous_geo(n_tips = 250L, nu_true = 3.0, seed = 700L + r)
  f_rrw <- phylo_geo_continuous(sim$tree, sim$coords, nu = 3.0)
  f_bm  <- phylo_geo_continuous(sim$tree, sim$coords, nu = Inf)
  idx_int <- (250L + 1L):nrow(sim$all_coords)
  rrw_rmse[r] <- sqrt(mean((f_rrw$ancestral_coords[idx_int, ] - sim$all_coords[idx_int, ])^2))
  bm_rmse[r]  <- sqrt(mean((f_bm$ancestral_coords[idx_int, ]  - sim$all_coords[idx_int, ])^2))
  rrw_cor[r]  <- cor(as.numeric(f_rrw$ancestral_coords[idx_int, ]), as.numeric(sim$all_coords[idx_int, ]))
  rrw_time[r] <- f_rrw$elapsed
}
cat(sprintf("Heavy-Tailed RRW (nu=3): Ancestral RMSE=%.3f vs BM=%.3f | Ancestral r=%.4f | time=%.4fs\n",
            mean(rrw_rmse), mean(bm_rmse), mean(rrw_cor), mean(rrw_time)))

# ---------------------------------------------------------------------------
# Module 5: Automatic-Rank Phylogenetic Factor Analysis (15 Null + 15 Signal)
# ---------------------------------------------------------------------------
cat("\n--- Module 5: O(n) Phylogenetic Factor Analysis (25 traits, K=0 vs K=3) ---\n")
pfa_null <- integer(15L); pfa_sig <- integer(15L); pfa_cor <- numeric(15L); pfa_time <- numeric(15L)
for (r in seq_len(15L)) {
  s0 <- sim_phylo_factors(n_tips = 250L, S = 25L, K_true = 0L, seed = 800L + r)
  pfa_null[r] <- phylo_factors(s0$tree, s0$Y, n_factors = "auto")$K
  s1 <- sim_phylo_factors(n_tips = 250L, S = 25L, K_true = 3L, seed = 900L + r)
  f1 <- phylo_factors(s1$tree, s1$Y, n_factors = "auto")
  pfa_sig[r] <- f1$K
  pfa_cor[r] <- cor(as.numeric(f1$Sigma_evolutionary), as.numeric(s1$Sigma_true))
  pfa_time[r] <- f1$elapsed
}
cat(sprintf("PFA (25 traits): Null exact K=0 in %d/15 | Signal exact K=3 in %d/15 | Sigma_ev r=%.4f | time=%.4fs\n",
            sum(pfa_null == 0L), sum(pfa_sig == 3L), mean(pfa_cor), mean(pfa_time)))

saveRDS(list(
  sg_cov = sg_cov, sg_cor = sg_cor, sg_time = sg_time,
  cl_root_rel = cl_root_rel, cl_rate_rel = cl_rate_rel,
  cl_root_cov = cl_root_cov, cl_rate_cov = cl_rate_cov, cl_sd = cl_sd, cl_time = cl_time,
  dg_f1 = dg_f1, dg_prec = dg_prec, dg_rec = dg_rec, dg_bic_gain = dg_bic_gain,
  null_ui = null_ui, null_tr = null_tr, sig_ui = sig_ui, sig_tr = sig_tr,
  rrw_rmse = rrw_rmse, bm_rmse = bm_rmse, rrw_cor = rrw_cor,
  pfa_null = pfa_null, pfa_sig = pfa_sig, pfa_cor = pfa_cor
), file.path(out_dir, "sim_benchmarks.rds"))

# Figure 1: 4-panel 5-module simulation validation
sim_ex <- sim_skygrid_tree(n_tips = 250L, Ne_fun = Ne_wave, sampling_span = 3.5, seed = 101L)
fit_ex <- phylo_skygrid(sim_ex$tree, n_grid = 30L, cutoff = 5.0)
df_sg <- data.frame(
  Time = fit_ex$grid_mid, Est = fit_ex$Ne, Lo = fit_ex$Ne_lower, Hi = fit_ex$Ne_upper,
  Truth = vapply(fit_ex$grid_mid, Ne_wave, numeric(1))
)
p1 <- ggplot(df_sg, aes(x = Time)) +
  geom_ribbon(aes(ymin = Lo, ymax = Hi), fill = "#2e86c1", alpha = 0.25) +
  geom_line(aes(y = Est, colour = "autoPhylo Skygrid"), linewidth = 1.0) +
  geom_line(aes(y = Truth, colour = "True Ne(t)"), linetype = "dashed", linewidth = 0.9) +
  scale_y_log10() +
  scale_colour_manual(values = c("autoPhylo Skygrid" = "#1f4e79", "True Ne(t)" = "#c0392b")) +
  labs(title = "A. Coalescent Skygrid Wave",
       subtitle = sprintf("Mean 95%% cov = %.1f%% | %.3f s", 100 * mean(sg_cov), mean(sg_time)),
       x = "Time Before Present", y = "Ne(t) (log scale)", colour = NULL) +
  theme_minimal(base_size = 9.5) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

df_v <- data.frame(
  Mode = factor(c("Null (100)\nUI", "Null (100)\nTrain-refit",
                  "Signal (25)\nUI", "Signal (25)\nTrain-refit"),
                levels = c("Null (100)\nUI", "Null (100)\nTrain-refit",
                           "Signal (25)\nUI", "Signal (25)\nTrain-refit")),
  Rate = c(100 * mean(null_ui), 100 * mean(null_tr), 100 * mean(sig_ui), 100 * mean(sig_tr)),
  Kind = c("Null", "Null", "Signal", "Signal")
)
p2 <- ggplot(df_v, aes(x = Mode, y = Rate, fill = Kind)) +
  geom_col(width = 0.6, alpha = 0.9) +
  geom_hline(yintercept = 5, linetype = "dashed", colour = "#c0392b") +
  geom_text(aes(label = sprintf("%.0f%%", Rate)), vjust = -0.35, size = 3.0, fontface = "bold") +
  scale_fill_manual(values = c("Null" = "#2e86c1", "Signal" = "#1e8449")) +
  scale_y_continuous(limits = c(0, 115)) +
  labs(title = "B. Clade-Disjoint CTMC Validation",
       subtitle = sprintf("Sparse F1 = %.3f | 5%% nominal FWER", mean(dg_f1)),
       x = NULL, y = "Confirmation Rate (%)") +
  theme_minimal(base_size = 9.5) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

df_rrw <- data.frame(
  Model = factor(rep(c("Heavy-Tail RRW\n(nu = 3)", "Brownian\n(nu = Inf)"), each = 20L),
                 levels = c("Heavy-Tail RRW\n(nu = 3)", "Brownian\n(nu = Inf)")),
  RMSE = c(rrw_rmse, bm_rmse)
)
p3 <- ggplot(df_rrw, aes(x = Model, y = RMSE, fill = Model)) +
  geom_boxplot(width = 0.5, alpha = 0.85) +
  scale_fill_manual(values = c("#1f618d", "#b0b8bf")) +
  labs(title = "C. Continuous RRW vs Brownian",
       subtitle = sprintf("Ancestral coord r = %.3f (%.3f s)", mean(rrw_cor), mean(rrw_time)),
       x = NULL, y = "Ancestral Coordinate RMSE") +
  theme_minimal(base_size = 9.5) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

df_pf <- data.frame(
  Regime = factor(c(rep("Null (K=0)", 15), rep("Signal (K=3)", 15)),
                  levels = c("Null (K=0)", "Signal (K=3)")),
  K_hat = c(pfa_null, pfa_sig)
)
p4 <- ggplot(df_pf, aes(x = Regime, y = K_hat, fill = Regime)) +
  geom_jitter(width = 0.14, height = 0.05, size = 2.4, shape = 21, colour = "#1b2631") +
  scale_fill_manual(values = c("#5dade2", "#1e8449")) +
  scale_y_continuous(breaks = 0:5, limits = c(-0.3, 4.3)) +
  labs(title = "D. Automatic O(n) PFA Rank",
       subtitle = sprintf("Null %d/15 | Signal %d/15 | r=%.3f", sum(pfa_null == 0L), sum(pfa_sig == 3L), mean(pfa_cor)),
       x = NULL, y = "Selected Evolutionary Rank K") +
  theme_minimal(base_size = 9.5) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

fig1 <- (p1 | p2) / (p3 | p4)
ggsave(file.path(out_dir, "fig1_phylo_simulation.png"), fig1, width = 11.5, height = 7.8, dpi = 300)
ggsave(file.path(out_dir, "fig1_phylo_simulation.pdf"), fig1, width = 11.5, height = 7.8)
cat("Saved fig1_phylo_simulation.png/.pdf\n")
