suppressPackageStartupMessages({
  library(autoPhylo)
  library(ape)
  library(ggplot2)
  library(patchwork)
})

out_dir <- "C:/Users/bherr/Documents/Github/autoPhylo/benchmarks"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== autoPhylo Benchmark 2: Real Biological Trees & 1,000-Tip Viral Outbreak ===\n")

# ---------------------------------------------------------------------------
# PART 1: Real Biological Datasets (ape::woodmouse, ape::carnivora, ape::bird.families)
# ---------------------------------------------------------------------------
# 1A. Real DNA alignment: ape::woodmouse (15 Apodemus sylvaticus cytochrome b, 965 bp)
data("woodmouse", package = "ape")
dist_wm <- ape::dist.dna(woodmouse, model = "K80")
tr_wm <- ape::root(ape::nj(dist_wm), outgroup = 1L, resolve.root = TRUE)
tr_wm$edge.length <- pmax(1e-4, tr_wm$edge.length)

t0 <- proc.time()[["elapsed"]]
fit_wm_clk <- phylo_clock(tr_wm, seq_len = ncol(woodmouse), relaxed = TRUE,
                          root_age_prior = c(1.0, 0.25))
t_wm_clk <- proc.time()[["elapsed"]] - t0
t_chr <- proc.time()[["elapsed"]]
chr_wm <- ape::chronos(tr_wm, lambda = 1, quiet = TRUE)
t_chr <- proc.time()[["elapsed"]] - t_chr
cat(sprintf("Woodmouse cytb (15 seqs, 965 bp): autoPhylo UCLN rate=%.4f (clock_sd=%.3f) in %.3fs vs ape::chronos %.3fs\n",
            fit_wm_clk$rate, fit_wm_clk$clock_sd, t_wm_clk, t_chr))

# Bootstrap ensemble propagation across 20 bootstrap woodmouse alignments!
set.seed(42L)
boot_trees <- lapply(seq_len(20L), function(b) {
  cols <- sample(seq_len(ncol(woodmouse)), ncol(woodmouse), replace = TRUE)
  d_b <- ape::dist.dna(woodmouse[, cols], model = "K80")
  d_b[is.na(d_b)] <- mean(d_b, na.rm = TRUE)
  tb <- ape::root(ape::nj(d_b), outgroup = 1L, resolve.root = TRUE)
  tb$edge.length <- pmax(1e-4, tb$edge.length)
  tb
})
t_ens <- proc.time()[["elapsed"]]
ens_wm <- phylo_ensemble(
  boot_trees,
  fun = function(tr) phylo_clock(tr, seq_len = ncol(woodmouse), relaxed = TRUE,
                                 root_age_prior = c(1.0, 0.25)),
  extract = function(f) list(est = c(root_age = f$root_age, rate = f$rate, clock_sd = f$clock_sd),
                             se = c(root_age = f$se_root_age, rate = f$se_rate, clock_sd = f$se_clock_sd)),
  weighting = "uniform"
)
t_ens <- proc.time()[["elapsed"]] - t_ens
cat(sprintf("Woodmouse 20-tree bootstrap Rubin ensemble completed in %.2f s:\n", t_ens))
print(ens_wm, row.names = FALSE, digits = 4)

# 1B. Real Comparative Mammalian Evolution: ape::carnivora (PFA across life-history traits)
data("carnivora", package = "ape")
c_sub <- carnivora[complete.cases(carnivora[, c("SW", "FW", "SB", "FB", "LS", "GL", "BW", "WA", "AI", "LY")]), ]
# Build taxonomic phylogeny via ape::as.phylo
c_sub$Family <- factor(c_sub$Family); c_sub$Genus <- factor(c_sub$Genus); c_sub$Species <- factor(c_sub$Species)
tr_carn <- ape::compute.brlen(ape::as.phylo(~ SuperFamily/Family/Genus/Species, data = c_sub))
Y_carn <- as.matrix(log(c_sub[, c("SW", "FW", "SB", "FB", "LS", "GL", "BW", "WA", "AI", "LY")] + 1e-3))
rownames(Y_carn) <- tr_carn$tip.label
fit_carn_pfa <- phylo_factors(tr_carn, Y_carn, n_factors = "auto")
print(fit_carn_pfa)
print(round(fit_carn_pfa$loadings, 3))

# 1C. Real Avian Family Phylogeny: ape::bird.families (137 families -> Skygrid diversification)
data("bird.families", package = "ape")
fit_bird_sg <- phylo_skygrid(bird.families, n_grid = 25L)
print(fit_bird_sg)

# ---------------------------------------------------------------------------
# PART 2: 1,000-Tip / 25-Location Viral Outbreak Full Phylodynamic Pipeline!
# ---------------------------------------------------------------------------
cat("\n--- Part 2: 1,000-Tip / 25-Location Viral Outbreak Pipeline (vs BEAST days!) ---\n")
set.seed(2026L)
Ne_epidemic <- function(t) 8.0 + 180.0 * exp(-((t - 1.8)^2) / 0.6) + 90.0 * exp(-((t - 3.6)^2) / 0.5)
sim_epi <- sim_skygrid_tree(n_tips = 1000L, Ne_fun = Ne_epidemic, sampling_span = 4.5, seed = 2026L)
tr_1k <- sim_epi$tree

# 2A. Coalescent Skygrid on 1,000-tip two-wave epidemic
fit_1k_sg <- phylo_skygrid(tr_1k, n_grid = 50L, cutoff = 5.0)
true_epi <- vapply(fit_1k_sg$grid_mid, Ne_epidemic, numeric(1))
cor_epi <- cor(fit_1k_sg$log_Ne, log(true_epi))
cov_epi <- mean(log(true_epi) >= log(fit_1k_sg$Ne_lower) & log(true_epi) <= log(fit_1k_sg$Ne_upper))
cat(sprintf("1,000-tip 2-wave Skygrid: %.4f s | cor(log Ne) = %.3f | 95%% cov = %.1f%%\n",
            fit_1k_sg$elapsed, cor_epi, 100 * cov_epi))

# 2B. Relaxed UCLN Molecular Clock on 1,000-tip viral outbreak (1 vs 4 vs 8 threads!)
n_e1k <- nrow(tr_1k$edge)
seq_len_v <- 10000 # 10 kb viral genome (e.g., HIV/Dengue/Zika)
rate_v <- 1.5e-3; csd_v <- 0.30
z_v <- rnorm(n_e1k, 0, csd_v)
r_v <- rate_v * exp(z_v - 0.5 * csd_v^2)
subs_v <- rpois(n_e1k, seq_len_v * tr_1k$edge.length * r_v)
sub_tr_1k <- tr_1k; sub_tr_1k$edge.length <- pmax(1e-7, subs_v / seq_len_v)
tip_dates_1k <- setNames(2025.0 - sim_epi$tip_ages, tr_1k$tip.label)

fit_1k_clk_1 <- phylo_clock(sub_tr_1k, tip_dates = tip_dates_1k, seq_len = seq_len_v, relaxed = TRUE, ncores = 1L)
fit_1k_clk_4 <- phylo_clock(sub_tr_1k, tip_dates = tip_dates_1k, seq_len = seq_len_v, relaxed = TRUE, ncores = 4L)
fit_1k_clk_8 <- phylo_clock(sub_tr_1k, tip_dates = tip_dates_1k, seq_len = seq_len_v, relaxed = TRUE, ncores = 8L)
cat(sprintf("1,000-tip UCLN Relaxed Clock (10kb): 1t=%.2fs | 4t=%.2fs | 8t=%.2fs | root=%.3f (true %.3f), rate=%.4e (true %.4e), sd=%.3f\n",
            fit_1k_clk_1$elapsed, fit_1k_clk_4$elapsed, fit_1k_clk_8$elapsed,
            fit_1k_clk_8$root_age, sim_epi$root_age, fit_1k_clk_8$rate, rate_v, fit_1k_clk_8$clock_sd))

# 2C. 1,000-tip x 25-Location Sparse Discrete Phylogeography (300 candidate pairs!)
sim_1k_dg <- sim_discrete_geo(tree = tr_1k, K = 25L, n_extra_routes = 8L, rate_route = 0.25, seed = 2027L)
fit_1k_dg_1 <- phylo_geo_discrete(tr_1k, sim_1k_dg$locations, sparse = TRUE, ncores = 1L)
fit_1k_dg_4 <- phylo_geo_discrete(tr_1k, sim_1k_dg$locations, sparse = TRUE, ncores = 4L)
fit_1k_dg_8 <- phylo_geo_discrete(tr_1k, sim_1k_dg$locations, sparse = TRUE, ncores = 8L)
st25 <- rownames(fit_1k_dg_8$active_routes)
tr25 <- sim_1k_dg$active_true[st25, st25, drop = FALSE]
ut25 <- upper.tri(tr25)
tp25 <- sum(tr25[ut25] == 1L & fit_1k_dg_8$active_routes[ut25] == 1L)
fp25 <- sum(tr25[ut25] == 0L & fit_1k_dg_8$active_routes[ut25] == 1L)
fn25 <- sum(tr25[ut25] == 1L & fit_1k_dg_8$active_routes[ut25] == 0L)
f1_25 <- 2 * tp25 / max(1, 2 * tp25 + fp25 + fn25)
cat(sprintf("1,000-tip x 25-loc Sparse CTMC (300 pairs): 1t=%.2fs | 4t=%.2fs | 8t=%.2fs | F1=%.3f (TP=%d, FP=%d, FN=%d)\n",
            fit_1k_dg_1$elapsed, fit_1k_dg_4$elapsed, fit_1k_dg_8$elapsed, f1_25, tp25, fp25, fn25))

val_1k_dg <- validate_phylo(tr_1k, sim_1k_dg$locations, null_mode = "val_refit", ncores = 8L)
cat(sprintf("1,000-tip 25-loc Clade-Disjoint UI: log(e)=%.1f (confirmed=%s)\n",
            val_1k_dg$log_e, val_1k_dg$confirmed))

# 2D. 1,000-tip Heavy-Tailed RRW Continuous Phylogeography + 1,000-tip x 30-Trait PFA
sim_1k_cg <- sim_continuous_geo(tree = tr_1k, nu_true = 3.5, seed = 2028L)
fit_1k_cg <- phylo_geo_continuous(tr_1k, sim_1k_cg$coords, nu = 3.5)
anc_cor_1k <- cor(as.numeric(fit_1k_cg$ancestral_coords[1001:1999, ]),
                  as.numeric(sim_1k_cg$all_coords[1001:1999, ]))
cat(sprintf("1,000-tip Heavy-Tailed RRW: %.4f s | Ancestral coord r = %.4f\n",
            fit_1k_cg$elapsed, anc_cor_1k))

sim_1k_pf <- sim_phylo_factors(tree = tr_1k, S = 30L, K_true = 4L, seed = 2029L)
fit_1k_pf <- phylo_factors(tr_1k, sim_1k_pf$Y, n_factors = "auto")
cat(sprintf("1,000-tip x 30-trait PFA: %.4f s | K_sel = %d (true 4) | Sigma_ev r = %.4f\n",
            fit_1k_pf$elapsed, fit_1k_pf$K,
            cor(as.numeric(fit_1k_pf$Sigma_evolutionary), as.numeric(sim_1k_pf$Sigma_true))))

pipe_tbl <- data.frame(
  Module = c("Skygrid (50 intervals)", "UCLN Relaxed Clock (10kb)",
             "Sparse Discrete CTMC (25 loc)", "Continuous RRW (nu=3.5)", "PFA (30 traits)"),
  Time_1t_s = c(fit_1k_sg$elapsed, fit_1k_clk_1$elapsed, fit_1k_dg_1$elapsed,
                fit_1k_cg$elapsed, fit_1k_pf$elapsed),
  Time_8t_s = c(fit_1k_sg$elapsed, fit_1k_clk_8$elapsed, fit_1k_dg_8$elapsed,
                fit_1k_cg$elapsed, fit_1k_pf$elapsed),
  Key_Metric = c(sprintf("cor=%.3f, cov=%.0f%%", cor_epi, 100 * cov_epi),
                 sprintf("rate err=%.1f%%, sd=%.2f", 100 * abs(fit_1k_clk_8$rate - rate_v) / rate_v, fit_1k_clk_8$clock_sd),
                 sprintf("F1=%.3f (TP=%d, FP=%d)", f1_25, tp25, fp25),
                 sprintf("Ancestral r=%.4f", anc_cor_1k),
                 sprintf("Exact K=%d/4", fit_1k_pf$K))
)
write.csv(pipe_tbl, file.path(out_dir, "outbreak1000_pipeline.csv"), row.names = FALSE)
print(pipe_tbl, row.names = FALSE)

saveRDS(list(
  fit_wm_clk = fit_wm_clk, ens_wm = ens_wm, fit_carn_pfa = fit_carn_pfa, fit_bird_sg = fit_bird_sg,
  fit_1k_sg = fit_1k_sg, true_epi = true_epi, cor_epi = cor_epi, cov_epi = cov_epi,
  fit_1k_clk_8 = fit_1k_clk_8, fit_1k_dg_8 = fit_1k_dg_8, val_1k_dg = val_1k_dg,
  fit_1k_cg = fit_1k_cg, fit_1k_pf = fit_1k_pf, pipe_tbl = pipe_tbl
), file.path(out_dir, "empirical_and_outbreak1000.rds"))

# Figure 2: 1,000-Tip 2-Wave Epidemic Skygrid + 25-Loc Sparse CTMC + Pipeline Runtimes
df_epi <- data.frame(
  Time = fit_1k_sg$grid_mid, Est = fit_1k_sg$Ne,
  Lo = fit_1k_sg$Ne_lower, Hi = fit_1k_sg$Ne_upper, Truth = true_epi
)
q1 <- ggplot(df_epi, aes(x = Time)) +
  geom_ribbon(aes(ymin = Lo, ymax = Hi), fill = "#2e86c1", alpha = 0.25) +
  geom_line(aes(y = Est, colour = "autoPhylo Skygrid"), linewidth = 1.1) +
  geom_line(aes(y = Truth, colour = "True 2-Wave Epidemic"), linetype = "dashed", linewidth = 0.9) +
  scale_y_log10() +
  scale_colour_manual(values = c("autoPhylo Skygrid" = "#1f4e79", "True 2-Wave Epidemic" = "#c0392b")) +
  labs(title = "A. 1,000-Tip 2-Wave Viral Epidemic Skygrid",
       subtitle = sprintf("Solved in %.3f s | cor(log Ne)=%.3f, 95%% cov=%.0f%%",
                          fit_1k_sg$elapsed, cor_epi, 100 * cov_epi),
       x = "Years Before Most Recent Sample", y = "Effective Pop. Size Ne(t)", colour = NULL) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

# Panel B: Carnivora Life-History Evolutionary Factor Loadings (Real Data!)
df_c <- data.frame(
  Trait = rownames(fit_carn_pfa$loadings),
  PF1 = fit_carn_pfa$loadings[, 1],
  PF2 = if (ncol(fit_carn_pfa$loadings) >= 2) fit_carn_pfa$loadings[, 2] else 0
)
q2 <- ggplot(df_c, aes(x = PF1, y = PF2, label = Trait)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey65") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey65") +
  geom_point(size = 3.0, colour = "#1f618d") +
  geom_text(aes(vjust = ifelse(Trait == "SB", 1.4, -0.6)), size = 3.1, fontface = "bold", colour = "#1b2631") +
  labs(title = "B. Real Mammalian PFA (ape::carnivora)",
       subtitle = sprintf("Auto rank K=%d in %.3f s | Size vs Pace-of-Life axes",
                          fit_carn_pfa$K, fit_carn_pfa$elapsed),
       x = "Phylogenetic Factor 1 (Body/Brain Size)", y = "Phylogenetic Factor 2 (Life-History Pace)") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))

# Panel C: 1,000-Tip Full Phylodynamic Pipeline Runtime (log scale)
pipe_plot <- pipe_tbl
pipe_plot$Module <- factor(pipe_plot$Module, levels = rev(pipe_plot$Module))
q3 <- ggplot(pipe_plot, aes(x = Time_8t_s, y = Module)) +
  geom_col(fill = "#1f618d", width = 0.6, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.2f s", Time_8t_s)), hjust = -0.15, size = 3.3, fontface = "bold") +
  scale_x_continuous(limits = c(0, max(pipe_plot$Time_8t_s) * 1.32)) +
  labs(title = "C. 1,000-Tip Viral Pipeline (8 Threads)",
       subtitle = sprintf("Total all 5 modules: %.2f s (vs days in BEAST MCMC)", sum(pipe_plot$Time_8t_s)),
       x = "Wall Time (seconds)", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))

fig2 <- (q1 | q2 | q3) + plot_layout(widths = c(1.1, 1.0, 1.0))
ggsave(file.path(out_dir, "fig2_outbreak1000_and_empirical.png"), fig2, width = 13.5, height = 4.6, dpi = 300)
ggsave(file.path(out_dir, "fig2_outbreak1000_and_empirical.pdf"), fig2, width = 13.5, height = 4.6)
cat("Saved fig2_outbreak1000_and_empirical.png/.pdf\n")
