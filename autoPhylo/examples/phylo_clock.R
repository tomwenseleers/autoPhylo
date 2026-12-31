# Heterochronous viral outbreak dating: Relaxed UCLN vs. Strict molecular clock
sim <- sim_clock_tree(
  n_tips = 90L, rate_true = 2e-3, clock_sd_true = 0.35,
  seq_len = 3000, sampling_span = 4.0, seed = 42L
)

# Fit uncorrelated log-normal (UCLN) relaxed molecular clock
fit_ucln <- phylo_clock(
  sim$sub_tree, tip_dates = sim$tip_dates, seq_len = sim$seq_len,
  relaxed = TRUE, max_iter = 150L, ncores = 1L
)
fit_ucln

# Fit strict molecular clock for nested likelihood-ratio comparison
fit_strict <- phylo_clock(
  sim$sub_tree, tip_dates = sim$tip_dates, seq_len = sim$seq_len,
  relaxed = FALSE, max_iter = 150L, ncores = 1L
)
fit_strict

# Compare recovered parameters against simulation ground truth
data.frame(
  parameter = c("root_age", "rate", "clock_sd"),
  truth = c(sim$root_age, sim$rate_true, sim$clock_sd_true),
  ucln_est = c(fit_ucln$root_age, fit_ucln$rate, fit_ucln$clock_sd),
  ucln_se = c(fit_ucln$se_root_age, fit_ucln$se_rate, fit_ucln$se_clock_sd)
)

# Likelihood-ratio statistic favouring relaxed over strict clock & branch-rate recovery
c(
  two_delta_ll = round(2 * (fit_ucln$loglik - fit_strict$loglik), 1),
  branch_rate_cor = round(cor(fit_ucln$branch_rates, sim$branch_rates), 2)
)
