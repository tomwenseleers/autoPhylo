# Getting Started with autoPhylo

`autoPhylo` delivers **linear-time $`O(n)`$ penalised-ML and
empirical-Bayes** implementations of five flagship BEAST phylogenetic
workflows — coalescent Skygrid phylodynamics, UCLN relaxed molecular
clocks, sparse CTMC discrete phylogeography, heavy-tailed RRW continuous
phylogeography, and automatic-rank Phylogenetic Factor Analysis — in
compiled C++17 OpenMP.

## 1. Coalescent Skygrid Demographic Reconstruction

``` r

library(autoPhylo)
#> Loading required package: ape
#> Warning: package 'ape' was built under R version 4.5.1

sim_sg <- sim_skygrid_tree(n_tips = 180L, seed = 1L)
fit_sg <- phylo_skygrid(sim_sg$tree, n_grid = 30L)
print(fit_sg)
#> autoPhylo Coalescent Skygrid (G = 30 intervals | tau = 2.42 | edf = 7.8 | 0.020 s)
#>   Ne range: [4.71, 39.06] | Log-lik = -721.61 | Converged = TRUE
```

## 2. Relaxed Molecular Clock Dating (UCLN)

``` r

sim_cl <- sim_clock_tree(n_tips = 100L, rate_true = 2e-3, clock_sd_true = 0.35, seq_len = 3000, seed = 2L)
fit_cl <- phylo_clock(sim_cl$sub_tree, tip_dates = sim_cl$tip_dates, seq_len = 3000, ncores = 2L)
print(fit_cl)
#> autoPhylo Relaxed UCLN Molecular Clock (n = 100 tips | 0.080 s)
#>   Root age = 31.686 (SE = 2.134) | Rate = 2.000e-03 (SE = 1.09e-04) | Clock SD = 0.041
```

## 3. Sparse Discrete Phylogeography & Clade-Disjoint Universal Inference

``` r

sim_dg <- sim_discrete_geo(n_tips = 200L, K = 8L, n_extra_routes = 3L, seed = 3L)
fit_dg <- phylo_geo_discrete(sim_dg$tree, sim_dg$locations, sparse = TRUE, ncores = 2L)
print(fit_dg)
#> autoPhylo Sparse CTMC Discrete Phylogeography (K = 7 locations, n = 200 tips | 0.070 s)
#>   Active routes: 7 / 21 | Log-lik = -166.51 | BIC = 370.10 | Converged = TRUE
val <- validate_phylo(sim_dg$tree, sim_dg$locations, null_mode = "val_refit", ncores = 2L)
cat(sprintf("Clade-disjoint UI log(e) = %.2f | Confirmed = %s\n", val$log_e, val$confirmed))
#> Clade-disjoint UI log(e) = -0.02 | Confirmed = FALSE
```

## 4. Heavy-Tailed Continuous RRW & Automatic-Rank PFA

``` r

sim_cg <- sim_continuous_geo(n_tips = 180L, nu_true = 4.0, seed = 4L)
fit_cg <- phylo_geo_continuous(sim_cg$tree, sim_cg$coords, nu = 4.0)
print(fit_cg)
#> autoPhylo Continuous RRW Phylogeography (nu = 4 | 0.000 s)
#>   Root coords = (1.01, -1.78) | Log-lik = -641.53 | Converged = TRUE (20 iters)

sim_pf <- sim_phylo_factors(n_tips = 180L, S = 20L, K_true = 3L, seed = 5L)
fit_pf <- phylo_factors(sim_pf$tree, sim_pf$Y, n_factors = "auto")
print(fit_pf)
#> autoPhylo Phylogenetic Factor Analysis (S = 20 traits, n_PIC = 179 | 0.050 s)
#>   Selected evolutionary factors K = 3 (MP edge = -285.77)
```
