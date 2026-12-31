# Simulate Phylodynamic, Relaxed-Clock, Discrete & Continuous Phylogeography & PFA Data

Provides unified simulators across all five \`autoPhylo\` modules:

- \`sim_skygrid_tree()\`: Heterochronous coalescent tree under a
  time-varying demographic wave \\N_e(t)\\.

- \`sim_clock_tree()\`: Heterochronous viral phylogeny with true UCLN
  relaxed-clock branch rates and Poisson substitution counts.

- \`sim_discrete_geo()\`: Sparse symmetric CTMC migration network along
  a dated tree.

- \`sim_continuous_geo()\`: Heavy-tailed Student-\\t\\ RRW spatial
  diffusion along a tree.

- \`sim_phylo_factors()\`: Low-rank \\S\\-trait Brownian phylogenetic
  factor data in \\O(n S)\\.

## Usage

``` r
sim_skygrid_tree(
  n_tips = 150L,
  Ne_fun = function(t) 5 + 45 * exp(-((t - 2.5)^2)/1.2),
  sampling_span = 3,
  seed = 42L
)

sim_clock_tree(
  n_tips = 120L,
  rate_true = 0.002,
  clock_sd_true = 0.35,
  seq_len = 3000,
  sampling_span = 4,
  seed = 42L
)

sim_discrete_geo(
  tree = NULL,
  n_tips = 200L,
  K = 10L,
  n_extra_routes = 4L,
  rate_route = 0.35,
  null_uniform = FALSE,
  seed = 42L
)

sim_continuous_geo(
  tree = NULL,
  n_tips = 200L,
  Sigma_true = matrix(c(1, 0.4, 0.4, 0.8), 2L, 2L),
  nu_true = 4,
  seed = 42L
)

sim_phylo_factors(tree = NULL, n_tips = 200L, S = 20L, K_true = 3L, seed = 42L)
```

## Arguments

- n_tips:

  Number of tips (default \`150L\`).

- Ne_fun:

  Function mapping backward time \\t \ge 0\\ to effective population
  size \\N_e(t)\\.

- sampling_span:

  Time window over which tips are sampled (default \`3.0\`).

- seed:

  Random seed (default \`42L\`).

- rate_true:

  Mean substitution rate per site per unit time (default \`1e-3\`).

- clock_sd_true:

  Log-normal relaxed clock SD (default \`0.35\`).

- seq_len:

  Alignment length in sites (default \`3000\`).

- tree:

  Optional dated \`ape::phylo\` tree (if \`NULL\`, simulates one).

- K:

  Number of discrete locations (default \`10L\`).

- n_extra_routes:

  Number of extra sparse non-tree corridors (default \`4L\`).

- rate_route:

  Migration rate on active corridors (default \`0.35\`).

- null_uniform:

  Logical; if \`TRUE\`, simulates under uniform equal-rate CTMC null
  (all pairs equal rate).

- Sigma_true:

  \\2 \times 2\\ continuous diffusion covariance matrix.

- nu_true:

  True heavy-tail Inv-Gamma df for branch scales (\`Inf\` = BM).

- S:

  Number of continuous traits (default \`20L\`).

- K_true:

  True number of evolutionary factors (default \`3L\`).

## Value

A list containing the simulated \`tree\` and module-specific ground
truth objects.
