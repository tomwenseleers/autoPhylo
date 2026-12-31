# Linear-Time Relaxed Molecular Clock Dating with Cone Diffeomorphism

Estimates node divergence ages, mean substitution rate \\\mu\\, and
uncorrelated log-normal (UCLN) relaxed-clock rate variation
\\\sigma\_{\text{clock}}\\ from a substitution-length phylogeny with
heterochronous tip sampling dates and/or root/rate calibrations. Uses an
exact \\C^\infty\\ cone diffeomorphism guaranteeing \\a\_{\text{parent}}
\> a\_{\text{child}}\\ on every branch, exact 9-point Gauss-Hermite
branch-rate marginalisation, and \\O(n)\\ reverse-mode analytical
gradients inside compiled C++17 OpenMP L-BFGS.

## Usage

``` r
phylo_clock(
  tree,
  tip_dates = NULL,
  seq_len = 1000,
  relaxed = TRUE,
  root_age_prior = NULL,
  rate_prior = NULL,
  max_iter = 250L,
  ncores = 1L
)
```

## Arguments

- tree:

  Rooted \`ape::phylo\` tree with branch lengths in substitutions per
  site.

- tip_dates:

  Optional numeric vector of tip sampling dates (larger = more recent;
  e.g., calendar years) named by \`tree\$tip.label\` or in tip order.
  Converted internally to backward ages before the most recent tip.

- seq_len:

  Sequence alignment length in sites (default \`1000\`).

- relaxed:

  Logical; \`TRUE\` (default) for uncorrelated log-normal (UCLN) relaxed
  clock, \`FALSE\` for strict molecular clock.

- root_age_prior:

  Optional numeric vector \`c(mean, sd)\` giving a soft Gaussian
  calibration prior on root age (recommended for contemporaneous tips).

- rate_prior:

  Optional numeric vector \`c(mean, sd_log)\` giving a log-normal prior
  on the mean substitution rate.

- max_iter:

  Maximum L-BFGS iterations (default \`250L\`).

- ncores:

  Number of OpenMP threads (default \`1L\`).

## Value

An object of class \`"autoPhylo_clock"\` containing the dated
\`time_tree\`, \`node_ages\`, \`root_age\`, \`rate\`, \`clock_sd\`,
calibrated SEs, and posterior \`branch_rates\`.
