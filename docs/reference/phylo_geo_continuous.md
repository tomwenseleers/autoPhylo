# Linear-Time Heavy-Tailed RRW Continuous Phylogeography

Reconstructs continuous ancestral geographic coordinates
(latitude/longitude or arbitrary \\D\\-dimensional traits) along a
phylogeny under a heavy-tailed Relaxed Random Walk (Student-\\t\_\nu\\ /
Cauchy branch dispersion, Lemey et al. 2010) or Brownian motion (\`nu =
Inf\`) using exact \\O(n)\\ Kalman post-order and pre-order message
passing in C++17.

## Usage

``` r
phylo_geo_continuous(tree, coords, nu = 4, max_iter = 40L)
```

## Arguments

- tree:

  Rooted \`ape::phylo\` phylogeny.

- coords:

  Numeric \\n \times D\\ matrix of tip coordinates (row names matching
  \`tree\$tip.label\` or in tip order).

- nu:

  Student-\\t\\ degrees of freedom for heavy-tailed RRW (default
  \`4.0\`; set \`nu = Inf\` for homogeneous Brownian diffusion).

- max_iter:

  Maximum EM iterations (default \`40L\`).

## Value

An object of class \`"autoPhylo_geo_continuous"\` containing diffusion
covariance \`Sigma\`, \`ancestral_coords\`, pointwise posterior variance
scales \`ancestral_var_scale\`, branch rate multipliers
\`branch_scales\`, and \`loglik\`.
