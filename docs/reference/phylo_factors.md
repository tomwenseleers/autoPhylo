# Linear-Time Automatic-Rank Phylogenetic Factor Analysis (PFA)

Extracts latent evolutionary factors across \\S\\ multivariate tip
traits on a phylogeny without forming or inverting any \\n \times n\\
phylogenetic covariance matrix. Computes exact \\O(n S)\\ Felsenstein
orthonormal independent contrasts (PICs), selects the optimal
evolutionary factor rank \\K\\ via single-pass Gavish-Donoho /
Marchenko-Pastur calibration, and fits exact ML factor analysis
(\\\Sigma = \Lambda \Lambda^\top + \Psi\\) with calibrated loading SEs.

## Usage

``` r
phylo_factors(
  tree,
  Y,
  n_factors = "auto",
  max_factors = 10L,
  standardize = TRUE
)
```

## Arguments

- tree:

  Rooted \`ape::phylo\` phylogeny.

- Y:

  Numeric \\n \times S\\ trait matrix (row names matching
  \`tree\$tip.label\` or in tip order).

- n_factors:

  \`"auto"\` (default, Gavish-Donoho calibrated rank) or integer \\K \ge
  0\\.

- max_factors:

  Maximum evolutionary factors (default \`10L\`).

- standardize:

  Logical; standardize PICs to unit variance before factor extraction
  (default \`TRUE\`).

## Value

An object of class \`"autoPhylo_factors"\` with \`K\`, \`loadings\`,
\`uniquenesses\`, \`Sigma_evolutionary\`, \`PIC\`, \`root_mean\`,
\`sv\`, and \`elapsed\`.
