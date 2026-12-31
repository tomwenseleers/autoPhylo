# Laplace-Evidence-Weighted Phylogenetic Tree Ensemble Propagation

Runs an \`autoPhylo\` estimator (\`phylo_skygrid\`, \`phylo_clock\`,
\`phylo_geo_continuous\`, etc.) across an ensemble of candidate trees
(e.g., fast ML bootstrap or IQ-TREE/FastTree posterior trees), computes
Laplace/log-likelihood ensemble weights (or uniform bootstrap weights),
and combines within-tree and between-tree variance via Rubin's rules.

## Usage

``` r
phylo_ensemble(trees, fun, extract, weighting = c("uniform", "evidence"))
```

## Arguments

- trees:

  List or \`ape::multiPhylo\` of rooted \`phylo\` trees.

- fun:

  Function accepting a single \`tree\` and returning a fitted
  \`autoPhylo\` object.

- extract:

  Function extracting a named numeric vector of target parameters
  (\`est\`, \`se\`) from each fit.

- weighting:

  \`"uniform"\` (bootstrap Rubin's rules) or \`"evidence"\` (AIC/Laplace
  log-likelihood weights).

## Value

A \`data.frame\` with Rubin-combined estimates, within-tree SE,
between-tree SD, total SE, and 95
