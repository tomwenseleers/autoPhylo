# Exact Coalescent Skygrid Demographic Reconstruction via Fellner-Schall REML

Reconstructs piecewise-constant effective population size trajectories
\\N_e(t)\\ from a dated phylogeny (isochronous or heterochronous viral
sampling) using exact Kingman coalescent sufficient statistics, GMRF
smoothing (\`order = 1\` or \`2\`), Fellner-Schall Wood REML precision
estimation, and exact observed Fisher confidence bands.

## Usage

``` r
phylo_skygrid(tree, n_grid = 40L, cutoff = NULL, order = 1L, level = 0.95)
```

## Arguments

- tree:

  A rooted dated \`ape::phylo\` phylogeny.

- n_grid:

  Integer number of Skygrid intervals between present (\`0\`) and
  \`cutoff\` (default \`40L\`).

- cutoff:

  Maximum time depth back from most recent tip (default \`NULL\` -\>
  tree root height).

- order:

  GMRF difference order (\`1L\` random walk, default, or \`2L\`).

- level:

  Confidence band level (default \`0.95\`).

## Value

An object of class \`"autoPhylo_skygrid"\` with \`grid_mid\`,
\`log_Ne\`, \`se_log_Ne\`, \`Ne\`, \`Ne_lower\`, \`Ne_upper\`, \`tau\`,
\`edf\`, \`loglik\`, and \`elapsed\`.
