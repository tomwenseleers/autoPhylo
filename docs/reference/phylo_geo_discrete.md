# Fast Sparse CTMC Discrete Phylogeography (Replacing BEAST BSSVS)

Fits a symmetric continuous-time Markov chain (CTMC) across \\K\\
discrete geographic locations using exact \\O(n K^2)\\ Felsenstein
pruning and Hobolth-Jensen / Minin-Suchard spectral EM in C++17 OpenMP,
paired with Fisher-calibrated \\L_0\\ sparse migration-route selection
(eliminating slow MCMC BSSVS indicator switching) and ancestral location
reconstruction.

## Usage

``` r
phylo_geo_discrete(
  tree,
  locations,
  sparse = TRUE,
  penalty = "bic",
  max_iter = 60L,
  ncores = 1L
)
```

## Arguments

- tree:

  Rooted dated \`ape::phylo\` phylogeny.

- locations:

  Character or factor vector of tip locations (named by
  \`tree\$tip.label\` or in tip order; \`NA\` allowed).

- sparse:

  Logical; if \`TRUE\` (default), performs Fisher-calibrated \\L_0\\
  BIC/EBIC pruning to recover a sparse migration network.

- penalty:

  Character \`"bic"\` (default), \`"ebic"\`, or numeric \\L_0\\
  threshold on \\2 \Delta \ell\\ per retained symmetric route.

- max_iter:

  Maximum EM iterations per fit (default \`60L\`).

- ncores:

  Number of OpenMP threads (default \`1L\`).

## Value

An object of class \`"autoPhylo_geo_discrete"\` with estimated rate
matrix \`Q\`, active route adjacency \`active_routes\`,
\`expected_jumps\`, \`ancestral_probs\`, \`loglik\`, and \`elapsed\`.
