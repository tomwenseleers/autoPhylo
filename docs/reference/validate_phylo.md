# Clade-Disjoint Universal Inference Validation for Sparse Migration Routes

Tests whether sparse discrete phylogeographic structure (or a specific
migration route) outperforms the uniform/null CTMC on strictly disjoint
clades (partitioning tips into two clade-disjoint subtrees so shared
evolutionary branches never leak across training and validation).

## Usage

``` r
validate_phylo(
  tree,
  locations,
  null_mode = c("val_refit", "train_refit"),
  alpha = 0.05,
  ncores = 1L
)
```

## Arguments

- tree:

  Rooted \`ape::phylo\` phylogeny.

- locations:

  Tip discrete locations (named by \`tree\$tip.label\` or in tip order).

- null_mode:

  \`"val_refit"\` (default, exact Universal Inference
  split-likelihood-ratio e-value against uniform-rate CTMC MLE on the
  held-out clade) or \`"train_refit"\`.

- alpha:

  Significance level (default \`0.05\`).

- ncores:

  Number of OpenMP threads (default \`1L\`).

## Value

A list with \`log_e\`, \`e_value\`, \`p_value\`, \`confirmed\`,
\`n_train\`, and \`n_val\`.
