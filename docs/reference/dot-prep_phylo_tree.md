# Internal Tree Indexing Helpers for O(n) Phylogenetic Traversals

Converts an \`ape::phylo\` tree into 0-based post-order and pre-order
arrays, parent pointers, and minimum internal node ages for linear-time
C++17 pruning and Kalman message passing.

## Usage

``` r
.prep_phylo_tree(tree, tip_ages = NULL)
```
