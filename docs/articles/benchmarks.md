# Competitor Benchmarks, Real HIV-1 Phylodynamics & 1,000-Tip Outbreak Pipeline

All benchmark results reproduce directly from
`benchmarks/01_simulation_benchmarks.R`,
`benchmarks/02_empirical_and_outbreak1000.R`, and
`benchmarks/03_competitor_benchmarks.R`.

## 1. Real DRC HIV-1 Epidemic & Head-to-Head CRAN Competitor Suite

- **Real DRC HIV-1 Epidemic
  ([`ape::hivtree.newick`](https://rdrr.io/pkg/ape/man/hivtree.html),
  193 tips):**
  [`phylo_skygrid()`](https://tomwenseleers.github.io/autoPhylo/reference/phylo_skygrid.md)
  reconstructs the smooth exponential expansion ($`N_e \to 610.1`$,
  $`\hat{\tau}=2.05`$, $`\text{edf}=17.7`$) with exact REML 95%
  confidence bands in `<0.01 s`.
- **Relaxed Molecular Dating ($`n = 1{,}000`$, 5 kb):** `autoPhylo`
  finishes in **0.14 s** (**0.2% rate error, 0.1% root error**), running
  **12.5x faster than `treedater`** (`1.75 s`, 2.2% / 3.5% error) and
  **1,055x faster than
  [`ape::chronos`](https://rdrr.io/pkg/ape/man/chronos.html)**
  (`147.68 s`).
- **Discrete CTMC Phylogeography ($`n = 300`$, $`K = 4..20`$):**
  `autoPhylo` runs **72x–124x faster than
  [`ape::ace`](https://rdrr.io/pkg/ape/man/ace.html)** and
  **2,000x–2,061x faster than
  [`phytools::fitMk`](https://rdrr.io/pkg/phytools/man/fitMk.html)**
  while improving BIC by **47.7–65.9 points** ($`K=6`$: `0.02 s`
  vs. `1.43 s` and `41.22 s`; $`K=20`$: `0.09 s` where dense solvers
  stall).
- **$`O(n)`$ PFA vs. $`O(n^3)`$ Dense VCV ($`S = 25`$ traits):** Stays
  flat at **0.04–0.05 s** across $`n = 100 \to 1{,}000`$ tips with exact
  rank $`K=3/3`$, running **3.8x faster than
  [`phytools::phyl.pca`](https://rdrr.io/pkg/phytools/man/phyl.pca.html)**
  (`0.19 s`) at $`n=1{,}000`$.

![Real DRC HIV-1 Skygrid and CRAN competitor
benchmarks](figures/fig3_competitor_and_hiv.png)

Real DRC HIV-1 Skygrid and CRAN competitor benchmarks

## 2. Adversarial Five-Module Validation & Clade-Disjoint FWER

1.  **Coalescent Skygrid (20 reps, $`n = 200`$):** **97.8%** pointwise
    95% CI coverage, `cor(log Ne) = 0.970`, **0.003 s**.
2.  **UCLN Relaxed Molecular Clock (20 reps, $`n = 120`$, 3 kb):** Rate
    relative RMSE **9.8%**, root relative RMSE **15.2%** in **0.04 s**
    (pair with
    [`phylo_ensemble()`](https://tomwenseleers.github.io/autoPhylo/reference/phylo_ensemble.md)
    on short alignments to propagate full topological and rate
    uncertainty via Rubin’s rules).
3.  **Sparse Discrete CTMC ($`K = 10`$, 15 reps):** **F1 = 0.880**
    (Precision **0.934**, Recall **0.835**), BIC gain **+172.4** in
    **0.16 s**; **100 clade-disjoint null replicates = 0/100 (0.0%)**
    false positives under exact Universal Inference.
4.  **Heavy-Tailed RRW ($`\nu = 3`$, 20 reps):** Ancestral RMSE
    **0.378** vs. **0.445** Brownian ($`r = 0.9913`$, **0.003 s**).
5.  **$`O(n)`$ PFA (25 traits):** **15/15** exact null ($`K=0`$) and
    **15/15** exact signal ($`K=3`$) rank recovery ($`r = 0.9943`$,
    **0.043 s**).

![Five-module adversarial simulation
benchmarks](figures/fig1_phylo_simulation.png)

Five-module adversarial simulation benchmarks

## 3. Real Biological Trees & 1,000-Tip Viral Outbreak Pipeline (2.65 s Total)

- **Real DNA
  ([`ape::woodmouse`](https://rdrr.io/pkg/ape/man/woodmouse.html),
  20-tree bootstrap Rubin ensemble):** `0.06 s` (`rate = 0.00895`, total
  SE `0.00339`).
- **Real Mammalian Traits
  ([`ape::carnivora`](https://rdrr.io/pkg/ape/man/carnivora.html), 10
  traits):**
  [`phylo_factors()`](https://tomwenseleers.github.io/autoPhylo/reference/phylo_factors.md)
  runs in `0.03 s`, selecting exact $`K = 2`$ axes.
- **1,000-Tip / 25-Location / 30-Trait Two-Wave Viral Outbreak:** All
  five modules complete in **2.65 s total on 8 threads** (Skygrid
  `0.01 s`, 10 kb UCLN `0.17 s` \[0.5% rate error\], 25-location sparse
  CTMC `2.42 s` \[F1 = `0.800`, clade UI $`\log e = +98.3`$\], RRW
  `0.01 s`, 30-trait PFA `0.04 s` \[exact $`K=4/4`$\]).

![1,000-tip viral outbreak pipeline and real Carnivora
PFA](figures/fig2_outbreak1000_and_empirical.png)

1,000-tip viral outbreak pipeline and real Carnivora PFA
