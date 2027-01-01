# autoPhylo: Fast Linear-Time Phylodynamics, Relaxed Clocks, Sparse Phylogeography & Phylogenetic Factor Analysis

**`autoPhylo`** (v0.2.0) is a zero-dependency, multithreaded R/C++17 OpenMP package delivering **linear-time $O(n)$ penalised maximum-likelihood and empirical-Bayes** implementations of the five flagship BEAST phylodynamic and phylogeographic workflows---reducing multi-day MCMC runs to **seconds on a laptop**.

* **Documentation & Vignettes:** https://tomwenseleers.github.io/autoPhylo/
* **GitHub Repository:** https://github.com/tomwenseleers/autoPhylo
* **Preliminary manuscript draft (potential target journal: *Molecular Biology and Evolution*, 18 pp.):** [autoPhylo.pdf](autoPhylo-paper/autoPhylo.pdf)

## Five Unified Linear-Time $O(n)$ Modules

1. **Coalescent Skygrid Demographic Reconstruction (`phylo_skygrid()`):** Exact Kingman coalescent sufficient statistics + GMRF smoothing + Fellner--Schall REML precision + exact observed Fisher 95% confidence bands.
2. **Relaxed Molecular Clock Dating (`phylo_clock()`):** Heterochronous UCLN relaxed clocks via an exact $C^\infty$ node-age cone diffeomorphism, 9-point Gauss--Hermite branch-rate marginalisation, and $O(n)$ reverse-mode adjoint L-BFGS.
3. **Sparse CTMC Discrete Phylogeography (`phylo_geo_discrete()`, replacing BEAST BSSVS):** $O(n K^2)$ Felsenstein pruning + Hobolth--Jensen / Minin--Suchard spectral EM in OpenMP + Fisher-calibrated $L_0$ BIC sparse route pruning + clade-disjoint Universal Inference e-values (`validate_phylo()`).
4. **Heavy-Tailed RRW Continuous Phylogeography (`phylo_geo_continuous()`):** $O(n D)$ Felsenstein upward + Kalman downward message passing for Student-$t_\nu$ / Cauchy Relaxed Random Walks (zero $O(n^3)$ VCV inversions).
5. **Automatic-Rank Phylogenetic Factor Analysis (`phylo_factors()`) & Tree Ensembles (`phylo_ensemble()`):** $O(n S)$ Felsenstein orthonormal independent contrasts (PICs) + exact PIC-EM BIC rank selection + Rubin's-rules bootstrap tree pooling.

## Installation

```r
remotes::install_github("tomwenseleers/autoPhylo", subdir = "autoPhylo")
```

## Head-to-Head Competitor Benchmarks & Real DRC HIV-1 Epidemic

| Module / Benchmark | `autoPhylo` v0.2.0 | CRAN Competitors | Speedup & Accuracy |
|---|---:|---:|---|
| **Real DRC HIV-1 (`hivtree.newick`, 193 tips)** | **<0.01 s** (REML + 95% CI) | `ape::skyline` (unsmoothed) | Smooth expansion ($N_e \to 610.1$, $\text{edf}=17.7$) |
| **UCLN Clock ($n=1{,}000$, 5 kb)** | **0.14 s** (**0.2% rate / 0.1% root err**) | `treedater`: 1.75 s (`2.2% / 3.5%`); `ape::chronos`: 147.68 s | **12.5x faster than `treedater`, 1,055x faster than `chronos`** |
| **Discrete CTMC ($K=6, n=300$)** | **0.02 s** (`BIC = 436.0`) | `ape::ace`: 1.43 s (`483.7`); `phytools::fitMk`: 41.22 s (`487.3`) | **72x--2,061x faster**, **47.7--51.3 BIC gain** |
| **Discrete CTMC ($K=10 / 20, n=300$)** | **0.04 s / 0.09 s** (`BIC = 582.2`) | `ape::ace` ($K=10$): 4.95 s (`648.1`); stalls at $K=20$ | **124x faster**, **65.9 BIC gain** |
| **$O(n)$ PFA ($n=1{,}000, S=25$)** | **0.05 s** (exact auto $K=3/3$) | `phytools::phyl.pca`: 0.19 s ($O(n^3)$) | **3.8x faster** + automatic rank test |

![Real DRC HIV-1 Skygrid and CRAN head-to-head benchmarks](autoPhylo/man/figures/fig3_competitor_and_hiv.png)

## Adversarial Validation & 1,000-Tip Viral Outbreak Pipeline (2.65 s Total)

* **5-Module Adversarial Benchmarks:** Skygrid **97.8%** 95% CI coverage (`0.003 s`); Sparse CTMC **F1 = 0.880** (`BIC +172.4`) with **0/100** clade-disjoint null FWER; Heavy-tailed RRW RMSE **0.378** vs. **0.445** Brownian (`r = 0.9913`); $O(n)$ PFA **15/15** exact null & **15/15** exact signal rank (`r = 0.9943`).
* **Full 1,000-Tip / 25-Location / 30-Trait Two-Wave Viral Outbreak:** All five modules finish in **2.65 seconds total on 8 threads** (Skygrid `0.01 s`, 10 kb UCLN `0.17 s` [0.5% rate error], 25-location sparse CTMC `2.42 s` [F1 = `0.800`, clade UI $\log e = +98.3$], RRW `0.01 s`, 30-trait PFA `0.04 s` [exact $K=4/4$]).

![Five-module adversarial phylodynamic simulation benchmarks](autoPhylo/man/figures/fig1_phylo_simulation.png)
![1,000-tip 2-wave epidemic Skygrid, real Carnivora PFA, and 5-module pipeline runtimes](autoPhylo/man/figures/fig2_outbreak1000_and_empirical.png)

## Citation

To cite **autoPhylo** in publications, please use the software citation and/or the accompanying preliminary manuscript draft (also available via `citation("autoPhylo")` in R and on the [Authors and Citation](https://tomwenseleers.github.io/autoPhylo/authors.html#citation) page):

**Author(s):** Tom Wenseleers (KU Leuven)

**R package:**

> Wenseleers T (2027). *autoPhylo: Fast Penalised-ML Phylodynamics, Relaxed Clocks, Sparse Phylogeography and Phylogenetic Factor Analysis*. R package version 0.2.0, <https://tomwenseleers.github.io/autoPhylo/>.

```bibtex
@Manual{autophylo_pkg,
  title  = {autoPhylo: Fast Penalised-ML Phylodynamics, Relaxed Clocks, Sparse Phylogeography and Phylogenetic Factor Analysis},
  author = {Tom Wenseleers},
  year   = {2027},
  note   = {R package version 0.2.0},
  url    = {https://tomwenseleers.github.io/autoPhylo/}
}
```

**Preliminary manuscript draft (tentative title):**

> Wenseleers T (2027). *autoPhylo: Linear-Time Penalised Maximum-Likelihood Phylodynamics, Relaxed Clocks, Sparse Phylogeography, and Phylogenetic Factor Analysis*. Preliminary manuscript draft, KU Leuven. Available at <https://github.com/tomwenseleers/autoPhylo/blob/main/autoPhylo-paper/autoPhylo.pdf>.

```bibtex
@Misc{autophylo_paper,
  title        = {autoPhylo: Linear-Time Penalised Maximum-Likelihood Phylodynamics, Relaxed Clocks, Sparse Phylogeography, and Phylogenetic Factor Analysis},
  author       = {Tom Wenseleers},
  year         = {2027},
  howpublished = {Preliminary manuscript draft, KU Leuven},
  url          = {https://github.com/tomwenseleers/autoPhylo/blob/main/autoPhylo-paper/autoPhylo.pdf}
}
```

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimise and refactor code and help draft the documentation and manuscript. The key ideas and methodological decisions are the author's own, and the author takes full responsibility for the work presented here.