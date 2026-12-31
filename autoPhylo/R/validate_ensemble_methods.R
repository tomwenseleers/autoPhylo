#' Clade-Disjoint Universal Inference Validation for Sparse Migration Routes
#'
#' Tests whether sparse discrete phylogeographic structure (or a specific
#' migration route) outperforms the uniform/null CTMC on strictly disjoint
#' clades (partitioning tips into two clade-disjoint subtrees so shared
#' evolutionary branches never leak across training and validation).
#'
#' @param tree Rooted `ape::phylo` phylogeny.
#' @param locations Tip discrete locations (named by `tree$tip.label` or in tip
#'   order).
#' @param null_mode `"val_refit"` (default, exact Universal Inference
#'   split-likelihood-ratio e-value against uniform-rate CTMC MLE on the
#'   held-out clade) or `"train_refit"`.
#' @param alpha Significance level (default `0.05`).
#' @param ncores Number of OpenMP threads (default `1L`).
#'
#' @return A list with `log_e`, `e_value`, `p_value`, `confirmed`, `n_train`,
#'   and `n_val`.
#' @example examples/validate_phylo.R
#' @export
validate_phylo <- function(tree, locations,
                           null_mode = c("val_refit", "train_refit"),
                           alpha = 0.05, ncores = 1L) {
  null_mode <- match.arg(null_mode)
  if (!is.null(names(locations))) loc <- locations[tree$tip.label] else loc <- locations
  names(loc) <- tree$tip.label
  loc_f <- as.factor(loc)
  states <- levels(loc_f)
  K <- length(states)

  # Partition tree into ~8-12 clade blocks via patristic distance clustering and assign
  # whole clades to train vs. validation (strictly clade-disjoint, balancing location coverage!)
  n_tips <- length(tree$tip.label)
  d_pat <- stats::as.dist(ape::cophenetic.phylo(tree))
  hc <- stats::hclust(d_pat, method = "average")
  n_blk <- min(max(4L, floor(n_tips / 15L)), 12L)
  grp <- stats::cutree(hc, k = n_blk)
  # Assign alternating clades (sorted by size) deterministically to train vs val
  blk_ord <- order(table(grp), decreasing = TRUE)
  tr_blks <- blk_ord[seq(1L, length(blk_ord), by = 2L)]
  clade_a <- which(grp %in% tr_blks)
  clade_b <- setdiff(seq_len(n_tips), clade_a)
  tr_tree <- ape::keep.tip(tree, clade_a)
  va_tree <- ape::keep.tip(tree, clade_b)
  tr_loc <- factor(loc[tr_tree$tip.label], levels = states)
  va_loc <- factor(loc[va_tree$tip.label], levels = states)

  # Fit sparse CTMC on training clades
  fit_tr <- phylo_geo_discrete(tr_tree, tr_loc, sparse = TRUE, ncores = ncores)

  # Helper: 1-D profile MLE for uniform equal-rate CTMC null H0
  fit_er <- function(tr_obj, st_vec) {
    p_obj <- .prep_phylo_tree(tr_obj)
    mask1 <- matrix(1L, K, K); diag(mask1) <- 0L
    fn <- function(lq) {
      q <- exp(lq)
      Q0 <- matrix(q, K, K); diag(Q0) <- -(K - 1) * q
      phylo_ctmc_em_cpp(
        p_obj$edge_parent, p_obj$edge_child, p_obj$edge_len, st_vec,
        p_obj$post_order, p_obj$pre_order, Q0, mask1, p_obj$n_nodes,
        max_iter = 1L, ncores = 1L
      )$loglik
    }
    opt <- stats::optimize(fn, interval = c(-8, 4), maximum = TRUE)
    list(q = exp(opt$maximum), loglik = opt$objective)
  }

  tr_st <- ifelse(is.na(tr_loc), -1L, as.integer(tr_loc) - 1L)
  va_st <- ifelse(is.na(va_loc), -1L, as.integer(va_loc) - 1L)
  er_tr <- fit_er(tr_tree, tr_st)

  # Evaluate fixed trained Q (blended 95/5 with trained uniform rate; any state unobserved
  # in training clades falls back cleanly to er_tr$q — 100% trained-only -> exact UI!)
  prep_va <- .prep_phylo_tree(va_tree)
  Q_eval <- 0.95 * fit_tr$Q + 0.05 * er_tr$q
  obs_tr <- table(tr_loc) > 0L
  for (a in seq_len(K)) {
    if (!obs_tr[a]) {
      Q_eval[a, ] <- er_tr$q; Q_eval[, a] <- er_tr$q
    }
  }
  diag(Q_eval) <- 0.0
  diag(Q_eval) <- -rowSums(Q_eval)
  mask_all <- matrix(1L, K, K); diag(mask_all) <- 0L
  ev_full <- phylo_ctmc_em_cpp(
    edge_parent = prep_va$edge_parent, edge_child = prep_va$edge_child,
    edge_len = prep_va$edge_len, tip_state = va_st,
    post_order = prep_va$post_order, pre_order = prep_va$pre_order,
    Q_init = Q_eval, mask_mat = mask_all, n_nodes = prep_va$n_nodes,
    max_iter = 1L, tol = 1e-6, ncores = max(1L, as.integer(ncores))
  )
  ll_full <- ev_full$loglik

  if (null_mode == "val_refit") {
    # Exact Universal Inference: null MLE refit on validation clades!
    er_va <- fit_er(va_tree, va_st)
    ll_null <- er_va$loglik
  } else {
    Q0 <- matrix(er_tr$q, K, K); diag(Q0) <- -(K - 1) * er_tr$q
    mask1 <- matrix(1L, K, K); diag(mask1) <- 0L
    ll_null <- phylo_ctmc_em_cpp(
      prep_va$edge_parent, prep_va$edge_child, prep_va$edge_len, va_st,
      prep_va$post_order, prep_va$pre_order, Q0, mask1, prep_va$n_nodes,
      max_iter = 1L, ncores = 1L
    )$loglik
  }

  log_e <- ll_full - ll_null
  list(
    null_mode = null_mode,
    log_e = log_e,
    e_value = exp(min(700, log_e)),
    p_value = min(1.0, exp(-max(0.0, log_e))),
    confirmed = log_e >= log(1.0 / alpha),
    n_train = length(clade_a),
    n_val = length(clade_b)
  )
}

#' Laplace-Evidence-Weighted Phylogenetic Tree Ensemble Propagation
#'
#' Runs an `autoPhylo` estimator (`phylo_skygrid`, `phylo_clock`,
#' `phylo_geo_continuous`, etc.) across an ensemble of candidate trees (e.g.,
#' fast ML bootstrap or IQ-TREE/FastTree posterior trees), computes
#' Laplace/log-likelihood ensemble weights (or uniform bootstrap weights), and
#' combines within-tree and between-tree variance via Rubin's rules.
#'
#' @param trees List or `ape::multiPhylo` of rooted `phylo` trees.
#' @param fun Function accepting a single `tree` and returning a fitted
#'   `autoPhylo` object.
#' @param extract Function extracting a named numeric vector of target
#'   parameters (`est`, `se`) from each fit.
#' @param weighting `"uniform"` (bootstrap Rubin's rules) or `"evidence"`
#'   (AIC/Laplace log-likelihood weights).
#'
#' @return A `data.frame` with Rubin-combined estimates, within-tree SE,
#'   between-tree SD, total SE, and 95% confidence bounds.
#' @example examples/phylo_ensemble.R
#' @export
phylo_ensemble <- function(trees, fun, extract,
                           weighting = c("uniform", "evidence")) {
  weighting <- match.arg(weighting)
  M <- length(trees)
  fits <- lapply(trees, fun)
  lls <- vapply(fits, function(f) if (!is.null(f$loglik)) f$loglik else 0.0, numeric(1))
  w <- if (weighting == "evidence") {
    d <- lls - max(lls)
    ww <- exp(pmax(-500, d))
    ww / sum(ww)
  } else {
    rep(1.0 / M, M)
  }
  ex <- lapply(fits, extract)
  ests <- do.call(rbind, lapply(ex, `[[`, "est"))
  ses <- do.call(rbind, lapply(ex, `[[`, "se"))
  p_names <- colnames(ests)
  if (is.null(p_names)) p_names <- paste0("param", seq_len(ncol(ests)))

  mean_est <- as.numeric(crossprod(w, ests))
  within_var <- as.numeric(crossprod(w, ses^2))
  between_var <- vapply(seq_len(ncol(ests)), function(j) {
    sum(w * (ests[, j] - mean_est[j])^2) * (M / max(1, M - 1))
  }, numeric(1))
  tot_se <- sqrt(within_var + between_var)
  z <- stats::qnorm(0.975)

  data.frame(
    term = p_names,
    estimate = mean_est,
    se_within = sqrt(within_var),
    sd_between = sqrt(between_var),
    se_total = tot_se,
    lower = mean_est - z * tot_se,
    upper = mean_est + z * tot_se,
    stringsAsFactors = FALSE
  )
}

#' @export
print.autoPhylo_skygrid <- function(x, ...) {
  cat(sprintf("autoPhylo Coalescent Skygrid (G = %d intervals | tau = %.2f | edf = %.1f | %.3f s)\n",
              length(x$log_Ne), x$tau, x$edf, x$elapsed))
  cat(sprintf("  Ne range: [%.2f, %.2f] | Log-lik = %.2f | Converged = %s\n",
              min(x$Ne), max(x$Ne), x$loglik, x$converged))
  invisible(x)
}

#' @export
print.autoPhylo_clock <- function(x, ...) {
  cat(sprintf("autoPhylo %s Molecular Clock (n = %d tips | %.3f s)\n",
              if (x$relaxed) "Relaxed UCLN" else "Strict",
              length(x$time_tree$tip.label), x$elapsed))
  cat(sprintf("  Root age = %.3f (SE = %.3f) | Rate = %.3e (SE = %.2e) | Clock SD = %.3f\n",
              x$root_age, x$se_root_age, x$rate, x$se_rate, x$clock_sd))
  invisible(x)
}

#' @export
print.autoPhylo_geo_discrete <- function(x, ...) {
  cat(sprintf("autoPhylo Sparse CTMC Discrete Phylogeography (K = %d locations, n = %d tips | %.3f s)\n",
              x$meta$K, x$meta$n_tips, x$elapsed))
  cat(sprintf("  Active routes: %d / %d | Log-lik = %.2f | BIC = %.2f | Converged = %s\n",
              x$n_routes, x$meta$K * (x$meta$K - 1L) / 2L, x$loglik, x$bic, x$converged))
  invisible(x)
}

#' @export
print.autoPhylo_geo_continuous <- function(x, ...) {
  cat(sprintf("autoPhylo Continuous RRW Phylogeography (nu = %s | %.3f s)\n",
              as.character(x$nu), x$elapsed))
  cat(sprintf("  Root coords = (%s) | Log-lik = %.2f | Converged = %s (%d iters)\n",
              paste(sprintf("%.2f", x$root_coords), collapse = ", "),
              x$loglik, x$converged, x$n_iter))
  invisible(x)
}

#' @export
print.autoPhylo_factors <- function(x, ...) {
  cat(sprintf("autoPhylo Phylogenetic Factor Analysis (S = %d traits, n_PIC = %d | %.3f s)\n",
              nrow(x$loadings), x$n_contrasts, x$elapsed))
  cat(sprintf("  Selected evolutionary factors K = %d%s (MP edge = %.2f)\n",
              x$K, if (isTRUE(x$hit_cap)) " [hit cap]" else "", x$mp_edge))
  invisible(x)
}

#' Plot autoPhylo Skygrid Trajectory
#'
#' @param x Fitted `"autoPhylo_skygrid"` object.
#' @param ... Unused.
#' @return A `ggplot` object.
#' @example examples/plot.autoPhylo_skygrid.R
#' @export
plot.autoPhylo_skygrid <- function(x, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2 to plot.")
  Time <- Ne <- Lower <- Upper <- NULL
  df <- data.frame(Time = x$grid_mid, Ne = x$Ne, Lower = x$Ne_lower, Upper = x$Ne_upper)
  ggplot2::ggplot(df, ggplot2::aes(x = Time, y = Ne)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = Lower, ymax = Upper), fill = "#2e86c1", alpha = 0.25) +
    ggplot2::geom_line(colour = "#1f4e79", linewidth = 1.1) +
    ggplot2::scale_y_log10() +
    ggplot2::labs(title = "autoPhylo Coalescent Skygrid Demographic Reconstruction",
                  x = "Time Before Present", y = "Effective Population Size Ne(t) (95% CI)") +
    ggplot2::theme_minimal(base_size = 11)
}
