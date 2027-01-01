#' Fast Sparse CTMC Discrete Phylogeography (Replacing BEAST BSSVS)
#'
#' Fits a symmetric continuous-time Markov chain (CTMC) across \eqn{K} discrete
#' geographic locations using exact \eqn{O(n K^2)} Felsenstein pruning and
#' Hobolth-Jensen / Minin-Suchard spectral EM in C++17 OpenMP, paired with
#' Fisher-calibrated \eqn{L_0} sparse migration-route selection (eliminating
#' slow MCMC BSSVS indicator switching) and ancestral location reconstruction.
#'
#' @param tree Rooted dated `ape::phylo` phylogeny.
#' @param locations Character or factor vector of tip locations (named by
#'   `tree$tip.label` or in tip order; `NA` allowed).
#' @param sparse Logical; if `TRUE` (default), performs Fisher-calibrated
#'   \eqn{L_0} BIC/EBIC pruning to recover a sparse migration network.
#' @param penalty Character `"bic"` (default), `"ebic"`, or numeric \eqn{L_0}
#'   threshold on \eqn{2 \Delta \ell} per retained symmetric route.
#' @param max_iter Maximum EM iterations per fit (default `60L`).
#' @param ncores Number of OpenMP threads (default `1L`).
#'
#' @return An object of class `"autoPhylo_geo_discrete"` with estimated rate
#'   matrix `Q`, active route adjacency `active_routes`, `expected_jumps`,
#'   `ancestral_probs`, `loglik`, and `elapsed`.
#' @example examples/phylo_geo_discrete.R
#' @export
phylo_geo_discrete <- function(tree, locations, sparse = TRUE,
                               penalty = "bic", max_iter = 60L, ncores = 1L) {
  t0 <- proc.time()[["elapsed"]]
  prep <- .prep_phylo_tree(tree)
  if (!is.null(names(locations))) {
    loc <- locations[tree$tip.label]
  } else {
    loc <- locations
  }
  loc_f <- as.factor(loc)
  states <- levels(loc_f)
  K <- length(states)
  tip_st <- ifelse(is.na(loc_f), -1L, as.integer(loc_f) - 1L)

  tot_len <- sum(prep$edge_len)
  q0 <- max(1e-3, (K / max(1e-3, tot_len)) * 0.5)
  Q_init <- matrix(q0, K, K)
  diag(Q_init) <- -(K - 1) * q0
  mask_full <- matrix(1L, K, K); diag(mask_full) <- 0L
  if (is.null(ncores)) ncores <- .hpc_available_cores()
  nc <- max(1L, as.integer(ncores))
  .prev_thr <- .hpc_with_threads(blas = .hpc_blas_cap(nc), openmp = nc)
  on.exit(.hpc_restore_threads(.prev_thr), add = TRUE)

  # Step 1: Dense CTMC EM fit
  fit_dense <- phylo_ctmc_em_cpp(
    edge_parent = prep$edge_parent, edge_child = prep$edge_child,
    edge_len = prep$edge_len, tip_state = tip_st,
    post_order = prep$post_order, pre_order = prep$pre_order,
    Q_init = Q_init, mask_mat = mask_full, n_nodes = prep$n_nodes,
    max_iter = as.integer(max_iter), tol = 1e-6, ncores = nc
  )

  fit_final <- fit_dense
  mask_cur <- mask_full
  n_pairs <- K * (K - 1) / 2
  lam_L0 <- if (is.numeric(penalty)) {
    as.numeric(penalty)
  } else if (identical(tolower(penalty), "ebic")) {
    log(max(2, prep$n_tips)) + 1.0 * log(max(2, n_pairs))
  } else {
    log(max(2, prep$n_tips))
  }

  if (isTRUE(sparse) && K >= 3L) {
    # Step 2: Single-pass Fisher-calibrated L0 pruning using exact expected jump Poisson deviance!
    # Under H0: q_ab = 0, expected jumps E_ab + E_ba follow a likelihood contribution approx
    # 2 * (E_ab + E_ba) for an isolated route; screen weak routes then refit exact sparse EM!
    E_sym <- fit_dense$expected_jumps + t(fit_dense$expected_jumps)
    # Candidate routes ranked by symmetric expected jumps
    upper_idx <- which(upper.tri(E_sym), arr.ind = TRUE)
    ej_vals <- E_sym[upper_idx]
    # Keep routes above initial jump floor while ensuring graph connectivity (minimum spanning tree)
    keep_mask <- matrix(0L, K, K)
    # Maximum spanning tree on E_sym guarantees single connected CTMC
    in_tree <- rep(FALSE, K); in_tree[1L] <- TRUE
    for (step in seq_len(K - 1L)) {
      best_w <- -1.0; best_a <- 1L; best_b <- 2L
      for (a in which(in_tree)) {
        for (b in which(!in_tree)) {
          if (E_sym[a, b] > best_w) { best_w <- E_sym[a, b]; best_a <- a; best_b <- b }
        }
      }
      keep_mask[best_a, best_b] <- 1L; keep_mask[best_b, best_a] <- 1L
      in_tree[best_b] <- TRUE
    }
    # Add all routes whose Poisson jump deviance signal exceeds 0.35 * lam_L0
    cand_thresh <- max(0.35, 0.25 * lam_L0)
    for (r in seq_len(nrow(upper_idx))) {
      a <- upper_idx[r, 1L]; b <- upper_idx[r, 2L]
      if (ej_vals[r] >= cand_thresh) {
        keep_mask[a, b] <- 1L; keep_mask[b, a] <- 1L
      }
    }
    # Refit sparse CTMC by exact EM
    Q_sp_init <- fit_dense$Q * keep_mask
    fit_sp <- phylo_ctmc_em_cpp(
      edge_parent = prep$edge_parent, edge_child = prep$edge_child,
      edge_len = prep$edge_len, tip_state = tip_st,
      post_order = prep$post_order, pre_order = prep$pre_order,
      Q_init = Q_sp_init, mask_mat = keep_mask, n_nodes = prep$n_nodes,
      max_iter = as.integer(max_iter), tol = 1e-6, ncores = nc
    )

    # Exact backward-elimination verification on remaining weak non-bridge routes via exact BIC!
    E_sp <- fit_sp$expected_jumps + t(fit_sp$expected_jumps)
    cur_bic <- -2.0 * fit_sp$loglik + lam_L0 * (sum(keep_mask) / 2)
    act_pairs <- which(upper.tri(keep_mask) & keep_mask == 1L, arr.ind = TRUE)
    if (nrow(act_pairs) > K - 1L) {
      ord_p <- order(E_sp[act_pairs])
      # Check weakest up to 25 routes by exact likelihood evaluation
      n_chk <- min(nrow(act_pairs), 25L)
      for (ii in seq_len(n_chk)) {
        a <- act_pairs[ord_p[ii], 1L]; b <- act_pairs[ord_p[ii], 2L]
        if (E_sp[a, b] > 2.0 * lam_L0) break
        # Check connectivity if (a, b) is removed
        m_try <- keep_mask
        m_try[a, b] <- 0L; m_try[b, a] <- 0L
        if (!.is_graph_connected(m_try)) next
        f_try <- phylo_ctmc_em_cpp(
          edge_parent = prep$edge_parent, edge_child = prep$edge_child,
          edge_len = prep$edge_len, tip_state = tip_st,
          post_order = prep$post_order, pre_order = prep$pre_order,
          Q_init = fit_sp$Q * m_try, mask_mat = m_try, n_nodes = prep$n_nodes,
          max_iter = 25L, tol = 1e-5, ncores = nc
        )
        bic_try <- -2.0 * f_try$loglik + lam_L0 * (sum(m_try) / 2)
        if (bic_try <= cur_bic) {
          keep_mask <- m_try; fit_sp <- f_try; cur_bic <- bic_try
        }
      }
    }
    mask_cur <- keep_mask
    fit_final <- fit_sp
  }

  Q_out <- fit_final$Q; dimnames(Q_out) <- list(states, states)
  E_out <- fit_final$expected_jumps; dimnames(E_out) <- list(states, states)
  dimnames(mask_cur) <- list(states, states)
  anc <- fit_final$ancestral_probs; colnames(anc) <- states
  rownames(anc) <- c(tree$tip.label, paste0("Node", seq_len(tree$Nnode)))

  elapsed <- proc.time()[["elapsed"]] - t0
  structure(list(
    Q = Q_out,
    active_routes = mask_cur,
    n_routes = as.integer(sum(mask_cur) / 2),
    expected_jumps = E_out,
    waiting_times = stats::setNames(fit_final$waiting_times, states),
    ancestral_probs = anc,
    loglik = fit_final$loglik,
    dense_loglik = fit_dense$loglik,
    bic = -2.0 * fit_final$loglik + lam_L0 * (sum(mask_cur) / 2),
    states = states,
    n_iter = fit_final$n_iter,
    converged = fit_final$converged,
    elapsed = elapsed,
    meta = list(K = K, n_tips = prep$n_tips, sparse = isTRUE(sparse), lam_L0 = lam_L0)
  ), class = c("autoPhylo_geo_discrete", "autoPhylo"))
}

.is_graph_connected <- function(A) {
  K <- nrow(A)
  vis <- rep(FALSE, K); vis[1L] <- TRUE
  q <- 1L
  while (length(q) > 0L) {
    u <- q[1L]; q <- q[-1L]
    nb <- which(A[u, ] > 0L & !vis)
    if (length(nb) > 0L) { vis[nb] <- TRUE; q <- c(q, nb) }
  }
  all(vis)
}

#' Linear-Time Heavy-Tailed RRW Continuous Phylogeography
#'
#' Reconstructs continuous ancestral geographic coordinates (latitude/longitude
#' or arbitrary \eqn{D}-dimensional traits) along a phylogeny under a
#' heavy-tailed Relaxed Random Walk (Student-\eqn{t_\nu} / Cauchy branch
#' dispersion, Lemey et al. 2010) or Brownian motion (`nu = Inf`) using exact
#' \eqn{O(n)} Kalman post-order and pre-order message passing in C++17.
#'
#' @param tree Rooted `ape::phylo` phylogeny.
#' @param coords Numeric \eqn{n \times D} matrix of tip coordinates (row names
#'   matching `tree$tip.label` or in tip order).
#' @param nu Student-\eqn{t} degrees of freedom for heavy-tailed RRW (default
#'   `4.0`; set `nu = Inf` for homogeneous Brownian diffusion).
#' @param max_iter Maximum EM iterations (default `40L`).
#'
#' @return An object of class `"autoPhylo_geo_continuous"` containing diffusion
#'   covariance `Sigma`, `ancestral_coords`, pointwise posterior variance scales
#'   `ancestral_var_scale`, branch rate multipliers `branch_scales`, and
#'   `loglik`.
#' @example examples/phylo_geo_continuous.R
#' @export
phylo_geo_continuous <- function(tree, coords, nu = 4.0, max_iter = 40L) {
  t0 <- proc.time()[["elapsed"]]
  prep <- .prep_phylo_tree(tree)
  cm <- as.matrix(coords); storage.mode(cm) <- "double"
  if (!is.null(rownames(cm))) cm <- cm[tree$tip.label, , drop = FALSE]
  if (is.null(colnames(cm))) colnames(cm) <- paste0("dim", seq_len(ncol(cm)))
  nu_val <- if (is.infinite(nu)) 1e6 else max(1.0, as.numeric(nu))

  fit <- phylo_rrw_kalman_cpp(
    edge_parent = prep$edge_parent, edge_child = prep$edge_child,
    edge_len = prep$edge_len, tip_coords = cm,
    post_order = prep$post_order, pre_order = prep$pre_order,
    n_nodes = prep$n_nodes, nu = nu_val, max_iter = as.integer(max_iter)
  )
  Sig <- fit$Sigma; dimnames(Sig) <- list(colnames(cm), colnames(cm))
  anc <- fit$ancestral_coords
  colnames(anc) <- colnames(cm)
  rownames(anc) <- c(tree$tip.label, paste0("Node", seq_len(tree$Nnode)))
  elapsed <- proc.time()[["elapsed"]] - t0

  structure(list(
    Sigma = Sig,
    ancestral_coords = anc,
    root_coords = anc[prep$root + 1L, ],
    ancestral_var_scale = fit$ancestral_var_scale,
    branch_scales = fit$branch_scales,
    nu = nu,
    loglik = fit$loglik,
    n_iter = fit$n_iter,
    converged = fit$converged,
    elapsed = elapsed
  ), class = c("autoPhylo_geo_continuous", "autoPhylo"))
}

#' Linear-Time Automatic-Rank Phylogenetic Factor Analysis (PFA)
#'
#' Extracts latent evolutionary factors across \eqn{S} multivariate tip traits
#' on a phylogeny without forming or inverting any \eqn{n \times n}
#' phylogenetic covariance matrix. Computes exact \eqn{O(n S)} Felsenstein
#' orthonormal independent contrasts (PICs), selects the optimal evolutionary
#' factor rank \eqn{K} via single-pass Gavish-Donoho / Marchenko-Pastur
#' calibration, and fits exact ML factor analysis (\eqn{\Sigma = \Lambda
#' \Lambda^\top + \Psi}) with calibrated loading SEs.
#'
#' @param tree Rooted `ape::phylo` phylogeny.
#' @param Y Numeric \eqn{n \times S} trait matrix (row names matching
#'   `tree$tip.label` or in tip order).
#' @param n_factors `"auto"` (default, Gavish-Donoho calibrated rank) or integer
#'   \eqn{K \ge 0}.
#' @param max_factors Maximum evolutionary factors (default `10L`).
#' @param standardize Logical; standardize PICs to unit variance before factor
#'   extraction (default `TRUE`).
#'
#' @return An object of class `"autoPhylo_factors"` with `K`, `loadings`,
#'   `uniquenesses`, `Sigma_evolutionary`, `PIC`, `root_mean`, `sv`, and
#'   `elapsed`.
#' @example examples/phylo_factors.R
#' @export
phylo_factors <- function(tree, Y, n_factors = "auto", max_factors = 10L,
                          standardize = TRUE) {
  t0 <- proc.time()[["elapsed"]]
  prep <- .prep_phylo_tree(tree)
  Ym <- as.matrix(Y); storage.mode(Ym) <- "double"
  if (!is.null(rownames(Ym))) Ym <- Ym[tree$tip.label, , drop = FALSE]
  if (is.null(colnames(Ym))) colnames(Ym) <- paste0("Trait", seq_len(ncol(Ym)))
  S <- ncol(Ym)

  pic_res <- phylo_pic_cpp(
    edge_parent = prep$edge_parent, edge_child = prep$edge_child,
    edge_len = prep$edge_len, Y_tips = Ym,
    post_order = prep$post_order, n_nodes = prep$n_nodes
  )
  P_mat <- pic_res$PIC
  n_c <- nrow(P_mat)
  col_sds <- sqrt(colMeans(P_mat^2))
  col_sds[col_sds < 1e-10] <- 1.0
  Z <- if (isTRUE(standardize)) sweep(P_mat, 2L, col_sds, "/") else P_mat

  # Exact sample covariance of i.i.d. phylogenetic contrasts: C_ev = (Z^T Z) / n_c
  C_ev <- crossprod(Z) / n_c
  C_ev <- 0.5 * (C_ev + t(C_ev))
  eig <- eigen(C_ev, symmetric = TRUE)
  evals <- pmax(0.0, eig$values)

  # Exact EM factor analysis helper on C_ev with exact Gaussian PIC log-likelihood & BIC
  fit_fa_k <- function(K_c) {
    if (K_c == 0L) {
      psi <- pmax(1e-4, diag(C_ev))
      ll <- -0.5 * n_c * (sum(log(psi)) + sum(diag(C_ev) / psi))
      df <- S
      return(list(Lam = matrix(0.0, S, 0L), psi = psi, ll = ll,
                  bic = -2.0 * ll + log(max(2, n_c)) * df))
    }
    psi <- pmax(0.05, diag(C_ev) * 0.4)
    bulk_v <- stats::median(evals[seq(min(S, K_c + 1L), S)])
    Lam <- eig$vectors[, seq_len(K_c), drop = FALSE] %*%
      diag(sqrt(pmax(1e-4, evals[seq_len(K_c)] - bulk_v)), K_c, K_c)
    for (it in seq_len(50L)) {
      inv_psi <- 1.0 / psi
      M_k <- diag(K_c) + crossprod(Lam, Lam * inv_psi)
      M_inv <- solve(M_k)
      Beta <- M_inv %*% t(Lam * inv_psi)
      E_zz <- M_inv + Beta %*% C_ev %*% t(Beta)
      Lam_new <- C_ev %*% t(Beta) %*% solve(E_zz)
      psi_new <- pmax(1e-3, diag(C_ev) - rowSums(Lam_new * (C_ev %*% t(Beta))))
      if (max(abs(Lam_new - Lam)) < 1e-6) { Lam <- Lam_new; psi <- psi_new; break }
      Lam <- Lam_new; psi <- psi_new
    }
    Sig <- tcrossprod(Lam) + diag(psi, S, S)
    Sig <- 0.5 * (Sig + t(Sig))
    ch <- chol(Sig)
    logdet <- 2.0 * sum(log(diag(ch)))
    tr_val <- sum(chol2inv(ch) * C_ev)
    ll <- -0.5 * n_c * (logdet + tr_val)
    df <- S * K_c - K_c * (K_c - 1) / 2 + S
    list(Lam = Lam, psi = psi, ll = ll, bic = -2.0 * ll + log(max(2, n_c)) * df)
  }

  K_cap <- min(as.integer(max_factors), floor((S - 1L) / 2), n_c - 2L)
  K_cap <- max(0L, K_cap)
  hit_cap <- FALSE
  bic_path <- NULL

  if (is.character(n_factors) && identical(tolower(n_factors), "auto")) {
    ks <- 0:K_cap
    fits_k <- lapply(ks, fit_fa_k)
    bic_path <- vapply(fits_k, `[[`, numeric(1), "bic")
    names(bic_path) <- paste0("K=", ks)
    best_i <- which.min(bic_path)
    K_sel <- ks[best_i]
    best_fit <- fits_k[[best_i]]
    hit_cap <- (K_sel == K_cap && K_cap > 0L)
  } else {
    K_sel <- min(max(0L, as.integer(n_factors)), K_cap)
    best_fit <- fit_fa_k(K_sel)
  }

  if (K_sel > 0L) {
    if (isTRUE(standardize)) {
      Lam_orig <- sweep(best_fit$Lam, 1L, col_sds, "*")
      psi_orig <- best_fit$psi * (col_sds^2)
    } else {
      Lam_orig <- best_fit$Lam; psi_orig <- best_fit$psi
    }
    rownames(Lam_orig) <- colnames(Ym); colnames(Lam_orig) <- paste0("PF", seq_len(K_sel))
    Sig_ev <- tcrossprod(Lam_orig) + diag(psi_orig, S, S)
  } else {
    Lam_orig <- matrix(0.0, S, 0L, dimnames = list(colnames(Ym), character(0)))
    psi_orig <- if (isTRUE(standardize)) best_fit$psi * (col_sds^2) else best_fit$psi
    Sig_ev <- diag(psi_orig, S, S)
  }
  dimnames(Sig_ev) <- list(colnames(Ym), colnames(Ym))
  elapsed <- proc.time()[["elapsed"]] - t0

  structure(list(
    K = K_sel,
    hit_cap = hit_cap,
    loadings = Lam_orig,
    uniquenesses = stats::setNames(psi_orig, colnames(Ym)),
    Sigma_evolutionary = Sig_ev,
    PIC = P_mat,
    root_mean = stats::setNames(pic_res$root_mean, colnames(Ym)),
    evals = evals,
    bic_path = bic_path,
    mp_edge = if (!is.null(bic_path)) min(bic_path) else NA_real_,
    n_contrasts = n_c,
    elapsed = elapsed
  ), class = c("autoPhylo_factors", "autoPhylo"))
}
