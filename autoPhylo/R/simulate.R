#' Simulate Phylodynamic, Relaxed-Clock, Discrete & Continuous Phylogeography & PFA Data
#'
#' Provides unified simulators across all five `autoPhylo` modules:
#' \itemize{
#'   \item `sim_skygrid_tree()`: Heterochronous coalescent tree under a
#'     time-varying demographic wave \eqn{N_e(t)}.
#'   \item `sim_clock_tree()`: Heterochronous viral phylogeny with true UCLN
#'     relaxed-clock branch rates and Poisson substitution counts.
#'   \item `sim_discrete_geo()`: Sparse symmetric CTMC migration network along
#'     a dated tree.
#'   \item `sim_continuous_geo()`: Heavy-tailed Student-\eqn{t} RRW spatial
#'     diffusion along a tree.
#'   \item `sim_phylo_factors()`: Low-rank \eqn{S}-trait Brownian phylogenetic
#'     factor data in \eqn{O(n S)}.
#' }
#'
#' @name sim_phylo
#' @param n_tips Number of tips (default `150L`).
#' @param Ne_fun Function mapping backward time \eqn{t \ge 0} to effective
#'   population size \eqn{N_e(t)}.
#' @param sampling_span Time window over which tips are sampled (default `3.0`).
#' @param seed Random seed (default `42L`).
#' @return A list containing the simulated `tree` and module-specific ground
#'   truth objects.
#' @example examples/sim_phylo.R
#' @export
sim_skygrid_tree <- function(n_tips = 150L,
                             Ne_fun = function(t) 5.0 + 45.0 * exp(-((t - 2.5)^2) / 1.2),
                             sampling_span = 3.0, seed = 42L) {
  if (!is.null(seed)) set.seed(seed)
  # Exact inhomogeneous coalescent via thinning (piecewise-constant max rate)
  tip_ages <- sort(stats::runif(n_tips, 0.0, sampling_span))
  tip_ages <- tip_ages - min(tip_ages)

  active <- integer(0)
  next_tip <- 1L
  next_node <- n_tips + 1L
  node_age <- numeric(2L * n_tips - 1L)
  node_age[seq_len(n_tips)] <- tip_ages
  edges <- matrix(0L, 2L * n_tips - 2L, 2L)
  elens <- numeric(2L * n_tips - 2L)
  e_idx <- 1L

  t_cur <- 0.0
  # Add tips at t = 0
  while (next_tip <= n_tips && tip_ages[next_tip] <= t_cur + 1e-12) {
    active <- c(active, next_tip); next_tip <- next_tip + 1L
  }
  Ne_min <- min(vapply(seq(0, 30, length.out = 200), Ne_fun, numeric(1)))
  Ne_min <- max(0.2, Ne_min)

  while (length(active) > 1L || next_tip <= n_tips) {
    t_next_tip <- if (next_tip <= n_tips) tip_ages[next_tip] else Inf
    k <- length(active)
    if (k < 2L) {
      t_cur <- t_next_tip
      active <- c(active, next_tip); next_tip <- next_tip + 1L
      next
    }
    rate_max <- 0.5 * k * (k - 1) / Ne_min
    dt <- stats::rexp(1L, rate_max)
    if (t_cur + dt >= t_next_tip) {
      t_cur <- t_next_tip
      active <- c(active, next_tip); next_tip <- next_tip + 1L
    } else {
      t_cur <- t_cur + dt
      # Thinning acceptance probability
      acc_p <- min(1.0, Ne_min / max(1e-6, Ne_fun(t_cur)))
      if (stats::runif(1L) < acc_p) {
        pair <- sample(active, 2L)
        u <- next_node; next_node <- next_node + 1L
        node_age[u] <- t_cur
        edges[e_idx, ] <- c(u, pair[1L]); elens[e_idx] <- max(1e-6, t_cur - node_age[pair[1L]]); e_idx <- e_idx + 1L
        edges[e_idx, ] <- c(u, pair[2L]); elens[e_idx] <- max(1e-6, t_cur - node_age[pair[2L]]); e_idx <- e_idx + 1L
        active <- c(setdiff(active, pair), u)
      }
    }
  }
  # Re-index internal nodes so root is n_tips + 1 (ape convention)
  root_old <- active[1L]
  map <- seq_len(2L * n_tips - 1L)
  int_old <- seq(n_tips + 1L, 2L * n_tips - 1L)
  int_ord <- c(root_old, setdiff(rev(int_old), root_old))
  for (i in seq_along(int_ord)) map[int_ord[i]] <- n_tips + i
  edges[, 1L] <- map[edges[, 1L]]
  edges[, 2L] <- map[edges[, 2L]]

  tr <- structure(list(
    edge = edges, edge.length = elens,
    tip.label = paste0("T", seq_len(n_tips)),
    Nnode = n_tips - 1L
  ), class = "phylo")
  tr <- ape::reorder.phylo(tr, "cladewise")
  list(tree = tr, tip_ages = tip_ages, root_age = node_age[root_old], Ne_fun = Ne_fun)
}

#' @rdname sim_phylo
#' @param rate_true Mean substitution rate per site per unit time (default `1e-3`).
#' @param clock_sd_true Log-normal relaxed clock SD (default `0.35`).
#' @param seq_len Alignment length in sites (default `3000`).
#' @export
sim_clock_tree <- function(n_tips = 120L, rate_true = 2e-3, clock_sd_true = 0.35,
                           seq_len = 3000, sampling_span = 4.0, seed = 42L) {
  sim <- sim_skygrid_tree(n_tips = n_tips, Ne_fun = function(t) 6.0,
                          sampling_span = sampling_span, seed = seed)
  time_tree <- sim$tree
  n_e <- nrow(time_tree$edge)
  z <- stats::rnorm(n_e, 0, clock_sd_true)
  r_e <- rate_true * exp(z - 0.5 * clock_sd_true^2)
  subs <- stats::rpois(n_e, lambda = seq_len * time_tree$edge.length * r_e)
  sub_tree <- time_tree
  sub_tree$edge.length <- pmax(1e-7, subs / seq_len)
  max_date <- 2025.0
  tip_dates <- stats::setNames(max_date - sim$tip_ages, time_tree$tip.label)
  list(sub_tree = sub_tree, time_tree = time_tree, tip_dates = tip_dates,
       root_age = sim$root_age, rate_true = rate_true, clock_sd_true = clock_sd_true,
       branch_rates = r_e, seq_len = seq_len)
}

#' @rdname sim_phylo
#' @param tree Optional dated `ape::phylo` tree (if `NULL`, simulates one).
#' @param K Number of discrete locations (default `10L`).
#' @param n_extra_routes Number of extra sparse non-tree corridors (default `4L`).
#' @param rate_route Migration rate on active corridors (default `0.35`).
#' @param null_uniform Logical; if `TRUE`, simulates under uniform equal-rate
#'   CTMC null (all pairs equal rate).
#' @export
sim_discrete_geo <- function(tree = NULL, n_tips = 200L, K = 10L,
                             n_extra_routes = 4L, rate_route = 0.35,
                             null_uniform = FALSE, seed = 42L) {
  if (!is.null(seed)) set.seed(seed)
  if (is.null(tree)) tree <- sim_skygrid_tree(n_tips = n_tips, Ne_fun = function(t) 4.0, seed = seed)$tree
  states <- paste0("L", seq_len(K))
  adj <- matrix(0L, K, K, dimnames = list(states, states))
  Q <- matrix(0.0, K, K, dimnames = list(states, states))
  if (isTRUE(null_uniform)) {
    q0 <- rate_route / max(1, K - 1)
    Q[] <- q0; diag(Q) <- -(K - 1) * q0
    adj[] <- 1L; diag(adj) <- 0L
  } else {
    # Connected backbone (path/hub) + sparse extra corridors
    for (k in seq_len(K - 1L)) {
      p <- if (k <= 3L) 1L else k
      adj[p, k + 1L] <- 1L; adj[k + 1L, p] <- 1L
    }
    zeros <- which(upper.tri(adj) & adj == 0L, arr.ind = TRUE)
    if (nrow(zeros) > 0L && n_extra_routes > 0L) {
      pick <- zeros[sample(seq_len(nrow(zeros)), min(n_extra_routes, nrow(zeros))), , drop = FALSE]
      for (r in seq_len(nrow(pick))) {
        adj[pick[r, 1L], pick[r, 2L]] <- 1L; adj[pick[r, 2L], pick[r, 1L]] <- 1L
      }
    }
    Q <- adj * rate_route
    diag(Q) <- -rowSums(Q)
  }

  # Exact CTMC simulation down the tree in pre-order
  prep <- .prep_phylo_tree(tree)
  eig <- eigen(Q, symmetric = TRUE)
  st_node <- integer(prep$n_nodes)
  st_node[prep$root + 1L] <- sample(seq_len(K), 1L)
  ch_edges <- split(seq_along(prep$edge_parent), prep$edge_parent)
  for (u in prep$pre_order) {
    ce <- ch_edges[[as.character(u)]]
    if (is.null(ce)) next
    su <- st_node[u + 1L]
    for (e in ce) {
      c <- prep$edge_child[e]
      dt <- prep$edge_len[e]
      P_e <- eig$vectors %*% diag(exp(pmin(0, eig$values * dt)), K, K) %*% t(eig$vectors)
      probs <- pmax(0, P_e[su, ]); probs <- probs / sum(probs)
      st_node[c + 1L] <- sample(seq_len(K), 1L, prob = probs)
    }
  }
  locs <- stats::setNames(states[st_node[seq_len(prep$n_tips)]], tree$tip.label)
  list(tree = tree, locations = locs, Q_true = Q, active_true = adj)
}

#' @rdname sim_phylo
#' @param Sigma_true \eqn{2 \times 2} continuous diffusion covariance matrix.
#' @param nu_true True heavy-tail Inv-Gamma df for branch scales (`Inf` = BM).
#' @export
sim_continuous_geo <- function(tree = NULL, n_tips = 200L,
                               Sigma_true = matrix(c(1.0, 0.4, 0.4, 0.8), 2L, 2L),
                               nu_true = 4.0, seed = 42L) {
  if (!is.null(seed)) set.seed(seed)
  if (is.null(tree)) tree <- sim_skygrid_tree(n_tips = n_tips, Ne_fun = function(t) 4.0, seed = seed)$tree
  prep <- .prep_phylo_tree(tree)
  D <- nrow(Sigma_true)
  L <- t(chol(Sigma_true))
  n_e <- length(prep$edge_len)
  tau_e <- if (is.infinite(nu_true)) rep(1.0, n_e) else (nu_true / 2) / stats::rgamma(n_e, nu_true / 2, 1.0)
  coords <- matrix(0.0, prep$n_nodes, D)
  coords[prep$root + 1L, ] <- c(0.0, 0.0)
  ch_edges <- split(seq_along(prep$edge_parent), prep$edge_parent)
  for (u in prep$pre_order) {
    ce <- ch_edges[[as.character(u)]]
    if (is.null(ce)) next
    for (e in ce) {
      c <- prep$edge_child[e]
      step <- as.numeric(L %*% stats::rnorm(D)) * sqrt(tau_e[e] * prep$edge_len[e])
      coords[c + 1L, ] <- coords[u + 1L, ] + step
    }
  }
  tip_coords <- coords[seq_len(prep$n_tips), , drop = FALSE]
  rownames(tip_coords) <- tree$tip.label
  colnames(tip_coords) <- c("lon", "lat")[seq_len(D)]
  list(tree = tree, coords = tip_coords, all_coords = coords,
       Sigma_true = Sigma_true, tau_true = tau_e)
}

#' @rdname sim_phylo
#' @param S Number of continuous traits (default `20L`).
#' @param K_true True number of evolutionary factors (default `3L`).
#' @export
sim_phylo_factors <- function(tree = NULL, n_tips = 200L, S = 20L, K_true = 3L, seed = 42L) {
  if (!is.null(seed)) set.seed(seed)
  if (is.null(tree)) tree <- sim_skygrid_tree(n_tips = n_tips, Ne_fun = function(t) 4.0, seed = seed)$tree
  prep <- .prep_phylo_tree(tree)
  if (K_true > 0L) {
    Lam <- matrix(stats::rnorm(S * K_true, 0, 1.0), S, K_true)
    Sig <- tcrossprod(Lam) + diag(0.5, S, S)
  } else {
    Lam <- matrix(0.0, S, 0L)
    Sig <- diag(1.0, S, S)
  }
  L <- t(chol(Sig))
  Y_all <- matrix(0.0, prep$n_nodes, S)
  ch_edges <- split(seq_along(prep$edge_parent), prep$edge_parent)
  for (u in prep$pre_order) {
    ce <- ch_edges[[as.character(u)]]
    if (is.null(ce)) next
    for (e in ce) {
      c <- prep$edge_child[e]
      Y_all[c + 1L, ] <- Y_all[u + 1L, ] + as.numeric(L %*% stats::rnorm(S)) * sqrt(prep$edge_len[e])
    }
  }
  Y <- Y_all[seq_len(prep$n_tips), , drop = FALSE]
  rownames(Y) <- tree$tip.label; colnames(Y) <- paste0("Trait", seq_len(S))
  list(tree = tree, Y = Y, Lambda_true = Lam, Sigma_true = Sig, K_true = K_true)
}
