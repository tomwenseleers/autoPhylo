#' Internal Tree Indexing Helpers for O(n) Phylogenetic Traversals
#'
#' Converts an `ape::phylo` tree into 0-based post-order and pre-order arrays,
#' parent pointers, and minimum internal node ages for linear-time C++17
#' pruning and Kalman message passing.
#' @keywords internal
.prep_phylo_tree <- function(tree, tip_ages = NULL) {
  if (!inherits(tree, "phylo")) stop("tree must be an ape::phylo object.")
  if (!ape::is.rooted(tree)) stop("tree must be rooted.")
  n_tips <- length(tree$tip.label)
  n_int <- tree$Nnode
  n_nodes <- n_tips + n_int
  ed <- tree$edge
  elen <- tree$edge.length
  if (is.null(elen)) elen <- rep(1.0, nrow(ed))
  elen <- pmax(1e-8, as.numeric(elen))

  # 0-based node indices: tips 0..(n_tips-1), internals n_tips..(n_nodes-1)
  ep <- as.integer(ed[, 1L] - 1L)
  ec <- as.integer(ed[, 2L] - 1L)
  root <- as.integer(n_tips) # ape convention: root is n_tips + 1 (1-based) -> n_tips (0-based)
  if (!(root %in% ep)) {
    # Fallback: node that appears as parent but never as child
    root <- setdiff(unique(ep), unique(ec))[1L]
  }

  parent_of <- rep(-1L, n_nodes)
  children <- vector("list", n_nodes)
  for (e in seq_along(ep)) {
    p <- ep[e]; c <- ec[e]
    parent_of[c + 1L] <- p
    children[[p + 1L]] <- c(children[[p + 1L]], c)
  }

  # BFS pre-order of internal nodes (root first)
  pre <- integer(0)
  queue <- root
  while (length(queue) > 0L) {
    u <- queue[1L]; queue <- queue[-1L]
    if (u >= n_tips) pre <- c(pre, u)
    ch <- children[[u + 1L]]
    if (length(ch) > 0L) queue <- c(queue, ch)
  }
  post <- rev(pre)

  # Tip ages (age >= 0 before most recent tip)
  if (is.null(tip_ages)) {
    # Infer tip ages from tree node depths if heterochronous, else 0
    nd <- ape::node.depth.edgelength(tree)
    max_d <- max(nd[seq_len(n_tips)])
    ta <- pmax(0.0, max_d - nd[seq_len(n_tips)])
    if (max(ta) < 1e-6 * max(1.0, max_d)) ta[] <- 0.0
  } else {
    if (!is.null(names(tip_ages))) {
      ta <- as.numeric(tip_ages[tree$tip.label])
    } else {
      ta <- as.numeric(tip_ages)
    }
    ta <- ta - min(ta)
  }

  # Minimum valid age of every node = max descendant tip age
  min_age <- numeric(n_nodes)
  min_age[seq_len(n_tips)] <- ta
  for (u in post) {
    ch <- children[[u + 1L]]
    min_age[u + 1L] <- max(min_age[ch + 1L])
  }

  list(
    n_tips = n_tips, n_int = n_int, n_nodes = n_nodes, root = root,
    edge_parent = ep, edge_child = ec, edge_len = elen,
    parent_of = parent_of, pre_order = pre, post_order = post,
    tip_ages = ta, min_age = min_age, tip_labels = tree$tip.label
  )
}

#' Exact Coalescent Skygrid Demographic Reconstruction via Fellner-Schall REML
#'
#' Reconstructs piecewise-constant effective population size trajectories
#' \eqn{N_e(t)} from a dated phylogeny (isochronous or heterochronous viral
#' sampling) using exact Kingman coalescent sufficient statistics, GMRF
#' smoothing (`order = 1` or `2`), Fellner-Schall Wood REML precision
#' estimation, and exact observed Fisher confidence bands.
#'
#' @param tree A rooted dated `ape::phylo` phylogeny.
#' @param n_grid Integer number of Skygrid intervals between present (`0`) and
#'   `cutoff` (default `40L`).
#' @param cutoff Maximum time depth back from most recent tip (default `NULL` ->
#'   tree root height).
#' @param order GMRF difference order (`1L` random walk, default, or `2L`).
#' @param level Confidence band level (default `0.95`).
#'
#' @return An object of class `"autoPhylo_skygrid"` with `grid_mid`,
#'   `log_Ne`, `se_log_Ne`, `Ne`, `Ne_lower`, `Ne_upper`, `tau`, `edf`,
#'   `loglik`, and `elapsed`.
#'
#' @useDynLib autoPhylo, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom stats qnorm pnorm pt rnorm rexp rpois runif sd var cov setNames
#'   quantile
#' @example examples/phylo_skygrid.R
#' @export
phylo_skygrid <- function(tree, n_grid = 40L, cutoff = NULL, order = 1L, level = 0.95) {
  t0 <- proc.time()[["elapsed"]]
  n_tips <- length(tree$tip.label)
  nd <- ape::node.depth.edgelength(tree)
  max_d <- max(nd[seq_len(n_tips)])
  # Backward ages before most recent tip
  ages <- pmax(0.0, max_d - nd)
  tip_ages <- ages[seq_len(n_tips)]
  int_ages <- ages[(n_tips + 1L):(n_tips + tree$Nnode)]

  if (is.null(cutoff)) cutoff <- max(int_ages)
  G <- max(3L, as.integer(n_grid))
  breaks <- seq(0.0, cutoff, length.out = G + 1L)

  # Combine sampling events (+1 lineage) and coalescent events (-1 lineage) moving backward in time
  ev_t <- c(tip_ages, int_ages, breaks)
  ev_type <- c(rep(1L, length(tip_ages)), rep(-1L, length(int_ages)), rep(0L, length(breaks)))
  ord <- order(ev_t, -ev_type) # process sampling before coalescent at identical time
  ev_t <- ev_t[ord]; ev_type <- ev_type[ord]

  coal_counts <- numeric(G)
  coal_exposure <- numeric(G)
  k_lin <- 0L
  prev_t <- 0.0

  for (idx in seq_along(ev_t)) {
    t_cur <- ev_t[idx]
    if (t_cur > cutoff + 1e-10) break
    dt <- t_cur - prev_t
    if (dt > 1e-12 && k_lin >= 2L) {
      t_mid <- 0.5 * (prev_t + t_cur)
      g <- min(G, max(1L, findInterval(t_mid, breaks, rightmost.closed = TRUE)))
      coal_exposure[g] <- coal_exposure[g] + 0.5 * k_lin * (k_lin - 1.0) * dt
    }
    if (ev_type[idx] == 1L) {
      k_lin <- k_lin + 1L
    } else if (ev_type[idx] == -1L) {
      g <- min(G, max(1L, findInterval(t_cur, breaks, rightmost.closed = TRUE)))
      coal_counts[g] <- coal_counts[g] + 1.0
      k_lin <- max(0L, k_lin - 1L)
    }
    prev_t <- t_cur
  }

  fit <- phylo_skygrid_cpp(coal_counts, coal_exposure, gmrf_order = as.integer(order))
  z <- stats::qnorm(0.5 + 0.5 * level)
  mids <- 0.5 * (breaks[-length(breaks)] + breaks[-1L])
  elapsed <- proc.time()[["elapsed"]] - t0

  structure(list(
    grid_breaks = breaks,
    grid_mid = mids,
    coal_counts = coal_counts,
    coal_exposure = coal_exposure,
    log_Ne = fit$log_Ne,
    se_log_Ne = fit$se_log_Ne,
    Ne = exp(fit$log_Ne),
    Ne_lower = exp(fit$log_Ne - z * fit$se_log_Ne),
    Ne_upper = exp(fit$log_Ne + z * fit$se_log_Ne),
    vcov = fit$vcov,
    tau = fit$tau,
    edf = fit$edf,
    loglik = fit$loglik,
    reml_ll = fit$reml_ll,
    converged = fit$converged,
    elapsed = elapsed
  ), class = c("autoPhylo_skygrid", "autoPhylo"))
}

#' Linear-Time Relaxed Molecular Clock Dating with Cone Diffeomorphism
#'
#' Estimates node divergence ages, mean substitution rate \eqn{\mu}, and
#' uncorrelated log-normal (UCLN) relaxed-clock rate variation
#' \eqn{\sigma_{\text{clock}}} from a substitution-length phylogeny with
#' heterochronous tip sampling dates and/or root/rate calibrations. Uses an
#' exact \eqn{C^\infty} cone diffeomorphism guaranteeing \eqn{a_{\text{parent}} >
#' a_{\text{child}}} on every branch, exact 9-point Gauss-Hermite branch-rate
#' marginalisation, and \eqn{O(n)} reverse-mode analytical gradients inside
#' compiled C++17 OpenMP L-BFGS.
#'
#' @param tree Rooted `ape::phylo` tree with branch lengths in substitutions
#'   per site.
#' @param tip_dates Optional numeric vector of tip sampling dates (larger =
#'   more recent; e.g., calendar years) named by `tree$tip.label` or in tip
#'   order. Converted internally to backward ages before the most recent tip.
#' @param seq_len Sequence alignment length in sites (default `1000`).
#' @param relaxed Logical; `TRUE` (default) for uncorrelated log-normal (UCLN)
#'   relaxed clock, `FALSE` for strict molecular clock.
#' @param root_age_prior Optional numeric vector `c(mean, sd)` giving a soft
#'   Gaussian calibration prior on root age (recommended for contemporaneous
#'   tips).
#' @param rate_prior Optional numeric vector `c(mean, sd_log)` giving a
#'   log-normal prior on the mean substitution rate.
#' @param max_iter Maximum L-BFGS iterations (default `250L`).
#' @param ncores Number of OpenMP threads (default `1L`).
#'
#' @return An object of class `"autoPhylo_clock"` containing the dated
#'   `time_tree`, `node_ages`, `root_age`, `rate`, `clock_sd`, calibrated SEs,
#'   and posterior `branch_rates`.
#' @example examples/phylo_clock.R
#' @export
phylo_clock <- function(tree, tip_dates = NULL, seq_len = 1000,
                        relaxed = TRUE, root_age_prior = NULL,
                        rate_prior = NULL, max_iter = 250L, ncores = 1L) {
  t0 <- proc.time()[["elapsed"]]
  tip_ages <- NULL
  max_date <- 0.0
  if (!is.null(tip_dates)) {
    td <- if (!is.null(names(tip_dates))) as.numeric(tip_dates[tree$tip.label]) else as.numeric(tip_dates)
    max_date <- max(td)
    tip_ages <- max_date - td
  } else {
    tip_ages <- rep(0.0, length(tree$tip.label))
  }
  prep <- .prep_phylo_tree(tree, tip_ages = tip_ages)
  edge_subs <- pmax(0.0, prep$edge_len * as.numeric(seq_len))

  r_m <- if (!is.null(root_age_prior)) root_age_prior[1L] else -1.0
  r_s <- if (!is.null(root_age_prior)) root_age_prior[2L] else 1.0
  u_m <- if (!is.null(rate_prior)) rate_prior[1L] else -1.0
  u_s <- if (!is.null(rate_prior)) rate_prior[2L] else 1.0

  fit <- phylo_clock_cpp(
    edge_parent = prep$edge_parent, edge_child = prep$edge_child,
    edge_subs = edge_subs, tip_ages = prep$tip_ages, min_age = prep$min_age,
    pre_order = prep$pre_order, post_order = prep$post_order,
    parent_of = prep$parent_of, seq_len = as.numeric(seq_len),
    relaxed = isTRUE(relaxed),
    root_age_prior_mean = r_m, root_age_prior_sd = r_s,
    rate_prior_mean = u_m, rate_prior_sd = u_s,
    max_iter = as.integer(max_iter), tol = 1e-6,
    ncores = max(1L, as.integer(ncores))
  )

  # Observed covariance of (log(root_gap), log(rate), [log(clock_sd)])
  H <- 0.5 * (fit$H_key + t(fit$H_key))
  eig <- eigen(H, symmetric = TRUE)
  V_key <- eig$vectors %*% (t(eig$vectors) / pmax(eig$values, 1e-4))
  gap_r <- max(1e-8, fit$root_age - fit$root_min_age)
  se_root <- gap_r * sqrt(max(0, V_key[1L, 1L]))
  se_log_rate <- sqrt(max(0, V_key[2L, 2L]))
  se_rate <- fit$rate * se_log_rate
  se_clock_sd <- if (isTRUE(relaxed)) fit$clock_sd * sqrt(max(0, V_key[3L, 3L])) else NA_real_

  time_tree <- tree
  time_tree$edge.length <- fit$branch_times
  elapsed <- proc.time()[["elapsed"]] - t0

  structure(list(
    time_tree = time_tree,
    node_ages = fit$node_ages,
    root_age = fit$root_age,
    se_root_age = se_root,
    tmrca_date = max_date - fit$root_age,
    rate = fit$rate,
    se_rate = se_rate,
    clock_sd = fit$clock_sd,
    se_clock_sd = se_clock_sd,
    branch_rates = fit$branch_rates,
    vcov_key = V_key,
    loglik = fit$loglik,
    n_iter = fit$n_iter,
    converged = fit$converged,
    relaxed = isTRUE(relaxed),
    elapsed = elapsed
  ), class = c("autoPhylo_clock", "autoPhylo"))
}
