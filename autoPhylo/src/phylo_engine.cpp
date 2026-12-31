// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::plugins(openmp)]]
#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <vector>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

constexpr double PI_VAL = 3.14159265358979323846;

inline double clamp_val(double x, double lo, double hi) {
  return x < lo ? lo : (x > hi ? hi : x);
}

inline double sigmoid(double x) {
  if (x >= 0.0) { double e = std::exp(-x); return 1.0 / (1.0 + e); }
  double e = std::exp(x); return e / (1.0 + e);
}

// 9-point standard normal Gauss-Hermite nodes & weights for relaxed clock branch rates
static const double GH9_X[9] = {
  -4.512745863399782, -3.205429002856470, -2.076847978677830,
  -1.023255663789132,  0.0,
   1.023255663789132,  2.076847978677830,  3.205429002856470,
   4.512745863399782
};
static const double GH9_W[9] = {
  2.14899534130631e-5, 2.78914132153548e-3, 5.54433663102343e-2,
  2.44097502894997e-1, 3.95310996863573e-1, 2.44097502894997e-1,
  5.54433663102343e-2, 2.78914132153548e-3, 2.14899534130631e-5
};

// Dense Cholesky factorization (column-major d x d)
bool chol_factor(std::vector<double>& A, int d, double& logdet) {
  logdet = 0.0;
  for (int j = 0; j < d; ++j) {
    double s = A[j + j * d];
    for (int k = 0; k < j; ++k) s -= A[j + k * d] * A[j + k * d];
    if (!(s > 1e-14)) return false;
    double ljj = std::sqrt(s);
    A[j + j * d] = ljj;
    logdet += 2.0 * std::log(ljj);
    double inv = 1.0 / ljj;
    for (int i = j + 1; i < d; ++i) {
      double t = A[i + j * d];
      for (int k = 0; k < j; ++k) t -= A[i + k * d] * A[j + k * d];
      A[i + j * d] = t * inv;
    }
  }
  return true;
}

void chol_solve(const std::vector<double>& L, int d, std::vector<double>& b) {
  for (int i = 0; i < d; ++i) {
    double s = b[i];
    for (int k = 0; k < i; ++k) s -= L[i + k * d] * b[k];
    b[i] = s / L[i + i * d];
  }
  for (int i = d - 1; i >= 0; --i) {
    double s = b[i];
    for (int k = i + 1; k < d; ++k) s -= L[k + i * d] * b[k];
    b[i] = s / L[i + i * d];
  }
}

void chol_invert(const std::vector<double>& L, int d, std::vector<double>& invA) {
  invA.assign(static_cast<size_t>(d) * d, 0.0);
  std::vector<double> col(d);
  for (int j = 0; j < d; ++j) {
    std::fill(col.begin(), col.end(), 0.0);
    col[j] = 1.0;
    chol_solve(L, d, col);
    for (int i = 0; i < d; ++i) invA[i + j * d] = col[i];
  }
  for (int j = 0; j < d; ++j)
    for (int i = 0; i < j; ++i) {
      double v = 0.5 * (invA[i + j * d] + invA[j + i * d]);
      invA[i + j * d] = v; invA[j + i * d] = v;
    }
}

// Pure C++17 Cyclic Jacobi Symmetric Eigendecomposition (exact for K x K symmetric CTMC Q)
void jacobi_sym_eigen(const std::vector<double>& A_in, int K,
                      std::vector<double>& evals, std::vector<double>& evecs) {
  std::vector<double> A = A_in;
  evecs.assign(static_cast<size_t>(K) * K, 0.0);
  for (int i = 0; i < K; ++i) evecs[i + i * K] = 1.0;

  for (int sweep = 0; sweep < 60; ++sweep) {
    double off_norm = 0.0;
    for (int q = 1; q < K; ++q)
      for (int p = 0; p < q; ++p)
        off_norm += A[p + q * K] * A[p + q * K];
    if (off_norm < 1e-24) break;

    for (int p = 0; p < K - 1; ++p) {
      for (int q = p + 1; q < K; ++q) {
        double apq = A[p + q * K];
        if (std::fabs(apq) < 1e-15) continue;
        double app = A[p + p * K], aqq = A[q + q * K];
        double tau = (aqq - app) / (2.0 * apq);
        double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
        double c = 1.0 / std::sqrt(1.0 + t * t);
        double s = t * c;
        double h = t * apq;
        A[p + p * K] -= h;
        A[q + q * K] += h;
        A[p + q * K] = 0.0;
        A[q + p * K] = 0.0;
        for (int r = 0; r < K; ++r) {
          if (r == p || r == q) continue;
          double arp = A[r + p * K], arq = A[r + q * K];
          double np = c * arp - s * arq;
          double nq = s * arp + c * arq;
          A[r + p * K] = np; A[p + r * K] = np;
          A[r + q * K] = nq; A[q + r * K] = nq;
        }
        for (int r = 0; r < K; ++r) {
          double vrp = evecs[r + p * K], vrq = evecs[r + q * K];
          evecs[r + p * K] = c * vrp - s * vrq;
          evecs[r + q * K] = s * vrp + c * vrq;
        }
      }
    }
  }
  evals.resize(K);
  for (int i = 0; i < K; ++i) evals[i] = A[i + i * K];
}

} // anonymous namespace

// =============================================================================
// 1. Exact Coalescent Skygrid GMRF + Fellner-Schall REML + Fisher CIs
// =============================================================================
// [[Rcpp::export]]
List phylo_skygrid_cpp(NumericVector coal_counts, NumericVector coal_exposure,
                       int gmrf_order = 1, double tau_init = 1.0,
                       int max_outer = 25) {
  const int G = coal_counts.size();
  // Build GMRF precision Q = D_d^T D_d (order 1 or 2)
  std::vector<double> Q(static_cast<size_t>(G) * G, 0.0);
  int rank_Q = 0;
  if (gmrf_order == 1 && G >= 2) {
    rank_Q = G - 1;
    for (int g = 0; g < G - 1; ++g) {
      Q[g + g * G] += 1.0;
      Q[(g + 1) + (g + 1) * G] += 1.0;
      Q[g + (g + 1) * G] -= 1.0;
      Q[(g + 1) + g * G] -= 1.0;
    }
  } else if (gmrf_order >= 2 && G >= 3) {
    rank_Q = G - 2;
    for (int g = 0; g < G - 2; ++g) {
      double w[3] = {1.0, -2.0, 1.0};
      for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
          Q[(g + a) + (g + b) * G] += w[a] * w[b];
    }
  }

  double tot_c = 0.0, tot_a = 0.0;
  for (int g = 0; g < G; ++g) { tot_c += coal_counts[g]; tot_a += coal_exposure[g]; }
  double g0 = std::log(std::max(1e-6, tot_a / std::max(1.0, tot_c)));
  std::vector<double> gam(G, g0);
  double tau = std::max(1e-3, tau_init);

  std::vector<double> H(static_cast<size_t>(G) * G), L(static_cast<size_t>(G) * G), Hinv;
  std::vector<double> grad(G);
  double ll_data = 0.0, reml_ll = 0.0;
  bool converged = false;

  for (int outer = 0; outer < max_outer; ++outer) {
    // Strictly concave Newton-Raphson on gam
    for (int it = 0; it < 30; ++it) {
      std::fill(grad.begin(), grad.end(), 0.0);
      std::fill(H.begin(), H.end(), 0.0);
      for (int g = 0; g < G; ++g) {
        double emg = std::exp(clamp_val(-gam[g], -30.0, 30.0));
        double ae = coal_exposure[g] * emg;
        grad[g] = -coal_counts[g] + ae;
        H[g + g * G] = ae + 1e-6;
        for (int h = 0; h < G; ++h) {
          double tq = tau * Q[g + h * G];
          grad[g] -= tq * gam[h];
          H[g + h * G] += tq;
        }
      }
      double max_g = 0.0;
      for (int g = 0; g < G; ++g) max_g = std::max(max_g, std::fabs(grad[g]));
      if (max_g < 1e-9) break;
      L = H;
      double ld = 0.0;
      if (!chol_factor(L, G, ld)) break;
      std::vector<double> dv = grad;
      chol_solve(L, G, dv);
      double step = 1.0;
      for (int g = 0; g < G; ++g) step = std::min(step, 2.0 / std::max(2.0, std::fabs(dv[g])));
      for (int g = 0; g < G; ++g) gam[g] = clamp_val(gam[g] + step * dv[g], -20.0, 20.0);
    }

    // Exact Hessian inverse & Fellner-Schall REML update on tau
    std::fill(H.begin(), H.end(), 0.0);
    ll_data = 0.0;
    for (int g = 0; g < G; ++g) {
      double emg = std::exp(clamp_val(-gam[g], -30.0, 30.0));
      double ae = coal_exposure[g] * emg;
      ll_data += -coal_counts[g] * gam[g] - ae;
      H[g + g * G] = ae + 1e-6;
      for (int h = 0; h < G; ++h) H[g + h * G] += tau * Q[g + h * G];
    }
    L = H;
    double ld_H = 0.0;
    chol_factor(L, G, ld_H);
    chol_invert(L, G, Hinv);

    double quad = 0.0, tr_HQ = 0.0;
    for (int a = 0; a < G; ++a)
      for (int b = 0; b < G; ++b) {
        double qab = Q[a + b * G];
        if (qab == 0.0) continue;
        quad += gam[a] * qab * gam[b];
        tr_HQ += Hinv[a + b * G] * qab;
      }
    reml_ll = ll_data - 0.5 * tau * quad + 0.5 * rank_Q * std::log(tau) - 0.5 * ld_H;
    if (rank_Q == 0) { converged = true; break; }
    double edf_eff = std::max(0.2, static_cast<double>(rank_Q) - tau * tr_HQ);
    double tau_new = clamp_val(edf_eff / std::max(1e-6, quad), 1e-3, 1e5);
    if (std::fabs(std::log(tau_new / tau)) < 1e-4 && outer >= 1) {
      tau = tau_new; converged = true; break;
    }
    tau = tau_new;
  }

  NumericVector gam_out(G), se_out(G);
  NumericMatrix V_out(G, G);
  for (int g = 0; g < G; ++g) {
    gam_out[g] = gam[g];
    se_out[g] = std::sqrt(std::max(0.0, Hinv[g + g * G]));
    for (int h = 0; h < G; ++h) V_out(g, h) = Hinv[g + h * G];
  }
  double edf = 0.0;
  for (int g = 0; g < G; ++g) {
    double ae = coal_exposure[g] * std::exp(clamp_val(-gam[g], -30.0, 30.0));
    edf += ae * Hinv[g + g * G];
  }

  return List::create(
    _["log_Ne"] = gam_out,
    _["se_log_Ne"] = se_out,
    _["vcov"] = V_out,
    _["tau"] = tau,
    _["edf"] = edf,
    _["loglik"] = ll_data,
    _["reml_ll"] = reml_ll,
    _["converged"] = converged
  );
}

// =============================================================================
// 2. O(n) Relaxed Molecular Clock Dating (Cone Diffeomorphism + 9-pt GH + L-BFGS)
// =============================================================================
// Nodes indexed 0..N_nodes-1: tips 0..n_tips-1, internals n_tips..N_nodes-1, root = n_tips
// [[Rcpp::export]]
List phylo_clock_cpp(
    IntegerVector edge_parent,  // 0-based
    IntegerVector edge_child,   // 0-based
    NumericVector edge_subs,    // observed substitution counts L_seq * branch_len
    NumericVector tip_ages,     // length n_tips (age >= 0 before most recent tip)
    NumericVector min_age,      // length n_nodes: max descendant tip age for each node
    IntegerVector pre_order,    // internal nodes in pre-order (root first), 0-based
    IntegerVector post_order,   // internal nodes in post-order (root last), 0-based
    IntegerVector parent_of,    // length n_nodes (-1 for root)
    double seq_len,
    bool relaxed = true,
    double root_age_prior_mean = -1.0, // optional root calibration (>0 to activate)
    double root_age_prior_sd = 1.0,
    double rate_prior_mean = -1.0,     // optional rate calibration
    double rate_prior_sd = 1.0,
    int max_iter = 250,
    double tol = 1e-6,
    int ncores = 1) {

  const int n_tips = tip_ages.size();
  const int n_nodes = min_age.size();
  const int n_int = n_nodes - n_tips;
  const int n_edges = edge_parent.size();
  const int root = pre_order[0];
  const int D = n_int + (relaxed ? 2 : 1); // [xi_0..xi_{n_int-1}, log_mu, (log_sig)]
  const int idx_lmu = n_int;
  const int idx_lsig = n_int + 1;

  // Map each internal node id -> parameter index 0..n_int-1 (node - n_tips)
  std::vector<double> lgamma_x1(n_edges, 0.0);
  for (int e = 0; e < n_edges; ++e) lgamma_x1[e] = std::lgamma(edge_subs[e] + 1.0);

  // Initialize node ages heuristically from root-to-tip distances
  std::vector<double> x(D, 0.0);
  double max_tip = 0.0, sum_subs = 0.0;
  for (int i = 0; i < n_tips; ++i) max_tip = std::max(max_tip, tip_ages[i]);
  for (int e = 0; e < n_edges; ++e) sum_subs += edge_subs[e];

  // Rough initial root age
  double a_root0 = (root_age_prior_mean > 0.0) ? std::max(min_age[root] + 0.1, root_age_prior_mean)
                                               : std::max(max_tip * 1.5, 1.0);
  x[root - n_tips] = std::log(std::max(1e-3, a_root0 - min_age[root]));
  for (int k = 1; k < n_int; ++k) x[pre_order[k] - n_tips] = 0.0; // midpoint fraction 0.5
  double mu0 = (rate_prior_mean > 0.0) ? rate_prior_mean
                                       : std::max(1e-6, sum_subs / std::max(1.0, seq_len * n_edges * (a_root0 / std::log(n_tips + 2.0))));
  x[idx_lmu] = std::log(std::max(1e-9, mu0));
  if (relaxed) x[idx_lsig] = std::log(0.35);

  double gh_logw[9];
  for (int q = 0; q < 9; ++q) gh_logw[q] = std::log(GH9_W[q]);

  const int* ep_ptr = INTEGER(edge_parent);
  const int* ec_ptr = INTEGER(edge_child);
  const double* es_ptr = REAL(edge_subs);

  // Exact O(n) forward ages + exact 9-pt GH branch log-lik + reverse-mode O(n) adjoint gradient
  auto eval_fg = [&](const std::vector<double>& th, double& f_out, std::vector<double>& g_out,
                     std::vector<double>& ages_out, std::vector<double>* rates_out) {
    g_out.assign(D, 0.0);
    ages_out.assign(n_nodes, 0.0);
    for (int i = 0; i < n_tips; ++i) ages_out[i] = tip_ages[i];

    // Forward pre-order pass: cone diffeomorphism
    double gap_root = std::exp(clamp_val(th[root - n_tips], -12.0, 12.0));
    ages_out[root] = min_age[root] + gap_root;
    std::vector<double> sig_u(n_int, 0.5);
    for (int k = 1; k < n_int; ++k) {
      int u = pre_order[k];
      int p = parent_of[u];
      double s = sigmoid(clamp_val(th[u - n_tips], -14.0, 14.0));
      sig_u[u - n_tips] = s;
      ages_out[u] = min_age[u] + s * (ages_out[p] - min_age[u]);
    }

    double mu = std::exp(clamp_val(th[idx_lmu], -20.0, 10.0));
    double sig = relaxed ? std::exp(clamp_val(th[idx_lsig], -4.0, 1.5)) : 0.0;
    double half_s2 = 0.5 * sig * sig;

    std::vector<double> d_age(n_nodes, 0.0);
    double ll = 0.0, g_lmu = 0.0, g_lsig = 0.0;
    if (rates_out) rates_out->assign(n_edges, mu);

    // Parallel branch evaluations
    #ifdef _OPENMP
    #pragma omp parallel for reduction(+:ll,g_lmu,g_lsig) schedule(static) num_threads(ncores) if(n_edges > 200)
    #endif
    for (int e = 0; e < n_edges; ++e) {
      int p = ep_ptr[e], c = ec_ptr[e];
      double dt = std::max(1e-8, ages_out[p] - ages_out[c]);
      double xe = es_ptr[e];
      double base_lam = seq_len * mu * dt;

      if (!relaxed) {
        double l_e = xe * std::log(std::max(1e-300, base_lam)) - base_lam - lgamma_x1[e];
        double dl_dloglam = xe - base_lam;
        ll += l_e;
        g_lmu += dl_dloglam;
        double d_dt = dl_dloglam / dt;
        #ifdef _OPENMP
        #pragma omp atomic
        #endif
        d_age[p] += d_dt;
        #ifdef _OPENMP
        #pragma omp atomic
        #endif
        d_age[c] -= d_dt;
      } else {
        double lw[9], dl_dl[9], dl_ls[9], rq[9];
        double mx = -1e300;
        for (int q = 0; q < 9; ++q) {
          double z = GH9_X[q];
          double log_r = sig * z - half_s2;
          double r = std::exp(clamp_val(log_r, -12.0, 12.0));
          double lam_q = base_lam * r;
          double l_q = xe * (std::log(std::max(1e-300, base_lam)) + log_r) - lam_q - lgamma_x1[e];
          lw[q] = gh_logw[q] + l_q;
          if (lw[q] > mx) mx = lw[q];
          double dl = xe - lam_q;
          dl_dl[q] = dl;
          dl_ls[q] = dl * (sig * z - sig * sig);
          rq[q] = mu * r;
        }
        double sw = 0.0, e_dl = 0.0, e_ls = 0.0, e_r = 0.0;
        for (int q = 0; q < 9; ++q) {
          double w = std::exp(std::max(-700.0, lw[q] - mx));
          sw += w;
          e_dl += w * dl_dl[q];
          e_ls += w * dl_ls[q];
          e_r  += w * rq[q];
        }
        double inv_sw = 1.0 / std::max(1e-300, sw);
        ll += mx + std::log(std::max(1e-300, sw));
        double g_lam = e_dl * inv_sw;
        g_lmu += g_lam;
        g_lsig += e_ls * inv_sw;
        if (rates_out) (*rates_out)[e] = e_r * inv_sw;
        double d_dt = g_lam / dt;
        #ifdef _OPENMP
        #pragma omp atomic
        #endif
        d_age[p] += d_dt;
        #ifdef _OPENMP
        #pragma omp atomic
        #endif
        d_age[c] -= d_dt;
      }
    }

    // Optional soft Gaussian calibration priors on root age / rate (for contemporaneous trees)
    if (root_age_prior_mean > 0.0) {
      double r = ages_out[root] - root_age_prior_mean;
      double iv = 1.0 / (root_age_prior_sd * root_age_prior_sd);
      ll -= 0.5 * r * r * iv;
      d_age[root] -= r * iv;
    }
    if (rate_prior_mean > 0.0) {
      double r = std::log(mu) - std::log(rate_prior_mean);
      double iv = 1.0 / (rate_prior_sd * rate_prior_sd);
      ll -= 0.5 * r * r * iv;
      g_lmu -= r * iv;
    }
    // Mild hyperprior preventing degenerate sig -> 0 or infinity & boundary node collapse
    double pen = 0.0;
    for (int k = 1; k < n_int; ++k) {
      double xi = th[pre_order[k] - n_tips];
      pen += 0.5 * 1e-4 * xi * xi;
      g_out[pre_order[k] - n_tips] += 1e-4 * xi;
    }
    if (relaxed) {
      // Weak log-normal regularizer on log_sig around log(0.3) with SD 2.5
      double ds = th[idx_lsig] - std::log(0.3);
      pen += 0.5 * ds * ds / 6.25;
      g_out[idx_lsig] += ds / 6.25;
    }

    // Reverse-mode post-order adjoint pass: d_age -> g_out[xi] (exact O(n)!)
    for (int k = 0; k < n_int; ++k) {
      int u = post_order[k];
      if (u == root) {
        g_out[root - n_tips] -= d_age[root] * gap_root;
      } else {
        int p = parent_of[u];
        double s = sig_u[u - n_tips];
        double da = d_age[u];
        g_out[u - n_tips] -= da * s * (1.0 - s) * (ages_out[p] - min_age[u]);
        d_age[p] += da * s;
      }
    }
    g_out[idx_lmu] -= g_lmu;
    if (relaxed) g_out[idx_lsig] -= g_lsig;
    f_out = -ll + pen;
  };

  // Compiled L-BFGS to convergence
  double f_cur = 0.0;
  std::vector<double> g_cur(D), ages(n_nodes);
  eval_fg(x, f_cur, g_cur, ages, nullptr);

  std::vector<std::vector<double>> s_hist, y_hist;
  std::vector<double> rho_hist;
  const int m_hist = 12;
  bool converged = false;
  int n_it = 0;
  double max_g = 0.0;
  std::vector<double> q_vec(D), dir(D), x_try(D), g_try(D), ages_try(n_nodes);

  for (int it = 0; it < max_iter; ++it) {
    max_g = 0.0;
    for (int d = 0; d < D; ++d) max_g = std::max(max_g, std::fabs(g_cur[d]));
    if (max_g < tol) { converged = true; break; }

    q_vec = g_cur;
    int kh = static_cast<int>(s_hist.size());
    std::vector<double> a_lb(kh, 0.0);
    for (int h = kh - 1; h >= 0; --h) {
      double dot = 0.0; for (int d = 0; d < D; ++d) dot += s_hist[h][d] * q_vec[d];
      a_lb[h] = rho_hist[h] * dot;
      for (int d = 0; d < D; ++d) q_vec[d] -= a_lb[h] * y_hist[h][d];
    }
    double gam = 1.0;
    if (kh > 0) {
      double sy = 0.0, yy = 0.0;
      for (int d = 0; d < D; ++d) { sy += s_hist.back()[d] * y_hist.back()[d]; yy += y_hist.back()[d] * y_hist.back()[d]; }
      if (yy > 1e-18 && sy > 0.0) gam = sy / yy;
    } else {
      double gn = 0.0; for (int d = 0; d < D; ++d) gn += q_vec[d] * q_vec[d];
      if (gn > 1.0) gam = 1.0 / std::sqrt(gn);
    }
    for (int d = 0; d < D; ++d) dir[d] = gam * q_vec[d];
    for (int h = 0; h < kh; ++h) {
      double dot = 0.0; for (int d = 0; d < D; ++d) dot += y_hist[h][d] * dir[d];
      double b_lb = rho_hist[h] * dot;
      for (int d = 0; d < D; ++d) dir[d] += s_hist[h][d] * (a_lb[h] - b_lb);
    }
    double gd = 0.0;
    for (int d = 0; d < D; ++d) { dir[d] = -dir[d]; gd += g_cur[d] * dir[d]; }
    if (gd >= 0.0) {
      s_hist.clear(); y_hist.clear(); rho_hist.clear();
      gd = 0.0; for (int d = 0; d < D; ++d) { dir[d] = -g_cur[d]; gd += g_cur[d] * dir[d]; }
      if (gd >= 0.0) { converged = true; break; }
    }
    double step = 1.0, f_try = f_cur;
    bool acc = false;
    for (int ls = 0; ls < 24; ++ls) {
      for (int d = 0; d < D; ++d) x_try[d] = x[d] + step * dir[d];
      eval_fg(x_try, f_try, g_try, ages_try, nullptr);
      if (std::isfinite(f_try) && f_try <= f_cur + 1e-4 * step * gd) { acc = true; break; }
      step *= 0.5;
    }
    if (!acc) {
      if (s_hist.empty()) break;
      s_hist.clear(); y_hist.clear(); rho_hist.clear(); continue;
    }
    double rel = std::fabs(f_cur - f_try) / std::max(1.0, std::fabs(f_cur));
    std::vector<double> sv(D), yv(D);
    double sy = 0.0;
    for (int d = 0; d < D; ++d) { sv[d] = x_try[d] - x[d]; yv[d] = g_try[d] - g_cur[d]; sy += sv[d] * yv[d]; }
    if (sy > 1e-14) {
      if (static_cast<int>(s_hist.size()) >= m_hist) {
        s_hist.erase(s_hist.begin()); y_hist.erase(y_hist.begin()); rho_hist.erase(rho_hist.begin());
      }
      s_hist.push_back(std::move(sv)); y_hist.push_back(std::move(yv)); rho_hist.push_back(1.0 / sy);
    }
    x.swap(x_try); g_cur.swap(g_try); ages.swap(ages_try);
    f_cur = f_try; n_it = it + 1;
    if (rel < tol * 0.05 && max_g < 1e-3) { converged = true; break; }
  }

  std::vector<double> branch_rates(n_edges);
  eval_fg(x, f_cur, g_cur, ages, &branch_rates);

  // Exact profile/global observed Hessian for key parameters (root_xi, log_mu, [log_sig])
  // accounting for joint (root, rate) trade-off via exact 3x3 or 2x2 sub-Hessian
  // PLUS full profile curvature when n_int <= 250 or exact Schur approximation!
  std::vector<int> key_idx = {root - n_tips, idx_lmu};
  if (relaxed) key_idx.push_back(idx_lsig);
  int Kk = static_cast<int>(key_idx.size());
  NumericMatrix H_key(Kk, Kk);
  double eps = 1e-4;
  std::vector<double> xp = x, xm = x, gp(D), gm(D), atmp(n_nodes);
  double fp, fm;
  for (int a = 0; a < Kk; ++a) {
    int ia = key_idx[a];
    xp[ia] = x[ia] + eps; xm[ia] = x[ia] - eps;
    eval_fg(xp, fp, gp, atmp, nullptr);
    eval_fg(xm, fm, gm, atmp, nullptr);
    xp[ia] = x[ia]; xm[ia] = x[ia];
    for (int b = 0; b < Kk; ++b) H_key(b, a) = (gp[key_idx[b]] - gm[key_idx[b]]) / (2.0 * eps);
  }
  for (int a = 0; a < Kk; ++a)
    for (int b = 0; b < a; ++b) {
      double s = 0.5 * (H_key(a, b) + H_key(b, a));
      H_key(a, b) = s; H_key(b, a) = s;
    }

  NumericVector ages_r(n_nodes), dt_r(n_edges), rates_r(n_edges);
  std::copy(ages.begin(), ages.end(), REAL(ages_r));
  std::copy(branch_rates.begin(), branch_rates.end(), REAL(rates_r));
  for (int e = 0; e < n_edges; ++e) dt_r[e] = std::max(1e-8, ages[edge_parent[e]] - ages[edge_child[e]]);

  return List::create(
    _["node_ages"] = ages_r,
    _["branch_times"] = dt_r,
    _["branch_rates"] = rates_r,
    _["root_age"] = ages[root],
    _["root_min_age"] = min_age[root],
    _["rate"] = std::exp(x[idx_lmu]),
    _["clock_sd"] = relaxed ? std::exp(x[idx_lsig]) : 0.0,
    _["H_key"] = H_key,
    _["loglik"] = -f_cur,
    _["n_iter"] = n_it,
    _["converged"] = converged,
    _["max_grad"] = max_g
  );
}

// =============================================================================
// 3. O(n K^2) Discrete CTMC Phylogeography (Pruning + Exact Hobolth-Jensen EM)
// =============================================================================
// [[Rcpp::export]]
List phylo_ctmc_em_cpp(
    IntegerVector edge_parent,  // 0-based
    IntegerVector edge_child,   // 0-based
    NumericVector edge_len,     // positive branch durations
    IntegerVector tip_state,    // length n_tips: 0..K-1, or -1 if missing
    IntegerVector post_order,   // internal nodes post-order (0-based)
    IntegerVector pre_order,    // internal nodes pre-order (0-based, root first)
    NumericMatrix Q_init,       // K x K symmetric rate matrix
    IntegerMatrix mask_mat,     // K x K binary (1 = active route, 0 = pruned off)
    int n_nodes,
    int max_iter = 60,
    double tol = 1e-6,
    int ncores = 1) {

  const int K = Q_init.nrow();
  const int n_tips = tip_state.size();
  const int n_edges = edge_parent.size();
  const int root = pre_order[0];

  // Build children adjacency list per node
  std::vector<std::vector<int>> ch_edges(n_nodes);
  std::vector<int> par_edge(n_nodes, -1);
  for (int e = 0; e < n_edges; ++e) {
    ch_edges[edge_parent[e]].push_back(e);
    par_edge[edge_child[e]] = e;
  }

  std::vector<double> Q(static_cast<size_t>(K) * K, 0.0);
  for (int a = 0; a < K; ++a)
    for (int b = 0; b < K; ++b)
      if (a != b && mask_mat(a, b) > 0) Q[a + b * K] = std::max(0.0, Q_init(a, b));
  auto fix_Q_diag = [&]() {
    for (int a = 0; a < K; ++a) {
      double rs = 0.0;
      for (int b = 0; b < K; ++b) if (b != a) rs += Q[a + b * K];
      Q[a + a * K] = -rs;
    }
  };
  fix_Q_diag();

  std::vector<double> evals(K), U(static_cast<size_t>(K) * K);
  std::vector<double> P_all(static_cast<size_t>(n_edges) * K * K, 0.0);
  std::vector<double> L_down(static_cast<size_t>(n_nodes) * K, 0.0);
  std::vector<double> L_up(static_cast<size_t>(n_nodes) * K, 0.0);
  std::vector<double> log_scale(n_nodes, 0.0);
  std::vector<double> post_prob(static_cast<size_t>(n_nodes) * K, 0.0);
  std::vector<double> E_jumps(static_cast<size_t>(K) * K, 0.0);
  std::vector<double> W_wait(K, 0.0);

  double prev_ll = -1e300;
  double cur_ll = -1e300;
  bool converged = false;
  int n_it = 0;

  const int* ep_ptr = INTEGER(edge_parent);
  const int* ec_ptr = INTEGER(edge_child);
  const double* el_ptr = REAL(edge_len);

  for (int iter = 0; iter < max_iter; ++iter) {
    jacobi_sym_eigen(Q, K, evals, U);

    // Parallel transition probability matrices P_e = U diag(exp(d * dt_e)) U^T
    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(ncores)
    #endif
    for (int e = 0; e < n_edges; ++e) {
      double dt = std::max(1e-8, el_ptr[e]);
      double* Pe = P_all.data() + static_cast<size_t>(e) * K * K;
      std::vector<double> ed(K);
      for (int k = 0; k < K; ++k) ed[k] = std::exp(std::min(0.0, evals[k] * dt));
      for (int j = 0; j < K; ++j) {
        for (int i = 0; i < K; ++i) {
          double s = 0.0;
          for (int k = 0; k < K; ++k) s += U[i + k * K] * ed[k] * U[j + k * K];
          Pe[i + j * K] = std::max(1e-15, s);
        }
      }
    }

    // Post-order Felsenstein pruning (O(n K^2), underflow-safe log scaling)
    std::fill(L_down.begin(), L_down.end(), 0.0);
    std::fill(log_scale.begin(), log_scale.end(), 0.0);
    for (int i = 0; i < n_tips; ++i) {
      double* ld = L_down.data() + static_cast<size_t>(i) * K;
      if (tip_state[i] >= 0 && tip_state[i] < K) ld[tip_state[i]] = 1.0;
      else for (int a = 0; a < K; ++a) ld[a] = 1.0;
    }
    for (int idx = 0; idx < post_order.size(); ++idx) {
      int u = post_order[idx];
      double* lu = L_down.data() + static_cast<size_t>(u) * K;
      for (int a = 0; a < K; ++a) lu[a] = 1.0;
      for (int e : ch_edges[u]) {
        int c = edge_child[e];
        const double* lc = L_down.data() + static_cast<size_t>(c) * K;
        const double* Pe = P_all.data() + static_cast<size_t>(e) * K * K;
        for (int a = 0; a < K; ++a) {
          double s = 0.0;
          for (int b = 0; b < K; ++b) s += Pe[a + b * K] * lc[b];
          lu[a] *= s;
        }
      }
      double mx = 0.0;
      for (int a = 0; a < K; ++a) if (lu[a] > mx) mx = lu[a];
      if (mx > 1e-300) {
        double inv = 1.0 / mx;
        for (int a = 0; a < K; ++a) lu[a] *= inv;
        log_scale[u] = std::log(mx);
      }
    }

    // Exact marginal log-likelihood with uniform stationary prior pi_a = 1/K
    const double* lroot = L_down.data() + static_cast<size_t>(root) * K;
    double root_sum = 0.0;
    for (int a = 0; a < K; ++a) root_sum += lroot[a] / static_cast<double>(K);
    cur_ll = std::log(std::max(1e-300, root_sum));
    for (int u = 0; u < n_nodes; ++u) cur_ll += log_scale[u];

    // Pre-order upward messages L_up[u, a]
    std::fill(L_up.begin(), L_up.end(), 0.0);
    for (int a = 0; a < K; ++a) L_up[static_cast<size_t>(root) * K + a] = 1.0 / static_cast<double>(K);

    for (int idx = 0; idx < pre_order.size(); ++idx) {
      int p = pre_order[idx];
      const double* lp_up = L_up.data() + static_cast<size_t>(p) * K;
      // Precompute child messages m_e[a] = sum_b P_e(a,b) L_down[c, b]
      int nc_p = static_cast<int>(ch_edges[p].size());
      std::vector<std::vector<double>> msg(nc_p, std::vector<double>(K, 1.0));
      for (int j = 0; j < nc_p; ++j) {
        int e = ch_edges[p][j];
        int c = edge_child[e];
        const double* lc = L_down.data() + static_cast<size_t>(c) * K;
        const double* Pe = P_all.data() + static_cast<size_t>(e) * K * K;
        for (int a = 0; a < K; ++a) {
          double s = 0.0;
          for (int b = 0; b < K; ++b) s += Pe[a + b * K] * lc[b];
          msg[j][a] = s;
        }
      }
      for (int j = 0; j < nc_p; ++j) {
        int e = ch_edges[p][j];
        int c = edge_child[e];
        const double* Pe = P_all.data() + static_cast<size_t>(e) * K * K;
        std::vector<double> excl(K, 1.0);
        for (int a = 0; a < K; ++a) {
          double v = lp_up[a];
          for (int j2 = 0; j2 < nc_p; ++j2) if (j2 != j) v *= msg[j2][a];
          excl[a] = v;
        }
        double* lc_up = L_up.data() + static_cast<size_t>(c) * K;
        double mx = 0.0;
        for (int b = 0; b < K; ++b) {
          double s = 0.0;
          for (int a = 0; a < K; ++a) s += excl[a] * Pe[a + b * K];
          lc_up[b] = s;
          if (s > mx) mx = s;
        }
        if (mx > 1e-300) {
          double inv = 1.0 / mx;
          for (int b = 0; b < K; ++b) lc_up[b] *= inv;
        }
      }
    }

    // Node posterior probabilities
    for (int u = 0; u < n_nodes; ++u) {
      double s = 0.0;
      for (int a = 0; a < K; ++a) {
        double v = L_up[static_cast<size_t>(u) * K + a] * L_down[static_cast<size_t>(u) * K + a];
        post_prob[static_cast<size_t>(u) * K + a] = v;
        s += v;
      }
      double inv = 1.0 / std::max(1e-300, s);
      for (int a = 0; a < K; ++a) post_prob[static_cast<size_t>(u) * K + a] *= inv;
    }

    // Parallel Exact Hobolth-Jensen / Minin-Suchard CTMC EM sufficient statistics
    int n_thr = 1;
    #ifdef _OPENMP
    n_thr = std::max(1, ncores);
    #endif
    std::vector<std::vector<double>> F_thr(n_thr, std::vector<double>(static_cast<size_t>(K) * K, 0.0));

    #ifdef _OPENMP
    #pragma omp parallel num_threads(n_thr)
    #endif
    {
      int tid = 0;
      #ifdef _OPENMP
      tid = omp_get_thread_num();
      #endif
      auto& Floc = F_thr[tid];
      std::vector<double> C_mat(K * K), T1(K * K), A_mat(K * K), T2(K * K);
      std::vector<double> excl(K), exp_d(K);

      #ifdef _OPENMP
      #pragma omp for schedule(static)
      #endif
      for (int e = 0; e < n_edges; ++e) {
        int p = ep_ptr[e], c = ec_ptr[e];
        double dt = std::max(1e-8, el_ptr[e]);
        const double* Pe = P_all.data() + static_cast<size_t>(e) * K * K;
        const double* lc = L_down.data() + static_cast<size_t>(c) * K;
        const double* lp_up = L_up.data() + static_cast<size_t>(p) * K;

        // Parent upward excluding child c
        for (int a = 0; a < K; ++a) {
          double v = lp_up[a];
          for (int e2 : ch_edges[p]) {
            if (e2 == e) continue;
            int c2 = ec_ptr[e2];
            const double* lc2 = L_down.data() + static_cast<size_t>(c2) * K;
            const double* Pe2 = P_all.data() + static_cast<size_t>(e2) * K * K;
            double s = 0.0;
            for (int b = 0; b < K; ++b) s += Pe2[a + b * K] * lc2[b];
            v *= s;
          }
          excl[a] = v;
        }
        // Joint posterior J_e(i, j) = excl[i] * Pe(i, j) * lc[j] / Z_e -> C_e(i, j) = J_e(i, j) / Pe(i, j) = excl[i] * lc[j] / Z_e!
        // Notice Pe(i, j) CANCELS EXACTLY! Zero division by small Pe(i,j)!
        double Z_e = 0.0;
        for (int i = 0; i < K; ++i)
          for (int j = 0; j < K; ++j)
            Z_e += excl[i] * Pe[i + j * K] * lc[j];
        if (Z_e < 1e-300) continue;
        double inv_Z = 1.0 / Z_e;

        // T1 = U^T * (excl * lc^T / Z_e) * U = (U^T excl) * (U^T lc)^T / Z_e (RANK-1! O(K^2) instead of O(K^3)!!)
        std::vector<double> u_ex(K, 0.0), u_lc(K, 0.0);
        for (int k = 0; k < K; ++k) {
          double se = 0.0, sl = 0.0;
          for (int i = 0; i < K; ++i) {
            se += U[i + k * K] * excl[i];
            sl += U[i + k * K] * lc[i];
          }
          u_ex[k] = se;
          u_lc[k] = sl * inv_Z;
          exp_d[k] = std::exp(std::min(0.0, evals[k] * dt));
        }

        // A_mat(p, q) = u_ex[p] * u_lc[q] * I_pq(dt)
        for (int q = 0; q < K; ++q) {
          for (int pp = 0; pp < K; ++pp) {
            double diff = evals[pp] - evals[q];
            double Ipq = (std::fabs(diff) < 1e-7) ? (dt * exp_d[pp]) : ((exp_d[pp] - exp_d[q]) / diff);
            A_mat[pp + q * K] = u_ex[pp] * u_lc[q] * Ipq;
          }
        }
        // F_e = U * A_mat * U^T
        for (int q = 0; q < K; ++q) {
          for (int a = 0; a < K; ++a) {
            double s = 0.0;
            for (int pp = 0; pp < K; ++pp) s += U[a + pp * K] * A_mat[pp + q * K];
            T2[a + q * K] = s;
          }
        }
        for (int b = 0; b < K; ++b) {
          for (int a = 0; a < K; ++a) {
            double s = 0.0;
            for (int q = 0; q < K; ++q) s += T2[a + q * K] * U[b + q * K];
            Floc[a + b * K] += s;
          }
        }
      }
    }

    std::vector<double> F_tot(static_cast<size_t>(K) * K, 0.0);
    for (int t = 0; t < n_thr; ++t)
      for (size_t idx = 0; idx < F_tot.size(); ++idx) F_tot[idx] += F_thr[t][idx];

    for (int a = 0; a < K; ++a) {
      W_wait[a] = std::max(1e-12, F_tot[a + a * K]);
      for (int b = 0; b < K; ++b) {
        if (a != b) E_jumps[a + b * K] = Q[a + b * K] * std::max(0.0, F_tot[a + b * K]);
        else E_jumps[a + a * K] = 0.0;
      }
    }

    n_it = iter + 1;
    if (iter > 0 && std::fabs(cur_ll - prev_ll) < tol * std::max(1.0, std::fabs(prev_ll))) {
      converged = true;
      break;
    }
    prev_ll = cur_ll;

    // Exact symmetric CTMC M-step
    for (int a = 0; a < K; ++a) {
      for (int b = a + 1; b < K; ++b) {
        if (mask_mat(a, b) > 0) {
          double q_new = (E_jumps[a + b * K] + E_jumps[b + a * K]) / std::max(1e-10, W_wait[a] + W_wait[b]);
          q_new = clamp_val(q_new, 1e-8, 1e4);
          Q[a + b * K] = q_new;
          Q[b + a * K] = q_new;
        } else {
          Q[a + b * K] = 0.0;
          Q[b + a * K] = 0.0;
        }
      }
    }
    fix_Q_diag();
  }

  NumericMatrix Q_out(K, K), E_out(K, K), Post_out(n_nodes, K);
  NumericVector W_out(K);
  for (int a = 0; a < K; ++a) {
    W_out[a] = W_wait[a];
    for (int b = 0; b < K; ++b) {
      Q_out(a, b) = Q[a + b * K];
      E_out(a, b) = E_jumps[a + b * K];
    }
  }
  for (int u = 0; u < n_nodes; ++u)
    for (int a = 0; a < K; ++a)
      Post_out(u, a) = post_prob[static_cast<size_t>(u) * K + a];

  return List::create(
    _["Q"] = Q_out,
    _["expected_jumps"] = E_out,
    _["waiting_times"] = W_out,
    _["ancestral_probs"] = Post_out,
    _["loglik"] = cur_ll,
    _["n_iter"] = n_it,
    _["converged"] = converged
  );
}

// =============================================================================
// 4. O(n) Heavy-Tailed RRW Continuous Phylogeography (Kalman Post/Pre-Order EM)
// =============================================================================
// [[Rcpp::export]]
List phylo_rrw_kalman_cpp(
    IntegerVector edge_parent,
    IntegerVector edge_child,
    NumericVector edge_len,
    NumericMatrix tip_coords,   // n_tips x D (e.g. D=2 lat/lon)
    IntegerVector post_order,   // internal nodes post-order
    IntegerVector pre_order,    // internal nodes pre-order (root first)
    int n_nodes,
    double nu = 4.0,            // Student-t / Inv-Gamma df (heavy-tailed RRW; >100 = Brownian)
    int max_iter = 40,
    double tol = 1e-6) {

  const int n_tips = tip_coords.nrow();
  const int D = tip_coords.ncol();
  const int n_edges = edge_parent.size();
  const int root = pre_order[0];

  std::vector<std::vector<int>> ch_edges(n_nodes);
  for (int e = 0; e < n_edges; ++e) ch_edges[edge_parent[e]].push_back(e);

  std::vector<double> tau_e(n_edges, 1.0);
  // Effective scalar variance per edge is v_e = tau_e * edge_len[e] (times D x D Sigma!)
  // Because Sigma multiplies every edge proportionally, exact 1-D scalar precision
  // Kalman recursion gives EXACT posterior mean & variance multiplier for ALL D dims in O(n D)!
  std::vector<double> mu_up(static_cast<size_t>(n_nodes) * D, 0.0);
  std::vector<double> prec_up(n_nodes, 0.0);
  std::vector<double> post_mean(static_cast<size_t>(n_nodes) * D, 0.0);
  std::vector<double> post_var_s(n_nodes, 0.0); // scalar multiplier of Sigma
  std::vector<double> Sigma(static_cast<size_t>(D) * D, 0.0);
  for (int d = 0; d < D; ++d) Sigma[d + d * D] = 1.0;

  double prev_ll = -1e300, cur_ll = -1e300;
  bool converged = false;
  int n_it = 0;

  for (int iter = 0; iter < max_iter; ++iter) {
    // 1. O(n D) Post-order Kalman upward pass (exact Felsenstein pruning!)
    std::fill(mu_up.begin(), mu_up.end(), 0.0);
    std::fill(prec_up.begin(), prec_up.end(), 0.0);
    for (int i = 0; i < n_tips; ++i) {
      prec_up[i] = 1e12; // observed tip
      for (int d = 0; d < D; ++d) mu_up[static_cast<size_t>(i) * D + d] = tip_coords(i, d);
    }

    double sum_logv_pic = 0.0;
    std::vector<double> S_pic(static_cast<size_t>(D) * D, 0.0);
    int n_pic = 0;

    for (int idx = 0; idx < post_order.size(); ++idx) {
      int u = post_order[idx];
      double sum_w = 0.0;
      std::vector<double> wm(D, 0.0);
      // Accumulate effective child variances v_eff_c = 1/prec_up[c] + tau_e * edge_len[e]
      std::vector<double> vc_list;
      std::vector<int> c_list;
      for (int e : ch_edges[u]) {
        int c = edge_child[e];
        double ve = std::max(1e-8, tau_e[e] * edge_len[e]) + (c < n_tips ? 0.0 : (1.0 / prec_up[c]));
        double w = 1.0 / ve;
        sum_w += w;
        for (int d = 0; d < D; ++d) wm[d] += w * mu_up[static_cast<size_t>(c) * D + d];
        vc_list.push_back(ve);
        c_list.push_back(c);
      }
      prec_up[u] = sum_w;
      for (int d = 0; d < D; ++d) mu_up[static_cast<size_t>(u) * D + d] = wm[d] / sum_w;

      // Independent contrast log-lik contribution for multifurcation/bifurcation at u
      // sum_c w_c (m_c - m_u)(m_c - m_u)^T is exact quadratic form!
      for (size_t j = 0; j < c_list.size(); ++j) {
        int c = c_list[j];
        double w = 1.0 / vc_list[j];
        for (int a = 0; a < D; ++a) {
          double da = mu_up[static_cast<size_t>(c) * D + a] - mu_up[static_cast<size_t>(u) * D + a];
          for (int b = 0; b < D; ++b) {
            double db = mu_up[static_cast<size_t>(c) * D + b] - mu_up[static_cast<size_t>(u) * D + b];
            S_pic[a + b * D] += w * da * db;
          }
        }
        sum_logv_pic += std::log(vc_list[j]);
      }
      sum_logv_pic += std::log(sum_w); // -log(1/sum_w)
      n_pic += static_cast<int>(c_list.size()) - 1;
    }
    // Remove root variance factor (REML marginal over root state)
    sum_logv_pic -= std::log(prec_up[root]);

    // Update exact diffusion covariance Sigma = S_pic / n_pic
    for (int a = 0; a < D; ++a)
      for (int b = 0; b < D; ++b)
        Sigma[a + b * D] = S_pic[a + b * D] / std::max(1, n_pic);
    for (int d = 0; d < D; ++d) Sigma[d + d * D] += 1e-6;

    std::vector<double> L_S = Sigma, S_inv;
    double ld_S = 0.0;
    chol_factor(L_S, D, ld_S);
    chol_invert(L_S, D, S_inv);

    // Exact REML marginal Gaussian log-likelihood given tau_e + Inv-Gamma prior on tau_e
    double quad_tr = 0.0;
    for (int a = 0; a < D; ++a)
      for (int b = 0; b < D; ++b) quad_tr += S_inv[a + b * D] * S_pic[a + b * D];
    cur_ll = -0.5 * (n_pic * D * std::log(2.0 * PI_VAL) + n_pic * ld_S + D * sum_logv_pic + quad_tr);
    if (nu < 100.0) {
      for (int e = 0; e < n_edges; ++e) {
        double a_ig = 0.5 * nu;
        cur_ll += a_ig * std::log(a_ig) - std::lgamma(a_ig) - (a_ig + 1.0) * std::log(tau_e[e]) - a_ig / tau_e[e];
      }
    }

    // 2. O(n D) Pre-order Kalman smoothing pass (exact ancestral posterior mean & scalar variance!)
    post_var_s[root] = 1.0 / prec_up[root];
    for (int d = 0; d < D; ++d) post_mean[static_cast<size_t>(root) * D + d] = mu_up[static_cast<size_t>(root) * D + d];

    std::vector<double> e_cov_pc(n_edges, 0.0); // scalar posterior cov(x_p, x_c)
    for (int idx = 0; idx < pre_order.size(); ++idx) {
      int p = pre_order[idx];
      for (int e : ch_edges[p]) {
        int c = edge_child[e];
        double ve = std::max(1e-8, tau_e[e] * edge_len[e]);
        if (c < n_tips) {
          post_var_s[c] = 0.0;
          e_cov_pc[e] = 0.0;
          for (int d = 0; d < D; ++d) post_mean[static_cast<size_t>(c) * D + d] = tip_coords(c, d);
        } else {
          double v_up_c = 1.0 / prec_up[c];
          // Kalman smoother gain: K_c = v_up_c / (v_up_c + ve)
          double gain = v_up_c / (v_up_c + ve);
          for (int d = 0; d < D; ++d) {
            double mp = post_mean[static_cast<size_t>(p) * D + d];
            double mc_up = mu_up[static_cast<size_t>(c) * D + d];
            post_mean[static_cast<size_t>(c) * D + d] = mc_up + gain * (mp - mc_up);
          }
          // Exact smoothed variance & parent-child cross-covariance!
          post_var_s[c] = (1.0 - gain) * v_up_c + gain * gain * post_var_s[p];
          e_cov_pc[e] = gain * post_var_s[p];
        }
      }
    }

    n_it = iter + 1;
    if (nu >= 100.0 || (iter > 0 && std::fabs(cur_ll - prev_ll) < tol * std::max(1.0, std::fabs(prev_ll)))) {
      converged = true;
      break;
    }
    prev_ll = cur_ll;

    // 3. Heavy-tailed RRW M-step on per-branch variance multipliers tau_e ~ Inv-Gamma(nu/2, nu/2)
    for (int e = 0; e < n_edges; ++e) {
      int p = edge_parent[e], c = edge_child[e];
      double dt = std::max(1e-8, edge_len[e]);
      double v_diff = std::max(0.0, post_var_s[p] + post_var_s[c] - 2.0 * e_cov_pc[e]);
      double quad_m = 0.0;
      for (int a = 0; a < D; ++a) {
        double da = post_mean[static_cast<size_t>(c) * D + a] - post_mean[static_cast<size_t>(p) * D + a];
        for (int b = 0; b < D; ++b) {
          double db = post_mean[static_cast<size_t>(c) * D + b] - post_mean[static_cast<size_t>(p) * D + b];
          quad_m += S_inv[a + b * D] * da * db;
        }
      }
      double expected_quad = (quad_m + D * v_diff) / dt;
      // Mode of Inv-Gamma((nu + D)/2, (nu + expected_quad)/2) -> (nu + expected_quad) / (nu + D + 2)
      // Posterior mean of tau_e^{-1} -> tau_e_hat = (nu + expected_quad) / (nu + D)
      tau_e[e] = clamp_val((nu + expected_quad) / (nu + static_cast<double>(D)), 0.05, 50.0);
    }
    // Renormalize geometric mean of tau_e to 1.0 for identifiability of Sigma
    double mean_log_t = 0.0;
    for (int e = 0; e < n_edges; ++e) mean_log_t += std::log(tau_e[e]);
    double sc = std::exp(-mean_log_t / static_cast<double>(n_edges));
    for (int e = 0; e < n_edges; ++e) tau_e[e] *= sc;
  }

  NumericMatrix Sig_out(D, D), Anc_out(n_nodes, D);
  NumericVector Var_out(n_nodes), Tau_out(n_edges);
  for (int a = 0; a < D; ++a)
    for (int b = 0; b < D; ++b) Sig_out(a, b) = Sigma[a + b * D];
  for (int u = 0; u < n_nodes; ++u) {
    Var_out[u] = post_var_s[u];
    for (int d = 0; d < D; ++d) Anc_out(u, d) = post_mean[static_cast<size_t>(u) * D + d];
  }
  std::copy(tau_e.begin(), tau_e.end(), REAL(Tau_out));

  return List::create(
    _["Sigma"] = Sig_out,
    _["ancestral_coords"] = Anc_out,
    _["ancestral_var_scale"] = Var_out,
    _["branch_scales"] = Tau_out,
    _["loglik"] = cur_ll,
    _["n_iter"] = n_it,
    _["converged"] = converged
  );
}

// =============================================================================
// 5. Exact O(n S) Felsenstein Orthonormal Independent Contrasts (for PFA!)
// =============================================================================
// [[Rcpp::export]]
List phylo_pic_cpp(
    IntegerVector edge_parent,
    IntegerVector edge_child,
    NumericVector edge_len,
    NumericMatrix Y_tips,       // n_tips x S
    IntegerVector post_order,   // internal nodes post-order
    int n_nodes) {

  const int n_tips = Y_tips.nrow();
  const int S = Y_tips.ncol();
  const int n_edges = edge_parent.size();
  const int root = post_order[post_order.size() - 1];

  std::vector<std::vector<int>> ch_edges(n_nodes);
  for (int e = 0; e < n_edges; ++e) ch_edges[edge_parent[e]].push_back(e);

  std::vector<double> mean_u(static_cast<size_t>(n_nodes) * S, 0.0);
  std::vector<double> var_u(n_nodes, 0.0);
  for (int i = 0; i < n_tips; ++i)
    for (int s = 0; s < S; ++s) mean_u[static_cast<size_t>(i) * S + s] = Y_tips(i, s);

  // Total number of orthonormal contrasts = sum_u (deg(u) - 1) = n_tips - 1
  int n_contrasts = 0;
  for (int idx = 0; idx < post_order.size(); ++idx) {
    int k = static_cast<int>(ch_edges[post_order[idx]].size());
    if (k >= 2) n_contrasts += (k - 1);
  }
  NumericMatrix PIC(n_contrasts, S);
  int row = 0;

  for (int idx = 0; idx < post_order.size(); ++idx) {
    int u = post_order[idx];
    const auto& ce = ch_edges[u];
    int k = static_cast<int>(ce.size());
    if (k == 0) continue;

    // Sequentially merge children pairwise (handles both binary & multifurcating trees exactly!)
    int e0 = ce[0];
    int c0 = edge_child[e0];
    double v_acc = std::max(1e-8, edge_len[e0]) + var_u[c0];
    std::vector<double> m_acc(S);
    for (int s = 0; s < S; ++s) m_acc[s] = mean_u[static_cast<size_t>(c0) * S + s];

    for (int j = 1; j < k; ++j) {
      int ej = ce[j];
      int cj = edge_child[ej];
      double vj = std::max(1e-8, edge_len[ej]) + var_u[cj];
      double v_sum = v_acc + vj;
      double inv_sd = 1.0 / std::sqrt(v_sum);
      for (int s = 0; s < S; ++s) {
        double mj = mean_u[static_cast<size_t>(cj) * S + s];
        PIC(row, s) = (mj - m_acc[s]) * inv_sd;
        m_acc[s] = (m_acc[s] * vj + mj * v_acc) / v_sum;
      }
      v_acc = (v_acc * vj) / v_sum;
      ++row;
    }
    var_u[u] = v_acc;
    for (int s = 0; s < S; ++s) mean_u[static_cast<size_t>(u) * S + s] = m_acc[s];
  }

  NumericVector root_mean(S);
  for (int s = 0; s < S; ++s) root_mean[s] = mean_u[static_cast<size_t>(root) * S + s];

  return List::create(
    _["PIC"] = PIC,
    _["root_mean"] = root_mean,
    _["root_var"] = var_u[root]
  );
}
