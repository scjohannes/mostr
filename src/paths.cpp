#include <cpp11.hpp>
#include <R_ext/Arith.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <limits>
#include <numeric>
#include <vector>

#include "mostr_path_likelihood.h"

using namespace cpp11;

namespace {

// Row-major copy of an R matrix (stored by column).
std::vector<double> row_major(const doubles_matrix<>& x) {
  const int rows = x.nrow();
  const int cols = x.ncol();
  std::vector<double> out(static_cast<size_t>(rows) * cols);
  if (rows == 0 || cols == 0) return out;
  const double* ptr = REAL(SEXP(x));
  for (int col = 0; col < cols; ++col) {
    const double* column = ptr + static_cast<R_xlen_t>(rows) * col;
    for (int row = 0; row < rows; ++row) {
      out[static_cast<size_t>(row) * cols + col] = column[row];
    }
  }
  return out;
}

std::vector<int> row_major(const integers_matrix<>& x) {
  const int rows = x.nrow();
  const int cols = x.ncol();
  std::vector<int> out(static_cast<size_t>(rows) * cols);
  if (rows == 0 || cols == 0) return out;
  const int* ptr = INTEGER(SEXP(x));
  for (int col = 0; col < cols; ++col) {
    const int* column = ptr + static_cast<R_xlen_t>(rows) * col;
    for (int row = 0; row < rows; ++row) {
      out[static_cast<size_t>(row) * cols + col] = column[row];
    }
  }
  return out;
}

const double* real_pointer(SEXP x) {
  return Rf_xlength(x) == 0 ? nullptr : REAL(x);
}

const int* integer_pointer(SEXP x) {
  return Rf_xlength(x) == 0 ? nullptr : INTEGER(x);
}

// Lower-triangular Cholesky factorization of symmetric matrix A [n x n] (col-major).
// Rejects machine-zero cancellation pivots (<= 1e-12 * |A_jj|) so near-singular
// information matrices fall through to the Jacobi abs-eigenvalue safeguard.
bool cholesky_lower_paths(const double* A, double* L, const int n) {
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < j; ++i) {
      L[static_cast<size_t>(j) * n + i] = 0.0;
    }
    const double ajj = A[static_cast<size_t>(j) * n + j];
    double sum = ajj;
    for (int k = 0; k < j; ++k) {
      const double ljk = L[static_cast<size_t>(k) * n + j];
      sum -= ljk * ljk;
    }
    if (!(sum > 1e-12 * std::fabs(ajj)) || !std::isfinite(sum)) {
      return false;
    }
    const double ljj = std::sqrt(sum);
    L[static_cast<size_t>(j) * n + j] = ljj;
    const double inv_ljj = 1.0 / ljj;
    for (int i = j + 1; i < n; ++i) {
      double s = A[static_cast<size_t>(j) * n + i];
      for (int k = 0; k < j; ++k) {
        s -= L[static_cast<size_t>(k) * n + i] * L[static_cast<size_t>(k) * n + j];
      }
      L[static_cast<size_t>(j) * n + i] = s * inv_ljj;
    }
  }
  return true;
}

void cholesky_solve_paths(const double* L, const int n, double* x) {
  for (int i = 0; i < n; ++i) {
    double s = x[i];
    for (int k = 0; k < i; ++k) {
      s -= L[static_cast<size_t>(k) * n + i] * x[k];
    }
    x[i] = s / L[static_cast<size_t>(i) * n + i];
  }
  for (int i = n - 1; i >= 0; --i) {
    double s = x[i];
    for (int k = i + 1; k < n; ++k) {
      s -= L[static_cast<size_t>(i) * n + k] * x[k];
    }
    x[i] = s / L[static_cast<size_t>(i) * n + i];
  }
}

// Cyclic Jacobi symmetric eigendecomposition for eigenvalue-abs Newton safeguard.
void symmetric_eigen_jacobi_paths(
    const double* A_in,
    const int n,
    std::vector<double>& evals,
    std::vector<double>& V) {
  evals.assign(static_cast<size_t>(n), 0.0);
  V.assign(static_cast<size_t>(n) * n, 0.0);
  if (n == 0) return;

  std::vector<double> A(static_cast<size_t>(n) * n);
  for (int j = 0; j < n; ++j) {
    V[static_cast<size_t>(j) * n + j] = 1.0;
    A[static_cast<size_t>(j) * n + j] = A_in[static_cast<size_t>(j) * n + j];
    for (int i = j + 1; i < n; ++i) {
      const double avg = 0.5 * (A_in[static_cast<size_t>(j) * n + i] +
                                A_in[static_cast<size_t>(i) * n + j]);
      A[static_cast<size_t>(j) * n + i] = avg;
      A[static_cast<size_t>(i) * n + j] = avg;
    }
  }

  double scale_A = 1.0;
  for (int j = 0; j < n; ++j) {
    const double ajj = std::fabs(A[static_cast<size_t>(j) * n + j]);
    if (ajj > scale_A) scale_A = ajj;
  }

  constexpr int kMaxSweeps = 100;
  for (int sweep = 0; sweep < kMaxSweeps; ++sweep) {
    double max_off = 0.0;
    for (int q = 1; q < n; ++q) {
      for (int p = 0; p < q; ++p) {
        const double apq = std::fabs(A[static_cast<size_t>(q) * n + p]);
        if (apq > max_off) max_off = apq;
      }
    }
    if (max_off <= 1e-15 * scale_A) break;

    for (int p = 0; p < n - 1; ++p) {
      for (int q = p + 1; q < n; ++q) {
        const double apq = A[static_cast<size_t>(q) * n + p];
        if (std::fabs(apq) <= 1e-16 * max_off) continue;
        const double app = A[static_cast<size_t>(p) * n + p];
        const double aqq = A[static_cast<size_t>(q) * n + q];
        const double tau = (aqq - app) / (2.0 * apq);
        const double t = (tau >= 0.0)
            ? (1.0 / (tau + std::hypot(1.0, tau)))
            : (-1.0 / (-tau + std::hypot(1.0, tau)));
        const double c = 1.0 / std::hypot(1.0, t);
        const double s = t * c;

        A[static_cast<size_t>(p) * n + p] = app - t * apq;
        A[static_cast<size_t>(q) * n + q] = aqq + t * apq;
        A[static_cast<size_t>(q) * n + p] = 0.0;
        A[static_cast<size_t>(p) * n + q] = 0.0;

        for (int r = 0; r < n; ++r) {
          if (r == p || r == q) continue;
          const double arp = A[static_cast<size_t>(p) * n + r];
          const double arq = A[static_cast<size_t>(q) * n + r];
          const double nrp = c * arp - s * arq;
          const double nrq = s * arp + c * arq;
          A[static_cast<size_t>(p) * n + r] = nrp;
          A[static_cast<size_t>(r) * n + p] = nrp;
          A[static_cast<size_t>(q) * n + r] = nrq;
          A[static_cast<size_t>(r) * n + q] = nrq;
        }
        double* vp = V.data() + static_cast<size_t>(p) * n;
        double* vq = V.data() + static_cast<size_t>(q) * n;
        for (int r = 0; r < n; ++r) {
          const double x = vp[r];
          const double y = vq[r];
          vp[r] = c * x - s * y;
          vq[r] = s * x + c * y;
        }
      }
    }
  }

  for (int j = 0; j < n; ++j) {
    evals[static_cast<size_t>(j)] = A[static_cast<size_t>(j) * n + j];
  }
}

// Compute upper c_k and lower (1 - c_k) for cut-points k_begin <= k < k_end
// directly from cut-point linear predictors eta_k = alpha_mid + shift_k + eta_loc.
inline void eval_cutpoints_direct(
    const double eta_mid,
    const double* shifts,
    const int k_begin,
    const int k_end,
    double* upper,
    double* lower) {
  for (int k = k_begin; k < k_end; ++k) {
    const double z = eta_mid + shifts[k];
    const double e = std::exp(-std::fabs(z));
    const double big = 1.0 / (1.0 + e);
    const double small = e * big;
    upper[k] = z >= 0.0 ? big : small;
    lower[k] = z >= 0.0 ? small : big;
  }
}

}  // namespace

// Direct C++ path log-likelihood evaluator for order = 0, 1, 2 with
// deterministic chunked OpenMP (0.0e+00 bit-exact across 1T vs >1T).
[[cpp11::register]] list cpp_path_loglik(
    doubles alpha,
    doubles beta,
    doubles_matrix<> x_obs,
    integers y_obs,
    doubles w_obs,
    integers group_obs,
    int n_groups,
    doubles_matrix<> x_gap,
    doubles_matrix<> x_prev,
    integers absorb,
    integers stretch_first_row,
    integers stretch_first_prev,
    integers stretch_first_step,
    integers stretch_n_steps,
    doubles stretch_weight,
    integers step_lo,
    integers step_hi,
    integers_matrix<> step_rows,
    doubles cluster_shift,
    integers obs_cluster,
    integers stretch_cluster,
    doubles_matrix<> start_weights,
    integers stretch_start_weight,
    int order,
    int n_threads) {
  const int thresholds = static_cast<int>(alpha.size());
  const int states = thresholds + 1;
  const int p = static_cast<int>(beta.size());
  const int q = thresholds + p;
  const int n_obs = x_obs.nrow();
  const int n_gap = x_gap.nrow();
  const int m = static_cast<int>(stretch_first_row.size());
  const int n_steps = static_cast<int>(step_lo.size());
  const bool has_prev = x_prev.nrow() > 0;

  if (thresholds < 1) cpp11::stop("alpha must have length >= 1.");
  if (order < 0 || order > 2) cpp11::stop("order must be 0, 1 or 2.");
  if (n_obs > 0 && x_obs.ncol() != p) cpp11::stop("x_obs needs length(beta) columns.");
  if (n_gap > 0 && x_gap.ncol() != p) cpp11::stop("x_gap needs length(beta) columns.");
  if (has_prev && (x_prev.nrow() != states || x_prev.ncol() != p)) {
    cpp11::stop("x_prev needs K rows and length(beta) columns, or no rows.");
  }
  if (y_obs.size() != n_obs || w_obs.size() != n_obs || group_obs.size() != n_obs) {
    cpp11::stop("y_obs, w_obs and group_obs must have nrow(x_obs) entries.");
  }
  if (stretch_first_step.size() != m || stretch_n_steps.size() != m ||
      stretch_weight.size() != m ||
      (has_prev && stretch_first_prev.size() != m)) {
    cpp11::stop("Stretch vectors must all have length(stretch_first_row) entries.");
  }
  if (step_hi.size() != n_steps || step_rows.nrow() != n_steps ||
      (n_steps > 0 && step_rows.ncol() != states)) {
    cpp11::stop("step_hi and step_rows must match step_lo; step_rows needs K columns.");
  }
  const int n_clusters = static_cast<int>(cluster_shift.size());
  if (n_clusters > 0 && (obs_cluster.size() != n_obs || stretch_cluster.size() != m)) {
    cpp11::stop("obs_cluster and stretch_cluster need one entry per observed row and per stretch.");
  }
  const int n_start_weights = start_weights.nrow();
  if (n_start_weights > 0) {
    if (start_weights.ncol() != states) {
      cpp11::stop("start_weights needs K columns, or no rows.");
    }
    if (stretch_start_weight.size() != m) {
      cpp11::stop("stretch_start_weight needs one entry per stretch.");
    }
  }
  std::vector<int> is_absorbing(static_cast<size_t>(states), 0);
  for (R_xlen_t pos = 0; pos < absorb.size(); ++pos) {
    const int state = absorb[pos];
    if (state == NA_INTEGER || state < 1 || state > states) {
      cpp11::stop("absorb must lie in 1..K.");
    }
    is_absorbing[static_cast<size_t>(state - 1)] = 1;
  }

  const std::vector<double> x_obs_rows = row_major(x_obs);
  const std::vector<double> x_gap_rows = row_major(x_gap);
  const std::vector<double> x_prev_rows = row_major(x_prev);
  const std::vector<int> step_rows_by_step = row_major(step_rows);
  const std::vector<double> start_weights_rows = row_major(start_weights);

  mostr::paths::Problem d;
  d.thresholds = thresholds;
  d.p = p;
  d.n_obs = n_obs;
  d.x_obs = x_obs_rows.data();
  d.y_obs = integer_pointer(y_obs);
  d.w_obs = real_pointer(w_obs);
  d.group_obs = integer_pointer(group_obs);
  d.n_groups = n_groups;
  d.n_gap = n_gap;
  d.x_gap = x_gap_rows.data();
  d.x_prev = has_prev ? x_prev_rows.data() : nullptr;
  d.absorbing = is_absorbing.data();
  d.m = m;
  d.first_row = integer_pointer(stretch_first_row);
  d.first_prev = has_prev ? integer_pointer(stretch_first_prev) : nullptr;
  d.first_step = integer_pointer(stretch_first_step);
  d.n_steps = integer_pointer(stretch_n_steps);
  d.stretch_weight = real_pointer(stretch_weight);
  d.n_steps_total = n_steps;
  d.lo = integer_pointer(step_lo);
  d.hi = integer_pointer(step_hi);
  d.step_rows = step_rows_by_step.data();
  if (n_start_weights > 0) {
    d.n_start_weights = n_start_weights;
    d.start_weights = start_weights_rows.data();
    d.start_weight_index = integer_pointer(stretch_start_weight);
  }
  if (n_clusters > 0) {
    d.n_clusters = n_clusters;
    d.cluster_shift = real_pointer(cluster_shift);
    d.obs_cluster = integer_pointer(obs_cluster);
    d.stretch_cluster = integer_pointer(stretch_cluster);
  }
  try {
    mostr::paths::validate(d, n_obs > 0 && n_groups > 0);
  } catch (const std::exception& e) {
    cpp11::stop("%s", e.what());
  }

  writable::doubles stretch_loglik(m);
  writable::doubles total_score(order >= 1 ? q : 0);
  writable::doubles_matrix<> group_scores(order >= 1 ? n_groups : 0, order >= 1 ? q : 0);
  writable::doubles_matrix<> stretch_scores(order >= 1 ? m : 0, order >= 1 ? q : 0);
  writable::doubles_matrix<> hessian(order >= 2 ? q : 0, order >= 2 ? q : 0);
  writable::doubles cluster_scores(order >= 1 ? n_clusters : 0);

  mostr::paths::Output out;
  out.order = order;
  out.stretch_loglik = m > 0 ? REAL(SEXP(stretch_loglik)) : nullptr;
  if (order >= 1) {
    out.total_score = q > 0 ? REAL(SEXP(total_score)) : nullptr;
    out.group_scores = n_groups > 0 ? REAL(SEXP(group_scores)) : nullptr;
    out.stretch_scores = m > 0 ? REAL(SEXP(stretch_scores)) : nullptr;
    out.cluster_scores = n_clusters > 0 ? REAL(SEXP(cluster_scores)) : nullptr;
  }
  if (order >= 2) out.hessian = REAL(SEXP(hessian));

  const int eff_threads = (n_threads > 1) ? n_threads : 1;
  mostr::paths::evaluate(d, real_pointer(alpha), real_pointer(beta), out, eff_threads);

  writable::list result;
  // Use cpp11::as_sexp() for scalar outputs to avoid Apple Clang (libc++)
  // single-element braced r_vector(R_xlen_t) overload ambiguity.
  result.push_back(cpp11::named_arg("loglik") = cpp11::as_sexp(out.loglik));
  result.push_back(cpp11::named_arg("stretch_loglik") = stretch_loglik);
  if (order >= 1) {
    result.push_back(cpp11::named_arg("score") = total_score);
    result.push_back(cpp11::named_arg("obs_group_scores") = group_scores);
    result.push_back(cpp11::named_arg("stretch_scores") = stretch_scores);
    if (n_clusters > 0) {
      result.push_back(cpp11::named_arg("cluster_scores") = cluster_scores);
    }
  }
  if (order >= 2) {
    result.push_back(cpp11::named_arg("hessian") = hessian);
  }
  return result;
}

// In-C++ damped Newton optimizer for pure-PO path fits with optional quadratic
// slope penalty matrix P [p x p] (subtracting 0.5 * beta' P beta from loglik,
// -P beta from score, and adding +P to information). Converts design matrices
// to row-major once and supports deterministic chunked OpenMP.
[[cpp11::register]] list cpp_mostr_path_fit(
    doubles theta_init,
    int thresholds,
    doubles_matrix<> x_obs,
    integers y_obs,
    doubles w_obs,
    integers group_obs,
    int n_groups,
    doubles_matrix<> x_gap,
    doubles_matrix<> x_prev,
    integers absorb,
    integers stretch_first_row,
    integers stretch_first_prev,
    integers stretch_first_step,
    integers stretch_n_steps,
    doubles stretch_weight,
    integers step_lo,
    integers step_hi,
    integers_matrix<> step_rows,
    doubles_matrix<> start_weights,
    integers stretch_start_weight,
    doubles_matrix<> penalty_matrix,
    int maxit,
    double tol,
    int n_threads) {
  if (thresholds < 1) cpp11::stop("thresholds must be >= 1.");
  const int states = thresholds + 1;
  const int q = static_cast<int>(theta_init.size());
  const int p = q - thresholds;
  if (p < 0) cpp11::stop("theta_init must have length >= thresholds.");
  const int n_obs = x_obs.nrow();
  const int n_gap = x_gap.nrow();
  const int m = static_cast<int>(stretch_first_row.size());
  const int n_steps = static_cast<int>(step_lo.size());
  const bool has_prev = x_prev.nrow() > 0;
  const bool has_penalty = (penalty_matrix.nrow() > 0 || penalty_matrix.ncol() > 0);

  if (n_obs > 0 && x_obs.ncol() != p) cpp11::stop("x_obs needs p columns.");
  if (n_gap > 0 && x_gap.ncol() != p) cpp11::stop("x_gap needs p columns.");
  if (has_prev && (x_prev.nrow() != states || x_prev.ncol() != p)) {
    cpp11::stop("x_prev needs K rows and p columns, or no rows.");
  }
  if (y_obs.size() != n_obs || w_obs.size() != n_obs || group_obs.size() != n_obs) {
    cpp11::stop("y_obs, w_obs and group_obs must have nrow(x_obs) entries.");
  }
  if (stretch_first_step.size() != m || stretch_n_steps.size() != m ||
      stretch_weight.size() != m ||
      (has_prev && stretch_first_prev.size() != m)) {
    cpp11::stop("Stretch vectors must all have length(stretch_first_row) entries.");
  }
  if (step_hi.size() != n_steps || step_rows.nrow() != n_steps ||
      (n_steps > 0 && step_rows.ncol() != states)) {
    cpp11::stop("step_hi and step_rows must match step_lo; step_rows needs K columns.");
  }
  const int n_start_weights = start_weights.nrow();
  if (n_start_weights > 0) {
    if (start_weights.ncol() != states) {
      cpp11::stop("start_weights needs K columns, or no rows.");
    }
    if (stretch_start_weight.size() != m) {
      cpp11::stop("stretch_start_weight needs one entry per stretch.");
    }
  }
  if (has_penalty && (penalty_matrix.nrow() != p || penalty_matrix.ncol() != p)) {
    cpp11::stop("penalty_matrix must have dimensions p x p, or 0 x 0.");
  }

  std::vector<int> is_absorbing(static_cast<size_t>(states), 0);
  for (R_xlen_t pos = 0; pos < absorb.size(); ++pos) {
    const int state = absorb[pos];
    if (state == NA_INTEGER || state < 1 || state > states) {
      cpp11::stop("absorb must lie in 1..K.");
    }
    is_absorbing[static_cast<size_t>(state - 1)] = 1;
  }

  const std::vector<double> x_obs_rows = row_major(x_obs);
  const std::vector<double> x_gap_rows = row_major(x_gap);
  const std::vector<double> x_prev_rows = row_major(x_prev);
  const std::vector<int> step_rows_by_step = row_major(step_rows);
  const std::vector<double> start_weights_rows = row_major(start_weights);

  std::vector<double> P_mat;
  if (has_penalty && p > 0) {
    P_mat.resize(static_cast<size_t>(p) * p);
    const double* src = REAL(SEXP(penalty_matrix));
    for (int j = 0; j < p; ++j) {
      for (int i = 0; i < p; ++i) {
        P_mat[static_cast<size_t>(j) * p + i] =
            0.5 * (src[static_cast<R_xlen_t>(j) * p + i] +
                   src[static_cast<R_xlen_t>(i) * p + j]);
      }
    }
  }

  mostr::paths::Problem d;
  d.thresholds = thresholds;
  d.p = p;
  d.n_obs = n_obs;
  d.x_obs = x_obs_rows.data();
  d.y_obs = integer_pointer(y_obs);
  d.w_obs = real_pointer(w_obs);
  d.group_obs = integer_pointer(group_obs);
  d.n_groups = n_groups;
  d.n_gap = n_gap;
  d.x_gap = x_gap_rows.data();
  d.x_prev = has_prev ? x_prev_rows.data() : nullptr;
  d.absorbing = is_absorbing.data();
  d.m = m;
  d.first_row = integer_pointer(stretch_first_row);
  d.first_prev = has_prev ? integer_pointer(stretch_first_prev) : nullptr;
  d.first_step = integer_pointer(stretch_first_step);
  d.n_steps = integer_pointer(stretch_n_steps);
  d.stretch_weight = real_pointer(stretch_weight);
  d.n_steps_total = n_steps;
  d.lo = integer_pointer(step_lo);
  d.hi = integer_pointer(step_hi);
  d.step_rows = step_rows_by_step.data();
  if (n_start_weights > 0) {
    d.n_start_weights = n_start_weights;
    d.start_weights = start_weights_rows.data();
    d.start_weight_index = integer_pointer(stretch_start_weight);
  }
  try {
    mostr::paths::validate(d, n_obs > 0 && n_groups > 0);
  } catch (const std::exception& e) {
    cpp11::stop("%s", e.what());
  }

  const int eff_threads = (n_threads > 1) ? n_threads : 1;

  std::vector<double> theta(static_cast<size_t>(q));
  for (int i = 0; i < q; ++i) theta[static_cast<size_t>(i)] = theta_init[i];

  auto cutpoints_ordered = [&](const std::vector<double>& th) -> bool {
    for (int k = 0; k < thresholds; ++k) {
      if (!std::isfinite(th[static_cast<size_t>(k)])) return false;
      if (k > 0 && !(th[static_cast<size_t>(k - 1)] > th[static_cast<size_t>(k)])) {
        return false;
      }
    }
    for (int j = thresholds; j < q; ++j) {
      if (!std::isfinite(th[static_cast<size_t>(j)])) return false;
    }
    return true;
  };

  auto apply_penalty = [&](const std::vector<double>& th,
                           double& obj_val,
                           std::vector<double>* sc,
                           std::vector<double>* info) {
    if (!has_penalty || p == 0) return;
    const double* beta = th.data() + thresholds;
    double quad = 0.0;
    for (int i = 0; i < p; ++i) {
      double pb_i = 0.0;
      for (int j = 0; j < p; ++j) {
        pb_i += P_mat[static_cast<size_t>(j) * p + i] * beta[j];
      }
      quad += beta[i] * pb_i;
      if (sc != nullptr) (*sc)[static_cast<size_t>(thresholds + i)] -= pb_i;
    }
    obj_val -= 0.5 * quad;
    if (info != nullptr) {
      for (int j = 0; j < p; ++j) {
        for (int i = 0; i < p; ++i) {
          (*info)[static_cast<size_t>(thresholds + j) * q + (thresholds + i)] +=
              P_mat[static_cast<size_t>(j) * p + i];
        }
      }
    }
  };

  std::vector<double> score(static_cast<size_t>(q), 0.0);
  std::vector<double> hess(static_cast<size_t>(q) * q, 0.0);
  std::vector<double> info(static_cast<size_t>(q) * q, 0.0);
  std::vector<double> L_chol(static_cast<size_t>(q) * q, 0.0);
  std::vector<double> step(static_cast<size_t>(q), 0.0);
  std::vector<double> theta_try(static_cast<size_t>(q), 0.0);

  auto eval_state = [&](const std::vector<double>& th,
                        double& ll_data,
                        double& obj_pen,
                        std::vector<double>& sc_out,
                        std::vector<double>& info_out) -> bool {
    if (!cutpoints_ordered(th)) {
      ll_data = -std::numeric_limits<double>::infinity();
      obj_pen = -std::numeric_limits<double>::infinity();
      return false;
    }
    mostr::paths::Output out;
    out.order = 2;
    out.total_score = sc_out.data();
    out.hessian = hess.data();
    mostr::paths::evaluate(d, th.data(), th.data() + thresholds, out, eff_threads);
    ll_data = out.loglik;
    if (!std::isfinite(ll_data)) {
      obj_pen = -std::numeric_limits<double>::infinity();
      return false;
    }
    for (size_t idx = 0; idx < info_out.size(); ++idx) {
      info_out[idx] = -hess[idx];
    }
    obj_pen = ll_data;
    apply_penalty(th, obj_pen, &sc_out, &info_out);
    for (int i = 0; i < q; ++i) {
      if (!std::isfinite(sc_out[static_cast<size_t>(i)])) return false;
    }
    return std::isfinite(obj_pen);
  };

  auto eval_obj_only = [&](const std::vector<double>& th) -> double {
    if (!cutpoints_ordered(th)) return -std::numeric_limits<double>::infinity();
    mostr::paths::Output out;
    out.order = 0;
    mostr::paths::evaluate(d, th.data(), th.data() + thresholds, out, eff_threads);
    double obj = out.loglik;
    if (!std::isfinite(obj)) return -std::numeric_limits<double>::infinity();
    apply_penalty(th, obj, nullptr, nullptr);
    return obj;
  };

  auto max_abs = [](const std::vector<double>& v) {
    double mx = 0.0;
    for (const double x : v) {
      const double ax = std::fabs(x);
      if (ax > mx) mx = ax;
    }
    return mx;
  };

  double ll_cur = -std::numeric_limits<double>::infinity();
  double obj_cur = -std::numeric_limits<double>::infinity();
  bool ok_init = eval_state(theta, ll_cur, obj_cur, score, info);
  int iterations = 0;
  bool converged = false;

  if (ok_init) {
    for (int it = 0; it < maxit; ++it) {
      const double ginf = max_abs(score);
      if (!std::isfinite(ginf)) break;
      if (ginf <= tol) {
        converged = true;
        break;
      }

      // Compute Newton ascent direction: solve info * step = score.
      // Try exact Cholesky first; fall back to symmetric Jacobi abs-eigenvalue
      // safeguard so indefinite / boundary regions always produce a strict ascent
      // direction.
      double dir_deriv = 0.0;
      bool step_ok = false;
      if (cholesky_lower_paths(info.data(), L_chol.data(), q)) {
        std::copy(score.begin(), score.end(), step.begin());
        cholesky_solve_paths(L_chol.data(), q, step.data());
        dir_deriv = 0.0;
        for (int i = 0; i < q; ++i) {
          dir_deriv += score[static_cast<size_t>(i)] * step[static_cast<size_t>(i)];
        }
        if (std::isfinite(dir_deriv) && dir_deriv > 0.0) {
          step_ok = true;
        }
      }
      if (!step_ok) {
        std::vector<double> ev, V;
        symmetric_eigen_jacobi_paths(info.data(), q, ev, V);
        double max_ev = 1.0;
        for (int j = 0; j < q; ++j) {
          const double ae = std::fabs(ev[static_cast<size_t>(j)]);
          if (ae > max_ev) max_ev = ae;
        }
        const double floor_ev = 1e-6 * max_ev;
        std::fill(step.begin(), step.end(), 0.0);
        for (int j = 0; j < q; ++j) {
          const double* vj = V.data() + static_cast<size_t>(j) * q;
          double proj = 0.0;
          for (int i = 0; i < q; ++i) proj += vj[i] * score[static_cast<size_t>(i)];
          const double denom = std::max(std::fabs(ev[static_cast<size_t>(j)]), floor_ev);
          const double coef = proj / denom;
          for (int i = 0; i < q; ++i) step[static_cast<size_t>(i)] += coef * vj[i];
        }
        dir_deriv = 0.0;
        for (int i = 0; i < q; ++i) {
          dir_deriv += score[static_cast<size_t>(i)] * step[static_cast<size_t>(i)];
        }
        if (!(dir_deriv > 0.0) || !std::isfinite(dir_deriv)) {
          break;
        }
      }

      // Cap extreme parameter steps before line search.
      const double step_max = max_abs(step);
      if (step_max > 10.0) {
        const double sc = 10.0 / step_max;
        for (int i = 0; i < q; ++i) step[static_cast<size_t>(i)] *= sc;
        dir_deriv *= sc;
      }

      // Armijo backtracking line search (maximizing obj_pen).
      double alpha_ls = 1.0;
      double obj_try = -std::numeric_limits<double>::infinity();
      bool accepted = false;
      const double flat_tol = 1e-12 * (1.0 + std::fabs(obj_cur));
      for (int ls = 0; ls < 32; ++ls) {
        for (int i = 0; i < q; ++i) {
          theta_try[static_cast<size_t>(i)] =
              theta[static_cast<size_t>(i)] + alpha_ls * step[static_cast<size_t>(i)];
        }
        obj_try = eval_obj_only(theta_try);
        // Only accept within flat_tol once step improvement is itself at
        // floating-point noise scale (or after several halvings), so full steps
        // that overshoot do not slip through.
        if (std::isfinite(obj_try) &&
            (obj_try >= obj_cur + 1e-4 * alpha_ls * dir_deriv ||
             ((ls >= 4 || alpha_ls * dir_deriv <= flat_tol) &&
              obj_try >= obj_cur - flat_tol))) {
          accepted = true;
          break;
        }
        alpha_ls *= 0.5;
      }

      if (!accepted) {
        if (ginf <= 100.0 * tol * (1.0 + std::fabs(obj_cur))) converged = true;
        break;
      }

      const double obj_old = obj_cur;
      double dparam = 0.0;
      double th_scale = 1.0;
      for (int i = 0; i < q; ++i) {
        const double di = std::fabs(theta_try[static_cast<size_t>(i)] - theta[static_cast<size_t>(i)]);
        if (di > dparam) dparam = di;
        const double ai = std::fabs(theta_try[static_cast<size_t>(i)]);
        if (ai > th_scale) th_scale = ai;
      }

      theta.swap(theta_try);
      iterations = it + 1;
      if (!eval_state(theta, ll_cur, obj_cur, score, info)) {
        break;
      }

      const double ginf_new = max_abs(score);
      if (ginf_new <= tol) {
        converged = true;
        break;
      }
      if (dparam <= 1e-10 * th_scale &&
          std::fabs(obj_cur - obj_old) <= 1e-11 * (1.0 + std::fabs(obj_cur)) &&
          ginf_new <= 1e-4) {
        converged = true;
        break;
      }
    }
  }

  // Final evaluation at converged theta to extract obs_group_scores & stretch_scores.
  writable::doubles theta_out(q);
  writable::doubles score_out(q);
  writable::doubles_matrix<> info_out(q, q);
  writable::doubles_matrix<> group_scores_out(n_groups, q);
  writable::doubles_matrix<> stretch_scores_out(m, q);
  std::memcpy(REAL(SEXP(theta_out)), theta.data(), static_cast<size_t>(q) * sizeof(double));

  mostr::paths::Output final_out;
  final_out.order = 2;
  final_out.total_score = score.data();
  final_out.group_scores = n_groups > 0 ? REAL(SEXP(group_scores_out)) : nullptr;
  final_out.stretch_scores = m > 0 ? REAL(SEXP(stretch_scores_out)) : nullptr;
  final_out.hessian = hess.data();
  mostr::paths::evaluate(d, theta.data(), theta.data() + thresholds, final_out, eff_threads);

  ll_cur = final_out.loglik;
  obj_cur = ll_cur;
  for (size_t idx = 0; idx < info.size(); ++idx) info[idx] = -hess[idx];
  if (std::isfinite(ll_cur)) {
    apply_penalty(theta, obj_cur, &score, &info);
  }
  std::memcpy(REAL(SEXP(score_out)), score.data(), static_cast<size_t>(q) * sizeof(double));
  if (q > 0) {
    std::memcpy(REAL(SEXP(info_out)), info.data(), static_cast<size_t>(q) * q * sizeof(double));
  }

  // Pass scalar values directly (matching mostr_nonpo.cpp) rather than
  // single-element braced initializer_lists to avoid any platform/compiler
  // cpp11 constructor overload ambiguity on logicals/integers/doubles.
  return writable::list({
    "theta"_nm = theta_out,
    "loglik"_nm = ll_cur,
    "penalized_loglik"_nm = obj_cur,
    "score"_nm = score_out,
    "information"_nm = info_out,
    "obs_group_scores"_nm = group_scores_out,
    "stretch_scores"_nm = stretch_scores_out,
    "iterations"_nm = iterations,
    "converged"_nm = converged
  });
}

// Batched OpenMP order-0 evaluator computing record-updated starting-state
// weights v_{u,s}(theta^{(d)}) propto w_{u,s}^{(d)} * L_{u,s}(theta^{(d)})
// across D draws using a single backward pass per missing-start profile.
// Supports both pure PO (is_nonpo = false) and log-spacing non-PO (is_nonpo =
// true), fixed [S*U_miss x 1] or per-draw [S*U_miss x D] prior weights, and
// optional per-draw scalar RE offsets [U_miss x D].
[[cpp11::register]] doubles_matrix<> cpp_path_start_weights_batch(
    doubles_matrix<> theta_draws,
    bool is_nonpo,
    int K,
    int kmid,
    integers term_z_start,
    integers term_z_len,
    list term_B_list,
    doubles_matrix<> x_gap,
    doubles_matrix<> x_prev,
    doubles_matrix<> z_npo_gap,
    integers absorb,
    integers start_state_idx,
    integers stretch_first_step,
    integers stretch_n_steps,
    integers step_lo,
    integers step_hi,
    integers_matrix<> step_rows,
    integers_matrix<> step_z_rows,
    doubles_matrix<> w_prior_mat,
    doubles_matrix<> re_offsets,
    int n_threads) {
  if (K < 2) cpp11::stop("K must be >= 2.");
  const int M = K - 1;
  const int G = K - 2;
  const int D = theta_draws.ncol();
  const int P_in = theta_draws.nrow();
  const int S = static_cast<int>(start_state_idx.size());
  const int U_miss = static_cast<int>(stretch_n_steps.size());
  const int n_gap = x_gap.nrow();
  const int n_z_gap = z_npo_gap.nrow();
  const int q_tot = z_npo_gap.ncol();
  const int n_steps_total = static_cast<int>(step_lo.size());
  const bool has_prev = x_prev.nrow() > 0;

  if (D < 1) cpp11::stop("theta_draws must have at least 1 column.");
  if (S < 1) cpp11::stop("start_state_idx must have length >= 1.");
  if (static_cast<int>(stretch_first_step.size()) != U_miss) {
    cpp11::stop("stretch_first_step length must equal stretch_n_steps length.");
  }
  if (w_prior_mat.nrow() != S * U_miss ||
      (w_prior_mat.ncol() != 1 && w_prior_mat.ncol() != D)) {
    cpp11::stop("w_prior_mat must have dim [S * U_miss, 1] or [S * U_miss, D].");
  }
  const bool w_per_draw = (w_prior_mat.ncol() == D);
  const bool has_re = (re_offsets.nrow() > 0 || re_offsets.ncol() > 0);
  if (has_re && (re_offsets.nrow() != U_miss || re_offsets.ncol() != D)) {
    cpp11::stop("re_offsets must have dim [U_miss, D] or [0, 0].");
  }
  if (static_cast<int>(step_hi.size()) != n_steps_total ||
      step_rows.nrow() != n_steps_total ||
      (n_steps_total > 0 && step_rows.ncol() != K)) {
    cpp11::stop("step_lo, step_hi and step_rows dimensions do not align.");
  }

  std::vector<int> is_absorbing(static_cast<size_t>(K), 0);
  for (R_xlen_t pos = 0; pos < absorb.size(); ++pos) {
    const int st = absorb[pos];
    if (st == NA_INTEGER || st < 1 || st > K) {
      cpp11::stop("absorb must lie in 1..K.");
    }
    is_absorbing[static_cast<size_t>(st - 1)] = 1;
  }
  std::vector<int> s_idx_1(static_cast<size_t>(S));
  for (int s = 0; s < S; ++s) {
    const int st = start_state_idx[s];
    if (st == NA_INTEGER || st < 1 || st > K) {
      cpp11::stop("start_state_idx must lie in 1..K.");
    }
    if (is_absorbing[static_cast<size_t>(st - 1)]) {
      cpp11::stop("start_state_idx cannot contain absorbing states.");
    }
    s_idx_1[static_cast<size_t>(s)] = st;
  }

  // Parse non-PO term specs if is_nonpo.
  int k0 = 0;
  int p_loc = 0;
  int p_npo = 0;
  int n_terms = 0;
  std::vector<int> z_start, z_len, ks_vec, g_start;
  std::vector<std::vector<double>> B_rm;
  bool has_npo = false;

  if (is_nonpo) {
    if (kmid < 1 || kmid > M) cpp11::stop("kmid must be in 1..(K - 1).");
    k0 = kmid - 1;
    n_terms = static_cast<int>(term_z_start.size());
    if (static_cast<int>(term_z_len.size()) != n_terms ||
        static_cast<int>(term_B_list.size()) != n_terms) {
      cpp11::stop("term_z_start, term_z_len and term_B_list must have equal length.");
    }
    z_start.resize(static_cast<size_t>(n_terms));
    z_len.resize(static_cast<size_t>(n_terms));
    ks_vec.resize(static_cast<size_t>(n_terms));
    g_start.resize(static_cast<size_t>(n_terms));
    B_rm.resize(static_cast<size_t>(n_terms));
    for (int t = 0; t < n_terms; ++t) {
      const int zs = term_z_start[t];
      const int ql = term_z_len[t];
      if (zs < 0 || ql < 0 || zs + ql > q_tot) {
        cpp11::stop("Non-PO term column range exceeds z_npo_gap width.");
      }
      doubles_matrix<> Bt(term_B_list[t]);
      if (Bt.nrow() != G) cpp11::stop("Each term_B_list matrix must have nrow == K - 2.");
      const int ks = Bt.ncol();
      z_start[static_cast<size_t>(t)] = zs;
      z_len[static_cast<size_t>(t)] = ql;
      ks_vec[static_cast<size_t>(t)] = ks;
      g_start[static_cast<size_t>(t)] = p_npo;
      p_npo += ql * ks;
      auto& dst = B_rm[static_cast<size_t>(t)];
      dst.assign(static_cast<size_t>(G) * ks, 0.0);
      if (G > 0 && ks > 0) {
        const double* src = REAL(SEXP(Bt));
        for (int b = 0; b < ks; ++b) {
          const double* col = src + static_cast<R_xlen_t>(b) * G;
          for (int g = 0; g < G; ++g) dst[static_cast<size_t>(g) * ks + b] = col[g];
        }
      }
    }
    p_loc = P_in - 1 - G - p_npo;
    if (p_loc < 0) cpp11::stop("theta_draws nrow is too small for non-PO specification.");
    has_npo = (q_tot > 0 && G > 0 && p_npo > 0);
    if (has_npo && n_steps_total > 0 &&
        (step_z_rows.nrow() != n_steps_total || step_z_rows.ncol() != K)) {
      cpp11::stop("step_z_rows must have dim [n_steps_total, K] when non-PO terms are present.");
    }
  } else {
    p_loc = P_in - M;
    if (p_loc < 0) cpp11::stop("theta_draws nrow must be >= K - 1.");
  }

  if (n_gap > 0 && x_gap.ncol() != p_loc) {
    cpp11::stop("x_gap ncol must match number of location slopes.");
  }
  if (has_prev && (x_prev.nrow() != K || x_prev.ncol() != p_loc)) {
    cpp11::stop("x_prev must have dim [K, p] or [0, 0].");
  }

  const std::vector<double> x_gap_rm = row_major(x_gap);
  const std::vector<double> x_prev_rm = row_major(x_prev);
  const std::vector<double> z_gap_rm = has_npo ? row_major(z_npo_gap) : std::vector<double>();
  const std::vector<int> step_rows_rm = row_major(step_rows);
  const std::vector<int> step_z_rows_rm = has_npo ? row_major(step_z_rows) : std::vector<int>();

  std::vector<int> fstep_v(static_cast<size_t>(U_miss));
  std::vector<int> nstep_v(static_cast<size_t>(U_miss));
  for (int u = 0; u < U_miss; ++u) {
    fstep_v[static_cast<size_t>(u)] = stretch_first_step[u];
    nstep_v[static_cast<size_t>(u)] = stretch_n_steps[u];
    if (nstep_v[static_cast<size_t>(u)] < 0) {
      cpp11::stop("stretch_n_steps must be non-negative.");
    }
    if (nstep_v[static_cast<size_t>(u)] > 0) {
      if (fstep_v[static_cast<size_t>(u)] < 1 ||
          fstep_v[static_cast<size_t>(u)] > n_steps_total - nstep_v[static_cast<size_t>(u)] + 1) {
        cpp11::stop("stretch_first_step and stretch_n_steps point outside step arrays.");
      }
    }
  }
  std::vector<int> lo_v(static_cast<size_t>(n_steps_total));
  std::vector<int> hi_v(static_cast<size_t>(n_steps_total));
  for (int i = 0; i < n_steps_total; ++i) {
    lo_v[static_cast<size_t>(i)] = step_lo[i];
    hi_v[static_cast<size_t>(i)] = step_hi[i];
    if (lo_v[static_cast<size_t>(i)] < 1 ||
        hi_v[static_cast<size_t>(i)] < lo_v[static_cast<size_t>(i)] ||
        hi_v[static_cast<size_t>(i)] > K) {
      cpp11::stop("step_lo and step_hi must satisfy 1 <= lo <= hi <= K.");
    }
  }

  // Validate step_rows and step_z_rows for all reachable transitions.
  for (int u = 0; u < U_miss; ++u) {
    const int steps = nstep_v[static_cast<size_t>(u)];
    if (steps == 0) continue;
    const int u0 = fstep_v[static_cast<size_t>(u)] - 1;
    for (int t = 1; t < steps; ++t) {
      const int ustep = u0 + t;
      for (int j = lo_v[static_cast<size_t>(ustep - 1)]; j <= hi_v[static_cast<size_t>(ustep - 1)]; ++j) {
        if (is_absorbing[static_cast<size_t>(j - 1)]) continue;
        const int r = step_rows_rm[static_cast<size_t>(ustep) * K + (j - 1)];
        if (r < 1 || r > n_gap) {
          cpp11::stop("step_rows index out of range 1..nrow(x_gap).");
        }
        if (has_npo) {
          const int zr = step_z_rows_rm[static_cast<size_t>(ustep) * K + (j - 1)];
          if (zr < 1 || zr > n_z_gap) {
            cpp11::stop("step_z_rows index out of range 1..nrow(z_npo_gap).");
          }
        }
      }
    }
  }

  writable::doubles_matrix<> out(S * U_miss, D);
  if (U_miss == 0) return out;

  const double* theta_ptr = REAL(SEXP(theta_draws));
  const double* w_prior_ptr = REAL(SEXP(w_prior_mat));
  const double* re_ptr = has_re ? REAL(SEXP(re_offsets)) : nullptr;
  double* out_ptr = REAL(SEXP(out));

  const int off_d = 1 + p_loc;
  const int off_g = 1 + p_loc + G;
  const int eff_threads = (n_threads > 1) ? n_threads : 1;
  (void)eff_threads;

  auto run_draw = [&](const int d) {
    const double* th = theta_ptr + static_cast<R_xlen_t>(d) * P_in;
    double* dst_col = out_ptr + static_cast<R_xlen_t>(d) * (S * U_miss);
    const double* w_col = w_prior_ptr + (w_per_draw ? static_cast<R_xlen_t>(d) * (S * U_miss) : 0);

    for (int j = 0; j < P_in; ++j) {
      if (!std::isfinite(th[j])) {
        std::fill(dst_col, dst_col + S * U_miss, NA_REAL);
        return;
      }
    }

    const double* beta = is_nonpo ? (th + 1) : (th + M);
    const double alpha_mid = is_nonpo ? th[0] : 0.0;

    std::vector<double> eta_gap(static_cast<size_t>(n_gap), 0.0);
    for (int r = 0; r < n_gap; ++r) {
      eta_gap[static_cast<size_t>(r)] =
          mostr::paths::detail::dot(x_gap_rm.data() + static_cast<size_t>(r) * p_loc, beta, p_loc);
    }
    std::vector<double> eta_prev(static_cast<size_t>(K), 0.0);
    if (has_prev) {
      for (int j = 0; j < K; ++j) {
        eta_prev[static_cast<size_t>(j)] =
            mostr::paths::detail::dot(x_prev_rm.data() + static_cast<size_t>(j) * p_loc, beta, p_loc);
      }
    }

    std::vector<double> static_shifts(static_cast<size_t>(M), 0.0);
    std::vector<double> z_shifts;
    if (!is_nonpo) {
      for (int m = 0; m < M; ++m) static_shifts[static_cast<size_t>(m)] = th[m];
    } else if (!has_npo) {
      const double* delta = th + off_d;
      static_shifts[static_cast<size_t>(k0)] = 0.0;
      for (int m = k0 - 1; m >= 0; --m) {
        const double ug = std::max(-500.0, std::min(500.0, delta[m]));
        static_shifts[static_cast<size_t>(m)] =
            static_shifts[static_cast<size_t>(m + 1)] + std::exp(ug);
      }
      for (int m = k0 + 1; m < M; ++m) {
        const double ug = std::max(-500.0, std::min(500.0, delta[m - 1]));
        static_shifts[static_cast<size_t>(m)] =
            static_shifts[static_cast<size_t>(m - 1)] - std::exp(ug);
      }
    } else {
      const double* delta = th + off_d;
      const double* gamma = th + off_g;
      std::vector<double> A_rm(static_cast<size_t>(q_tot) * G, 0.0);
      for (int tm = 0; tm < n_terms; ++tm) {
        const int zs = z_start[static_cast<size_t>(tm)];
        const int qt = z_len[static_cast<size_t>(tm)];
        const int ks = ks_vec[static_cast<size_t>(tm)];
        const double* Wt = gamma + g_start[static_cast<size_t>(tm)];
        const double* Bt = B_rm[static_cast<size_t>(tm)].data();
        for (int r = 0; r < qt; ++r) {
          double* A_row = A_rm.data() + static_cast<size_t>(zs + r) * G;
          for (int g = 0; g < G; ++g) {
            const double* Bg = Bt + static_cast<size_t>(g) * ks;
            double s = 0.0;
            for (int b = 0; b < ks; ++b) s += Wt[static_cast<size_t>(b) * qt + r] * Bg[b];
            A_row[g] = s;
          }
        }
      }
      z_shifts.assign(static_cast<size_t>(n_z_gap) * M, 0.0);
      std::vector<double> gap_buf(static_cast<size_t>(G));
      for (int rz = 0; rz < n_z_gap; ++rz) {
        const double* zr = z_gap_rm.data() + static_cast<size_t>(rz) * q_tot;
        for (int g = 0; g < G; ++g) {
          double ug = delta[g];
          for (int q = 0; q < q_tot; ++q) {
            ug += zr[q] * A_rm[static_cast<size_t>(q) * G + g];
          }
          const double ug_c = std::max(-500.0, std::min(500.0, ug));
          gap_buf[static_cast<size_t>(g)] = std::exp(ug_c);
        }
        double* sh = z_shifts.data() + static_cast<size_t>(rz) * M;
        sh[k0] = 0.0;
        for (int m = k0 - 1; m >= 0; --m) sh[m] = sh[m + 1] + gap_buf[static_cast<size_t>(m)];
        for (int m = k0 + 1; m < M; ++m) sh[m] = sh[m - 1] - gap_buf[static_cast<size_t>(m - 1)];
      }
    }

    std::vector<double> up(static_cast<size_t>(M));
    std::vector<double> low(static_cast<size_t>(M));
    std::vector<double> b_cur(static_cast<size_t>(K));
    std::vector<double> b_prev(static_cast<size_t>(K));
    std::vector<double> unnorm(static_cast<size_t>(S));

    for (int u = 0; u < U_miss; ++u) {
      const double* pw = w_col + static_cast<size_t>(u) * S;
      double* dst_u = dst_col + static_cast<size_t>(u) * S;
      double prior_sum = 0.0;
      for (int s = 0; s < S; ++s) prior_sum += pw[s];

      auto write_prior = [&]() {
        if (prior_sum > 0.0 && std::isfinite(prior_sum)) {
          const double inv = 1.0 / prior_sum;
          for (int s = 0; s < S; ++s) dst_u[s] = pw[s] * inv;
        } else {
          for (int s = 0; s < S; ++s) dst_u[s] = NA_REAL;
        }
      };

      const int steps = nstep_v[static_cast<size_t>(u)];
      if (steps == 0) {
        write_prior();
        continue;
      }

      const double re_u = has_re ? re_ptr[static_cast<R_xlen_t>(d) * U_miss + u] : 0.0;
      if (!std::isfinite(re_u)) {
        for (int s = 0; s < S; ++s) dst_u[s] = NA_REAL;
        continue;
      }

      const int first = fstep_v[static_cast<size_t>(u)] - 1;
      const int u_last = first + steps - 1;
      std::fill(b_cur.begin(), b_cur.end(), 0.0);
      for (int y = lo_v[static_cast<size_t>(u_last)]; y <= hi_v[static_cast<size_t>(u_last)]; ++y) {
        b_cur[static_cast<size_t>(y - 1)] = 1.0;
      }

      bool possible = true;
      for (int t = steps; t >= 2 && possible; --t) {
        const int ustep = first + t - 1;
        const int out_lo = lo_v[static_cast<size_t>(ustep)];
        const int out_hi = hi_v[static_cast<size_t>(ustep)];
        const int in_lo = lo_v[static_cast<size_t>(ustep - 1)];
        const int in_hi = hi_v[static_cast<size_t>(ustep - 1)];
        const int k_lo = std::max(1, out_lo - 1);
        const int k_hi = std::min(M, out_hi);
        std::fill(b_prev.begin(), b_prev.end(), 0.0);
        double max_b = 0.0;
        for (int j = in_lo; j <= in_hi; ++j) {
          double val = 0.0;
          if (is_absorbing[static_cast<size_t>(j - 1)]) {
            if (j >= out_lo && j <= out_hi) val = b_cur[static_cast<size_t>(j - 1)];
          } else {
            const int row = step_rows_rm[static_cast<size_t>(ustep) * K + (j - 1)] - 1;
            const double eta_loc = alpha_mid + eta_gap[static_cast<size_t>(row)] +
                                   eta_prev[static_cast<size_t>(j - 1)] + re_u;
            const double* sh = has_npo
                ? (z_shifts.data() +
                   static_cast<size_t>(step_z_rows_rm[static_cast<size_t>(ustep) * K + (j - 1)] - 1) * M)
                : static_shifts.data();
            eval_cutpoints_direct(eta_loc, sh, k_lo - 1, k_hi, up.data(), low.data());
            for (int y = out_lo; y <= out_hi; ++y) {
              const double py = mostr::paths::detail::cell_probability(up.data(), low.data(), M, y);
              if (py < 0.0) {
                possible = false;
                break;
              }
              val += py * b_cur[static_cast<size_t>(y - 1)];
            }
            if (!possible) break;
          }
          b_prev[static_cast<size_t>(j - 1)] = val;
          if (val > max_b) max_b = val;
        }
        if (!possible || !(max_b > 0.0) || !std::isfinite(max_b)) {
          possible = false;
          break;
        }
        const double inv_max = 1.0 / max_b;
        for (int j = in_lo; j <= in_hi; ++j) {
          b_prev[static_cast<size_t>(j - 1)] *= inv_max;
        }
        b_cur.swap(b_prev);
      }

      if (!possible) {
        write_prior();
        continue;
      }

      const int out_lo = lo_v[static_cast<size_t>(first)];
      const int out_hi = hi_v[static_cast<size_t>(first)];
      const int k_lo = std::max(1, out_lo - 1);
      const int k_hi = std::min(M, out_hi);
      double total = 0.0;
      for (int s = 0; s < S; ++s) {
        const double ws = pw[s];
        if (!(ws > 0.0)) {
          unnorm[static_cast<size_t>(s)] = 0.0;
          continue;
        }
        const int j = s_idx_1[static_cast<size_t>(s)];
        const int row = step_rows_rm[static_cast<size_t>(first) * K + (j - 1)] - 1;
        if (row < 0 || row >= n_gap) {
          possible = false;
          break;
        }
        const double eta_loc = alpha_mid + eta_gap[static_cast<size_t>(row)] +
                               eta_prev[static_cast<size_t>(j - 1)] + re_u;
        const double* sh = static_shifts.data();
        if (has_npo) {
          const int zr = step_z_rows_rm[static_cast<size_t>(first) * K + (j - 1)] - 1;
          if (zr < 0 || zr >= n_z_gap) {
            possible = false;
            break;
          }
          sh = z_shifts.data() + static_cast<size_t>(zr) * M;
        }
        eval_cutpoints_direct(eta_loc, sh, k_lo - 1, k_hi, up.data(), low.data());
        double L_s = 0.0;
        for (int y = out_lo; y <= out_hi; ++y) {
          const double py = mostr::paths::detail::cell_probability(up.data(), low.data(), M, y);
          if (py < 0.0) {
            possible = false;
            break;
          }
          L_s += py * b_cur[static_cast<size_t>(y - 1)];
        }
        if (!possible) break;
        const double val = ws * L_s;
        unnorm[static_cast<size_t>(s)] = val;
        total += val;
      }

      if (!possible || !(total > 0.0) || !std::isfinite(total)) {
        write_prior();
      } else {
        const double inv_tot = 1.0 / total;
        for (int s = 0; s < S; ++s) dst_u[s] = unnorm[static_cast<size_t>(s)] * inv_tot;
      }
    }
  };

  if (eff_threads > 1 && D > 1) {
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(eff_threads)
    for (int d = 0; d < D; ++d) {
      run_draw(d);
    }
#else
    for (int d = 0; d < D; ++d) run_draw(d);
#endif
  } else {
    for (int d = 0; d < D; ++d) run_draw(d);
  }

  return out;
}
