#ifndef USE_FC_LEN_T
#define USE_FC_LEN_T
#endif

#include <cpp11.hpp>
#include <R_ext/Arith.h>
#include <R_ext/Utils.h>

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

constexpr double kLn2 = 0.693147180559945309417232121458;
constexpr double kUMaxGuard = 25.0;
constexpr double kMaxDuStep = 3.0;
constexpr double kRhoMin = -14.0;
constexpr double kRhoMax = 16.0;

inline double log1pexp(const double z) {
  if (z > 0.0) {
    return z + std::log1p(std::exp(-z));
  }
  return std::log1p(std::exp(z));
}

// Compute F(x) = 1 / (1 + exp(-x)), F(-x), and F(x) * F(-x) without overflow.
inline void logistic_f_pq(
    const double x,
    double& F_x,
    double& F_neg_x,
    double& pq_x) {
  if (x >= 0.0) {
    const double em = std::exp(-x);
    const double inv = 1.0 / (1.0 + em);
    F_x = inv;
    F_neg_x = em * inv;
    pq_x = F_x * F_neg_x;
  } else {
    const double ep = std::exp(x);
    const double inv = 1.0 / (1.0 + ep);
    F_x = ep * inv;
    F_neg_x = inv;
    pq_x = F_x * F_neg_x;
  }
}

// Exact gap log-likelihood and u-derivatives for d = exp(u) > 0:
//   phi    = log(1 - exp(-d))
//   d_dphi = d / (exp(d) - 1)                = -d/du [-phi(exp(u))]
//   psi    = d * (d*exp(d) - exp(d) + 1) / (exp(d) - 1)^2
//          = d^2/du^2 [-phi(exp(u))] > 0 for all d > 0.
// Uses Bernoulli-series expansions for small d so there is zero cancellation
// as d -> 0+ and zero overflow as d -> +inf.
inline void gap_u_terms(
    const double u,
    const double d,
    double& phi,
    double& d_dphi,
    double& psi) {
  if (d <= 1e-12) {
    phi = u + std::log1p(-0.5 * d + (d * d) / 6.0);
  } else if (d <= kLn2) {
    phi = std::log(-std::expm1(-d));
  } else if (d < 40.0) {
    phi = std::log1p(-std::exp(-d));
  } else {
    phi = (d < 710.0) ? -std::exp(-d) : 0.0;
  }

  if (d <= 1e-2) {
    const double d2 = d * d;
    d_dphi = 1.0 - 0.5 * d + d2 * (1.0 / 12.0 - d2 / 720.0);
    psi = d * (0.5 - d / 6.0 + d2 * d * (1.0 / 180.0 - d2 / 5040.0));
  } else if (d < 40.0) {
    const double e = std::exp(-d);
    const double om = 1.0 - e;
    d_dphi = d * e / om;
    psi = d * e * (d + std::expm1(-d)) / (om * om);
  } else if (d < 710.0) {
    const double e = std::exp(-d);
    d_dphi = d * e;
    psi = d * (d - 1.0) * e;
  } else {
    d_dphi = 0.0;
    psi = 0.0;
  }
}

inline double gap_phi_only(const double u, const double d) {
  if (d <= 1e-12) {
    return u + std::log1p(-0.5 * d + (d * d) / 6.0);
  }
  if (d <= kLn2) {
    return std::log(-std::expm1(-d));
  }
  if (d < 40.0) {
    return std::log1p(-std::exp(-d));
  }
  return (d < 710.0) ? -std::exp(-d) : 0.0;
}

// Thread-safe pure-C++ Cholesky factorization of symmetric PD matrix A (n x n,
// column-major, reads lower triangle). Writes lower-triangular L (column-major).
// When rel_pivot_tol > 0 or abs_pivot_tol > 0, rejects numerically singular
// pivots (e.g. machine-zero eigenvalues from complete separation whose sign can
// flip across x86_64/ARM64 FMA rounding) so callers add deterministic jitter
// instead of inverting 1e-12 noise into 1e+12 covariance blow-ups.
bool cholesky_lower(
    const double* A,
    double* L,
    const int n,
    double& logdet_out,
    const double rel_pivot_tol = 0.0,
    const double abs_pivot_tol = 0.0) {
  logdet_out = 0.0;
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
    const double floor_j = std::max(abs_pivot_tol, rel_pivot_tol * std::fabs(ajj));
    if (!(sum > floor_j) || !std::isfinite(sum)) {
      return false;
    }
    const double ljj = std::sqrt(sum);
    L[static_cast<size_t>(j) * n + j] = ljj;
    logdet_out += 2.0 * std::log(ljj);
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

// Solve L * L^T * x = b in-place (x initially holds b).
void cholesky_solve_vec(const double* L, const int n, double* x) {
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

// Compute A^{-1} from lower-triangular Cholesky factor L (both n x n col-major).
void cholesky_invert(const double* L, const int n, double* inv_out) {
  std::vector<double> col(static_cast<size_t>(n));
  for (int j = 0; j < n; ++j) {
    std::fill(col.begin(), col.end(), 0.0);
    col[static_cast<size_t>(j)] = 1.0;
    cholesky_solve_vec(L, n, col.data());
    std::memcpy(
        inv_out + static_cast<size_t>(j) * n,
        col.data(),
        static_cast<size_t>(n) * sizeof(double));
  }
  // Enforce exact symmetry.
  for (int j = 0; j < n; ++j) {
    for (int i = j + 1; i < n; ++i) {
      const double avg = 0.5 * (inv_out[static_cast<size_t>(j) * n + i] +
                                inv_out[static_cast<size_t>(i) * n + j]);
      inv_out[static_cast<size_t>(j) * n + i] = avg;
      inv_out[static_cast<size_t>(i) * n + j] = avg;
    }
  }
}

// Thread-safe cyclic Jacobi eigendecomposition of symmetric matrix A (n x n,
// column-major). Outputs eigenvalues (sorted descending) and orthonormal
// eigenvectors V (column-major, column j corresponds to evals[j]).
void symmetric_eigen_jacobi(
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

  constexpr int kMaxSweeps = 100;
  for (int sweep = 0; sweep < kMaxSweeps; ++sweep) {
    double max_off = 0.0;
    for (int q = 1; q < n; ++q) {
      for (int p = 0; p < q; ++p) {
        const double apq = std::fabs(A[static_cast<size_t>(q) * n + p]);
        if (apq > max_off) max_off = apq;
      }
    }
    if (max_off <= 1e-15) break;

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

  std::vector<int> order(static_cast<size_t>(n));
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](const int a, const int b) {
    return A[static_cast<size_t>(a) * n + a] > A[static_cast<size_t>(b) * n + b];
  });
  std::vector<double> V_sorted(static_cast<size_t>(n) * n);
  for (int j = 0; j < n; ++j) {
    const int src = order[static_cast<size_t>(j)];
    evals[static_cast<size_t>(j)] = A[static_cast<size_t>(src) * n + src];
    std::memcpy(
        V_sorted.data() + static_cast<size_t>(j) * n,
        V.data() + static_cast<size_t>(src) * n,
        static_cast<size_t>(n) * sizeof(double));
  }
  V.swap(V_sorted);
}

// 4x4 register-blocked H_out += A^T * A (lower triangle, column-major P x P)
// where A is column-major [blen x P]. Guaranteed thread-safe under OpenMP.
inline void syrk_self_tile_lower_add(
    const double* __restrict__ A,
    const int blen,
    const int P,
    double* __restrict__ H_out) {
  int j = 0;
  for (; j + 3 < P; j += 4) {
    const double* __restrict__ a0 = A + static_cast<size_t>(j) * blen;
    const double* __restrict__ a1 = A + static_cast<size_t>(j + 1) * blen;
    const double* __restrict__ a2 = A + static_cast<size_t>(j + 2) * blen;
    const double* __restrict__ a3 = A + static_cast<size_t>(j + 3) * blen;

    {
      double s00 = 0.0, s10 = 0.0, s20 = 0.0, s30 = 0.0;
      double s11 = 0.0, s21 = 0.0, s31 = 0.0;
      double s22 = 0.0, s32 = 0.0, s33 = 0.0;
      for (int r = 0; r < blen; ++r) {
        const double x0 = a0[r], x1 = a1[r], x2 = a2[r], x3 = a3[r];
        s00 += x0 * x0; s10 += x1 * x0; s20 += x2 * x0; s30 += x3 * x0;
        s11 += x1 * x1; s21 += x2 * x1; s31 += x3 * x1;
        s22 += x2 * x2; s32 += x3 * x2; s33 += x3 * x3;
      }
      const size_t c0 = static_cast<size_t>(j) * P;
      const size_t c1 = static_cast<size_t>(j + 1) * P;
      const size_t c2 = static_cast<size_t>(j + 2) * P;
      const size_t c3 = static_cast<size_t>(j + 3) * P;
      H_out[c0 + j] += s00;     H_out[c0 + j + 1] += s10;
      H_out[c0 + j + 2] += s20; H_out[c0 + j + 3] += s30;
      H_out[c1 + j + 1] += s11; H_out[c1 + j + 2] += s21; H_out[c1 + j + 3] += s31;
      H_out[c2 + j + 2] += s22; H_out[c2 + j + 3] += s32;
      H_out[c3 + j + 3] += s33;
    }

    int i = j + 4;
    for (; i + 3 < P; i += 4) {
      const double* __restrict__ b0 = A + static_cast<size_t>(i) * blen;
      const double* __restrict__ b1 = A + static_cast<size_t>(i + 1) * blen;
      const double* __restrict__ b2 = A + static_cast<size_t>(i + 2) * blen;
      const double* __restrict__ b3 = A + static_cast<size_t>(i + 3) * blen;
      double s00 = 0.0, s10 = 0.0, s20 = 0.0, s30 = 0.0;
      double s01 = 0.0, s11 = 0.0, s21 = 0.0, s31 = 0.0;
      double s02 = 0.0, s12 = 0.0, s22 = 0.0, s32 = 0.0;
      double s03 = 0.0, s13 = 0.0, s23 = 0.0, s33 = 0.0;
      for (int r = 0; r < blen; ++r) {
        const double x0 = a0[r], x1 = a1[r], x2 = a2[r], x3 = a3[r];
        const double y0 = b0[r], y1 = b1[r], y2 = b2[r], y3 = b3[r];
        s00 += y0 * x0; s10 += y1 * x0; s20 += y2 * x0; s30 += y3 * x0;
        s01 += y0 * x1; s11 += y1 * x1; s21 += y2 * x1; s31 += y3 * x1;
        s02 += y0 * x2; s12 += y1 * x2; s22 += y2 * x2; s32 += y3 * x2;
        s03 += y0 * x3; s13 += y1 * x3; s23 += y2 * x3; s33 += y3 * x3;
      }
      const size_t c0 = static_cast<size_t>(j) * P + i;
      const size_t c1 = static_cast<size_t>(j + 1) * P + i;
      const size_t c2 = static_cast<size_t>(j + 2) * P + i;
      const size_t c3 = static_cast<size_t>(j + 3) * P + i;
      H_out[c0 + 0] += s00; H_out[c0 + 1] += s10; H_out[c0 + 2] += s20; H_out[c0 + 3] += s30;
      H_out[c1 + 0] += s01; H_out[c1 + 1] += s11; H_out[c1 + 2] += s21; H_out[c1 + 3] += s31;
      H_out[c2 + 0] += s02; H_out[c2 + 1] += s12; H_out[c2 + 2] += s22; H_out[c2 + 3] += s32;
      H_out[c3 + 0] += s03; H_out[c3 + 1] += s13; H_out[c3 + 2] += s23; H_out[c3 + 3] += s33;
    }
    for (; i < P; ++i) {
      const double* __restrict__ bi = A + static_cast<size_t>(i) * blen;
      double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
      for (int r = 0; r < blen; ++r) {
        const double y = bi[r];
        s0 += y * a0[r]; s1 += y * a1[r]; s2 += y * a2[r]; s3 += y * a3[r];
      }
      H_out[static_cast<size_t>(j) * P + i] += s0;
      H_out[static_cast<size_t>(j + 1) * P + i] += s1;
      H_out[static_cast<size_t>(j + 2) * P + i] += s2;
      H_out[static_cast<size_t>(j + 3) * P + i] += s3;
    }
  }
  for (; j < P; ++j) {
    const double* __restrict__ aj = A + static_cast<size_t>(j) * blen;
    for (int i = j; i < P; ++i) {
      const double* __restrict__ bi = A + static_cast<size_t>(i) * blen;
      double s = 0.0;
      for (int r = 0; r < blen; ++r) {
        s += bi[r] * aj[r];
      }
      H_out[static_cast<size_t>(j) * P + i] += s;
    }
  }
}

struct PenaltyBlock {
  std::vector<int> idx;     // 0-based indices into theta
  int m = 0;
  std::vector<double> S;    // [m x m] column-major symmetric PSD
};

// Connected component of overlapping penalty blocks, with precomputed
// orthonormal basis Q of range(sum_{r in comp} S_r) so Q^T P_c(sp) Q is
// strictly positive definite for all sp > 0 (Wood 2011).
struct PenaltyComponent {
  std::vector<int> global_idx;  // sorted unique theta indices in this component
  std::vector<int> sp_ids;      // which S_list entries belong to this component
  int m = 0;                    // global_idx.size()
  int rank = 0;                 // numerical rank of sum_{r in comp} S_r
  std::vector<double> Q;        // [m x rank] column-major
  // Projected penalty matrices: proj_S[k] is [rank x rank] col-major = Q^T S_{sp_ids[k]} Q
  std::vector<std::vector<double>> proj_S;
  double single_logdet = 0.0;   // if sp_ids.size() == 1: log|proj_S[0]|
};

struct NonpoPathData {
  bool has_paths = false;
  int m = 0;
  int n_gap = 0;
  int n_z_gap = 0;
  int n_steps_total = 0;
  int n_start_weights = 0;
  bool has_prev = false;

  std::vector<double> x_gap_rm;          // [n_gap x p_loc] row-major
  std::vector<double> x_prev_rm;         // [K x p_loc] row-major or empty
  std::vector<double> z_gap_rm;          // [n_z_gap x q_tot] row-major or empty
  std::vector<int> absorbing;            // [K] 0/1
  std::vector<int> first_row;            // [m] 1-based into x_gap
  std::vector<int> first_z_row;          // [m] 1-based into z_gap (if q_tot > 0)
  std::vector<int> first_prev;           // [m] 1-based in 1..K (if has_prev)
  std::vector<int> first_step;           // [m] 1-based into lo/hi/step_rows
  std::vector<int> n_steps;              // [m]
  std::vector<double> stretch_weight;    // [m]
  std::vector<int> lo;                   // [n_steps_total] 1-based in 1..K
  std::vector<int> hi;                   // [n_steps_total] 1-based in 1..K
  std::vector<int> step_rows_rm;         // [n_steps_total x K] row-major, 1-based
  std::vector<int> step_z_rows_rm;       // [n_steps_total x K] row-major, 1-based
  std::vector<double> start_weights_rm;  // [n_start_weights x K] row-major
  std::vector<int> start_weight_index;   // [m] 0 or 1..n_start_weights

  // CSR of stretches per patient aligned with mod.n_pat.
  std::vector<int> stretch_pat_ptr;      // [mod.n_pat + 1]
  std::vector<int> stretch_pat_idx;      // [m]
};

struct NonpoModel {
  int n = 0;
  int n_likelihood_terms = 0;
  int p_loc = 0;
  int q_tot = 0;
  int K = 0;
  int M = 0;
  int G = 0;
  int k0 = 0;       // 0-based anchor threshold index = kmid - 1
  int n_terms = 0;
  int p_npo = 0;
  int P_tot = 0;
  int n_sp = 0;
  int n_pat = 0;
  bool has_pat = false;

  std::vector<double> X_loc_rm;  // [n x p_loc] row-major
  std::vector<double> Z_npo_rm;  // [n x q_tot] row-major
  std::vector<double> Z_col_max; // [q_tot] max_i |Z_npo[i, q]| for step-cap bound
  std::vector<int> y;            // [n] 0..K-1

  std::vector<int> term_z_start;
  std::vector<int> term_z_len;
  std::vector<int> term_ks;
  std::vector<int> term_gamma_start;
  std::vector<std::vector<double>> term_B_rm;  // [G x k_s] row-major

  std::vector<PenaltyBlock> S_blocks;
  std::vector<PenaltyComponent> components;

  // CSR index of rows per patient for bit-exact parallel J_cluster.
  std::vector<int> pat_ptr;
  std::vector<int> pat_rows;

  // Optional intermittent-missingness stretch data.
  NonpoPathData paths;
};

void build_penalty_components(NonpoModel& mod) {
  mod.components.clear();
  if (mod.n_sp == 0) return;

  // Union-find over S_blocks sharing any theta index.
  std::vector<int> parent(static_cast<size_t>(mod.n_sp));
  std::iota(parent.begin(), parent.end(), 0);
  auto find_root = [&](int x) {
    while (parent[static_cast<size_t>(x)] != x) {
      parent[static_cast<size_t>(x)] = parent[static_cast<size_t>(parent[static_cast<size_t>(x)])];
      x = parent[static_cast<size_t>(x)];
    }
    return x;
  };
  auto unite = [&](int a, int b) {
    a = find_root(a);
    b = find_root(b);
    if (a != b) parent[static_cast<size_t>(b)] = a;
  };

  std::vector<int> owner(static_cast<size_t>(mod.P_tot), -1);
  for (int r = 0; r < mod.n_sp; ++r) {
    for (const int idx : mod.S_blocks[static_cast<size_t>(r)].idx) {
      if (owner[static_cast<size_t>(idx)] == -1) {
        owner[static_cast<size_t>(idx)] = r;
      } else {
        unite(owner[static_cast<size_t>(idx)], r);
      }
    }
  }

  std::vector<int> comp_map(static_cast<size_t>(mod.n_sp), -1);
  for (int r = 0; r < mod.n_sp; ++r) {
    const int root = find_root(r);
    if (comp_map[static_cast<size_t>(root)] == -1) {
      comp_map[static_cast<size_t>(root)] = static_cast<int>(mod.components.size());
      mod.components.emplace_back();
    }
    mod.components[static_cast<size_t>(comp_map[static_cast<size_t>(root)])].sp_ids.push_back(r);
  }

  for (auto& comp : mod.components) {
    std::vector<int> idx_all;
    for (const int r : comp.sp_ids) {
      const auto& blk = mod.S_blocks[static_cast<size_t>(r)];
      idx_all.insert(idx_all.end(), blk.idx.begin(), blk.idx.end());
    }
    std::sort(idx_all.begin(), idx_all.end());
    idx_all.erase(std::unique(idx_all.begin(), idx_all.end()), idx_all.end());
    comp.global_idx = idx_all;
    comp.m = static_cast<int>(idx_all.size());
    if (comp.m == 0) continue;

    // Map global index -> local index in 0..comp.m-1.
    std::vector<int> g2l(static_cast<size_t>(mod.P_tot), -1);
    for (int i = 0; i < comp.m; ++i) {
      g2l[static_cast<size_t>(comp.global_idx[static_cast<size_t>(i)])] = i;
    }

    // Form S_sum = sum_{r in comp} (S_r / max_diag(S_r)) to determine exact range
    // without scale distortion across overlapping penalties.
    std::vector<double> S_sum(static_cast<size_t>(comp.m) * comp.m, 0.0);
    for (const int r : comp.sp_ids) {
      const auto& blk = mod.S_blocks[static_cast<size_t>(r)];
      double s_max = 0.0;
      for (int i = 0; i < blk.m; ++i) {
        const double d = std::fabs(blk.S[static_cast<size_t>(i) * blk.m + i]);
        if (d > s_max) s_max = d;
      }
      if (!(s_max > 0.0)) continue;
      const double inv = 1.0 / s_max;
      for (int cj = 0; cj < blk.m; ++cj) {
        const int lj = g2l[static_cast<size_t>(blk.idx[static_cast<size_t>(cj)])];
        for (int ci = 0; ci < blk.m; ++ci) {
          const int li = g2l[static_cast<size_t>(blk.idx[static_cast<size_t>(ci)])];
          S_sum[static_cast<size_t>(lj) * comp.m + li] +=
              inv * blk.S[static_cast<size_t>(cj) * blk.m + ci];
        }
      }
    }

    std::vector<double> evals, V;
    symmetric_eigen_jacobi(S_sum.data(), comp.m, evals, V);
    const double emax = (comp.m > 0 && evals[0] > 0.0) ? evals[0] : 0.0;
    const double tol = 1e-10 * emax;
    int rk = 0;
    while (rk < comp.m && evals[static_cast<size_t>(rk)] > tol) {
      ++rk;
    }
    comp.rank = rk;
    comp.Q.assign(static_cast<size_t>(comp.m) * rk, 0.0);
    if (rk > 0) {
      std::memcpy(
          comp.Q.data(),
          V.data(),
          static_cast<size_t>(comp.m) * rk * sizeof(double));
    }

    comp.proj_S.resize(comp.sp_ids.size());
    std::vector<double> S_loc(static_cast<size_t>(comp.m) * comp.m);
    std::vector<double> tmp(static_cast<size_t>(comp.m) * rk);
    for (size_t k = 0; k < comp.sp_ids.size(); ++k) {
      const auto& blk = mod.S_blocks[static_cast<size_t>(comp.sp_ids[k])];
      std::fill(S_loc.begin(), S_loc.end(), 0.0);
      for (int cj = 0; cj < blk.m; ++cj) {
        const int lj = g2l[static_cast<size_t>(blk.idx[static_cast<size_t>(cj)])];
        for (int ci = 0; ci < blk.m; ++ci) {
          const int li = g2l[static_cast<size_t>(blk.idx[static_cast<size_t>(ci)])];
          S_loc[static_cast<size_t>(lj) * comp.m + li] +=
              blk.S[static_cast<size_t>(cj) * blk.m + ci];
        }
      }
      // tmp = S_loc * Q  [m x rk]
      for (int c = 0; c < rk; ++c) {
        const double* qc = comp.Q.data() + static_cast<size_t>(c) * comp.m;
        double* tc = tmp.data() + static_cast<size_t>(c) * comp.m;
        for (int i = 0; i < comp.m; ++i) {
          double s = 0.0;
          for (int j = 0; j < comp.m; ++j) {
            s += S_loc[static_cast<size_t>(j) * comp.m + i] * qc[j];
          }
          tc[i] = s;
        }
      }
      // proj = Q^T * tmp  [rk x rk]
      auto& proj = comp.proj_S[k];
      proj.assign(static_cast<size_t>(rk) * rk, 0.0);
      for (int c = 0; c < rk; ++c) {
        const double* tc = tmp.data() + static_cast<size_t>(c) * comp.m;
        for (int r = c; r < rk; ++r) {
          const double* qr = comp.Q.data() + static_cast<size_t>(r) * comp.m;
          double s = 0.0;
          for (int i = 0; i < comp.m; ++i) s += qr[i] * tc[i];
          proj[static_cast<size_t>(c) * rk + r] = s;
          proj[static_cast<size_t>(r) * rk + c] = s;
        }
      }
    }

    if (comp.sp_ids.size() == 1 && comp.rank > 0) {
      std::vector<double> L(static_cast<size_t>(rk) * rk);
      double ld = 0.0;
      if (cholesky_lower(comp.proj_S[0].data(), L.data(), rk, ld)) {
        comp.single_logdet = ld;
      } else {
        std::vector<double> ev, evV;
        symmetric_eigen_jacobi(comp.proj_S[0].data(), rk, ev, evV);
        ld = 0.0;
        for (int j = 0; j < rk; ++j) {
          ld += std::log(std::max(ev[static_cast<size_t>(j)], 1e-300));
        }
        comp.single_logdet = ld;
      }
    }
  }
}

void build_model(
    const doubles_matrix<>& X_loc,
    const doubles_matrix<>& Z_npo,
    const integers& y,
    const int K,
    const int kmid,
    const integers& pat_id,
    const integers& term_z_start,
    const integers& term_z_len,
    const list& term_B_list,
    const list& S_list,
    NonpoModel& mod,
    const bool allow_zero_obs = false) {
  const int n = X_loc.nrow();
  const int p_loc = X_loc.ncol();
  const int q_tot = Z_npo.ncol();
  if (!allow_zero_obs && n < 1) cpp11::stop("X_loc must have at least 1 row.");
  if (y.size() != n) cpp11::stop("y length must equal nrow(X_loc).");
  if (Z_npo.nrow() != n && q_tot > 0) {
    cpp11::stop("Z_npo nrow must equal nrow(X_loc).");
  }
  if (K < 2) cpp11::stop("K must be at least 2.");
  const int M = K - 1;
  const int G = K - 2;
  if (kmid < 1 || kmid > M) {
    cpp11::stop("kmid must be in 1..(K - 1).");
  }

  mod.n = n;
  mod.n_likelihood_terms = n;
  mod.p_loc = p_loc;
  mod.q_tot = q_tot;
  mod.K = K;
  mod.M = M;
  mod.G = G;
  mod.k0 = kmid - 1;

  mod.y.resize(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const int yi = y[i];
    if (yi < 0 || yi >= K) {
      cpp11::stop("y values must be 0-based integers in 0..(K - 1).");
    }
    mod.y[static_cast<size_t>(i)] = yi;
  }

  mod.X_loc_rm.assign(static_cast<size_t>(n) * p_loc, 0.0);
  if (p_loc > 0) {
    const double* src = REAL(static_cast<SEXP>(X_loc));
    for (int j = 0; j < p_loc; ++j) {
      const double* col = src + static_cast<R_xlen_t>(j) * n;
      for (int i = 0; i < n; ++i) {
        mod.X_loc_rm[static_cast<size_t>(i) * p_loc + j] = col[i];
      }
    }
  }

  mod.Z_npo_rm.assign(static_cast<size_t>(n) * q_tot, 0.0);
  mod.Z_col_max.assign(static_cast<size_t>(q_tot), 0.0);
  if (q_tot > 0) {
    const double* src = REAL(static_cast<SEXP>(Z_npo));
    for (int j = 0; j < q_tot; ++j) {
      const double* col = src + static_cast<R_xlen_t>(j) * n;
      double mx = 0.0;
      for (int i = 0; i < n; ++i) {
        const double v = col[i];
        mod.Z_npo_rm[static_cast<size_t>(i) * q_tot + j] = v;
        const double av = std::fabs(v);
        if (av > mx) mx = av;
      }
      mod.Z_col_max[static_cast<size_t>(j)] = mx;
    }
  }

  const int n_terms = static_cast<int>(term_z_start.size());
  if (static_cast<int>(term_z_len.size()) != n_terms ||
      static_cast<int>(term_B_list.size()) != n_terms) {
    cpp11::stop("term_z_start, term_z_len, and term_B_list must have equal length.");
  }
  mod.n_terms = n_terms;
  mod.term_z_start.resize(static_cast<size_t>(n_terms));
  mod.term_z_len.resize(static_cast<size_t>(n_terms));
  mod.term_ks.resize(static_cast<size_t>(n_terms));
  mod.term_gamma_start.resize(static_cast<size_t>(n_terms));
  mod.term_B_rm.resize(static_cast<size_t>(n_terms));

  int p_npo = 0;
  for (int t = 0; t < n_terms; ++t) {
    const int zs = term_z_start[t];
    const int ql = term_z_len[t];
    if (zs < 0 || ql < 0 || zs + ql > q_tot) {
      cpp11::stop("Non-PO term column range exceeds Z_npo width.");
    }
    doubles_matrix<> Bt(term_B_list[t]);
    if (Bt.nrow() != G) {
      cpp11::stop("Each term_B_list matrix must have nrow == K - 2.");
    }
    const int ks = Bt.ncol();
    mod.term_z_start[static_cast<size_t>(t)] = zs;
    mod.term_z_len[static_cast<size_t>(t)] = ql;
    mod.term_ks[static_cast<size_t>(t)] = ks;
    mod.term_gamma_start[static_cast<size_t>(t)] = p_npo;
    p_npo += ql * ks;

    auto& B_rm = mod.term_B_rm[static_cast<size_t>(t)];
    B_rm.assign(static_cast<size_t>(G) * ks, 0.0);
    if (G > 0 && ks > 0) {
      const double* bsrc = REAL(static_cast<SEXP>(Bt));
      for (int b = 0; b < ks; ++b) {
        const double* col = bsrc + static_cast<R_xlen_t>(b) * G;
        for (int g = 0; g < G; ++g) {
          B_rm[static_cast<size_t>(g) * ks + b] = col[g];
        }
      }
    }
  }
  mod.p_npo = p_npo;
  mod.P_tot = 1 + p_loc + G + p_npo;

  const int n_sp = static_cast<int>(S_list.size());
  mod.n_sp = n_sp;
  mod.S_blocks.resize(static_cast<size_t>(n_sp));
  for (int r = 0; r < n_sp; ++r) {
    list item(S_list[r]);
    integers idx_r(item["idx"]);
    doubles_matrix<> S_r(item["S"]);
    const int mr = static_cast<int>(idx_r.size());
    if (S_r.nrow() != mr || S_r.ncol() != mr) {
      cpp11::stop("S_list entry S dimensions must match length(idx).");
    }
    auto& blk = mod.S_blocks[static_cast<size_t>(r)];
    blk.m = mr;
    blk.idx.resize(static_cast<size_t>(mr));
    for (int i = 0; i < mr; ++i) {
      const int gi = idx_r[i];
      if (gi < 0 || gi >= mod.P_tot) {
        cpp11::stop("S_list idx out of range 0..(P_tot - 1).");
      }
      blk.idx[static_cast<size_t>(i)] = gi;
    }
    blk.S.assign(static_cast<size_t>(mr) * mr, 0.0);
    if (mr > 0) {
      const double* ssrc = REAL(static_cast<SEXP>(S_r));
      for (int c = 0; c < mr; ++c) {
        for (int i = 0; i < mr; ++i) {
          blk.S[static_cast<size_t>(c) * mr + i] =
              0.5 * (ssrc[static_cast<R_xlen_t>(c) * mr + i] +
                     ssrc[static_cast<R_xlen_t>(i) * mr + c]);
        }
      }
    }
  }
  build_penalty_components(mod);

  if (pat_id.size() > 0) {
    if (pat_id.size() != n) {
      cpp11::stop("pat_id length must be 0 or nrow(X_loc).");
    }
    int max_p = -1;
    for (int i = 0; i < n; ++i) {
      const int pid = pat_id[i];
      if (pid < 0) cpp11::stop("pat_id must be non-negative 0-based integers.");
      if (pid > max_p) max_p = pid;
    }
    mod.has_pat = true;
    mod.n_pat = max_p + 1;
    mod.pat_ptr.assign(static_cast<size_t>(mod.n_pat + 1), 0);
    for (int i = 0; i < n; ++i) {
      mod.pat_ptr[static_cast<size_t>(pat_id[i] + 1)]++;
    }
    for (int c = 0; c < mod.n_pat; ++c) {
      mod.pat_ptr[static_cast<size_t>(c + 1)] += mod.pat_ptr[static_cast<size_t>(c)];
    }
    mod.pat_rows.resize(static_cast<size_t>(n));
    std::vector<int> cur(mod.pat_ptr.begin(), mod.pat_ptr.begin() + mod.n_pat);
    for (int i = 0; i < n; ++i) {
      const int pid = pat_id[i];
      mod.pat_rows[static_cast<size_t>(cur[static_cast<size_t>(pid)]++)] = i;
    }
  } else {
    mod.has_pat = false;
    mod.n_pat = n;
    mod.pat_ptr.resize(static_cast<size_t>(n + 1));
    mod.pat_rows.resize(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
      mod.pat_ptr[static_cast<size_t>(i)] = i;
      mod.pat_rows[static_cast<size_t>(i)] = i;
    }
    mod.pat_ptr[static_cast<size_t>(n)] = n;
  }
}

std::vector<double> nonpo_mat_to_rm(const doubles_matrix<>& mat) {
  const int nr = mat.nrow();
  const int nc = mat.ncol();
  std::vector<double> out(static_cast<size_t>(nr) * nc);
  if (nr > 0 && nc > 0) {
    const double* src = REAL(static_cast<SEXP>(mat));
    for (int c = 0; c < nc; ++c) {
      const double* col = src + static_cast<R_xlen_t>(c) * nr;
      for (int r = 0; r < nr; ++r) {
        out[static_cast<size_t>(r) * nc + c] = col[r];
      }
    }
  }
  return out;
}

std::vector<int> nonpo_imat_to_rm(const integers_matrix<>& mat) {
  const int nr = mat.nrow();
  const int nc = mat.ncol();
  std::vector<int> out(static_cast<size_t>(nr) * nc);
  if (nr > 0 && nc > 0) {
    const int* src = INTEGER(static_cast<SEXP>(mat));
    for (int c = 0; c < nc; ++c) {
      const int* col = src + static_cast<R_xlen_t>(c) * nr;
      for (int r = 0; r < nr; ++r) {
        out[static_cast<size_t>(r) * nc + c] = col[r];
      }
    }
  }
  return out;
}

void build_path_data(const list& path_data, NonpoModel& mod) {
  if (path_data.size() == 0) {
    if (mod.n < 1) {
      cpp11::stop("At least one observed transition or stretch is required.");
    }
    return;
  }

  auto& pd = mod.paths;
  doubles_matrix<> x_gap(path_data["x_gap"]);
  SEXP x_prev_s = path_data["x_prev"];
  SEXP z_gap_s = path_data["z_gap"];
  integers absorb(path_data["absorb"]);
  integers f_row(path_data["stretch_first_row"]);
  SEXP f_zrow_s = path_data["stretch_first_z_row"];
  SEXP f_prev_s = path_data["stretch_first_prev"];
  integers f_step(path_data["stretch_first_step"]);
  integers n_step(path_data["stretch_n_steps"]);
  doubles s_wt(path_data["stretch_weight"]);
  SEXP s_pat_s = path_data["stretch_pat_id"];
  SEXP n_pat_tot_s = path_data["n_pat_total"];
  integers s_lo(path_data["step_lo"]);
  integers s_hi(path_data["step_hi"]);
  integers_matrix<> s_rows(path_data["step_rows"]);
  SEXP s_zrows_s = path_data["step_z_rows"];
  SEXP sw_s = path_data["start_weights"];
  SEXP ssw_s = path_data["stretch_start_weight"];

  const int m = static_cast<int>(f_row.size());
  if (m == 0) {
    if (mod.n < 1) {
      cpp11::stop("At least one observed transition or stretch is required.");
    }
    return;
  }

  const int K = mod.K;
  const int p_loc = mod.p_loc;
  const int q_tot = mod.q_tot;
  const int n_gap = x_gap.nrow();
  const int n_steps = static_cast<int>(s_lo.size());

  if (n_gap > 0 && x_gap.ncol() != p_loc) {
    cpp11::stop("path_data$x_gap must have p_loc columns.");
  }
  if (static_cast<int>(f_step.size()) != m ||
      static_cast<int>(n_step.size()) != m ||
      static_cast<int>(s_wt.size()) != m) {
    cpp11::stop("path_data stretch vectors must all have length m.");
  }
  if (static_cast<int>(s_hi.size()) != n_steps ||
      s_rows.nrow() != n_steps ||
      (n_steps > 0 && s_rows.ncol() != K)) {
    cpp11::stop("path_data step_lo, step_hi and step_rows dimensions do not match.");
  }

  pd.has_paths = true;
  pd.m = m;
  pd.n_gap = n_gap;
  pd.n_steps_total = n_steps;
  pd.x_gap_rm = nonpo_mat_to_rm(x_gap);

  if (x_prev_s != R_NilValue) {
    doubles_matrix<> x_prev(x_prev_s);
    if (x_prev.nrow() > 0) {
      if (x_prev.nrow() != K || x_prev.ncol() != p_loc) {
        cpp11::stop("path_data$x_prev must have dim [K, p_loc] or [0, 0].");
      }
      pd.has_prev = true;
      pd.x_prev_rm = nonpo_mat_to_rm(x_prev);
    }
  }

  pd.absorbing.assign(static_cast<size_t>(K), 0);
  for (R_xlen_t pos = 0; pos < absorb.size(); ++pos) {
    const int st = absorb[pos];
    if (st == NA_INTEGER || st < 1 || st > K) {
      cpp11::stop("path_data$absorb must lie in 1..K.");
    }
    pd.absorbing[static_cast<size_t>(st - 1)] = 1;
  }

  pd.first_row.resize(static_cast<size_t>(m));
  pd.first_step.resize(static_cast<size_t>(m));
  pd.n_steps.resize(static_cast<size_t>(m));
  pd.stretch_weight.resize(static_cast<size_t>(m));
  for (int s = 0; s < m; ++s) {
    pd.first_row[static_cast<size_t>(s)] = f_row[s];
    pd.first_step[static_cast<size_t>(s)] = f_step[s];
    pd.n_steps[static_cast<size_t>(s)] = n_step[s];
    const double ws = s_wt[s];
    if (!std::isfinite(ws) || ws < 0.0) {
      cpp11::stop("path_data$stretch_weight must be finite and non-negative.");
    }
    pd.stretch_weight[static_cast<size_t>(s)] = ws;
  }

  if (pd.has_prev) {
    if (f_prev_s == R_NilValue) {
      cpp11::stop("path_data$stretch_first_prev is required when x_prev is supplied.");
    }
    integers fp(f_prev_s);
    if (static_cast<int>(fp.size()) != m) {
      cpp11::stop("path_data$stretch_first_prev must have length m.");
    }
    pd.first_prev.resize(static_cast<size_t>(m));
    for (int s = 0; s < m; ++s) pd.first_prev[static_cast<size_t>(s)] = fp[s];
  }

  pd.lo.resize(static_cast<size_t>(n_steps));
  pd.hi.resize(static_cast<size_t>(n_steps));
  for (int u = 0; u < n_steps; ++u) {
    pd.lo[static_cast<size_t>(u)] = s_lo[u];
    pd.hi[static_cast<size_t>(u)] = s_hi[u];
  }
  pd.step_rows_rm = nonpo_imat_to_rm(s_rows);

  if (sw_s != R_NilValue) {
    doubles_matrix<> sw(sw_s);
    if (sw.nrow() > 0) {
      if (sw.ncol() != K) {
        cpp11::stop("path_data$start_weights must have K columns.");
      }
      if (ssw_s == R_NilValue) {
        cpp11::stop("path_data$stretch_start_weight is required when start_weights is supplied.");
      }
      integers ssw(ssw_s);
      if (static_cast<int>(ssw.size()) != m) {
        cpp11::stop("path_data$stretch_start_weight must have length m.");
      }
      pd.n_start_weights = sw.nrow();
      pd.start_weights_rm = nonpo_mat_to_rm(sw);
      pd.start_weight_index.resize(static_cast<size_t>(m));
      for (int s = 0; s < m; ++s) pd.start_weight_index[static_cast<size_t>(s)] = ssw[s];
    }
  }

  // Validate location path structure using mostr::paths::validate().
  mostr::paths::Problem pchk;
  pchk.thresholds = mod.M;
  pchk.p = p_loc;
  pchk.n_gap = n_gap;
  pchk.x_gap = pd.x_gap_rm.data();
  pchk.x_prev = pd.has_prev ? pd.x_prev_rm.data() : nullptr;
  pchk.absorbing = pd.absorbing.data();
  pchk.m = m;
  pchk.first_row = pd.first_row.data();
  pchk.first_prev = pd.has_prev ? pd.first_prev.data() : nullptr;
  pchk.first_step = pd.first_step.data();
  pchk.n_steps = pd.n_steps.data();
  pchk.stretch_weight = pd.stretch_weight.data();
  pchk.n_steps_total = n_steps;
  pchk.lo = pd.lo.data();
  pchk.hi = pd.hi.data();
  pchk.step_rows = pd.step_rows_rm.data();
  if (pd.n_start_weights > 0) {
    pchk.n_start_weights = pd.n_start_weights;
    pchk.start_weights = pd.start_weights_rm.data();
    pchk.start_weight_index = pd.start_weight_index.data();
  }
  try {
    mostr::paths::validate(pchk, false);
  } catch (const std::exception& e) {
    cpp11::stop("%s", e.what());
  }

  // Parse and validate Z_npo stretch design rows when q_tot > 0 && p_npo > 0.
  if (q_tot > 0 && mod.p_npo > 0 && mod.G > 0) {
    if (z_gap_s == R_NilValue || s_zrows_s == R_NilValue || f_zrow_s == R_NilValue) {
      cpp11::stop("path_data must include z_gap, stretch_first_z_row and step_z_rows for non-PO models.");
    }
    doubles_matrix<> z_gap(z_gap_s);
    integers f_zrow(f_zrow_s);
    integers_matrix<> s_zrows(s_zrows_s);
    if (z_gap.ncol() != q_tot) {
      cpp11::stop("path_data$z_gap must have q_tot columns.");
    }
    if (static_cast<int>(f_zrow.size()) != m) {
      cpp11::stop("path_data$stretch_first_z_row must have length m.");
    }
    if (s_zrows.nrow() != n_steps || (n_steps > 0 && s_zrows.ncol() != K)) {
      cpp11::stop("path_data$step_z_rows must have dim [n_steps_total, K].");
    }
    pd.n_z_gap = z_gap.nrow();
    pd.z_gap_rm = nonpo_mat_to_rm(z_gap);
    pd.first_z_row.resize(static_cast<size_t>(m));
    for (int s = 0; s < m; ++s) pd.first_z_row[static_cast<size_t>(s)] = f_zrow[s];
    pd.step_z_rows_rm = nonpo_imat_to_rm(s_zrows);

    // Update mod.Z_col_max so inner step-cap bounds |du| over stretches too.
    for (int r = 0; r < pd.n_z_gap; ++r) {
      const double* zr = pd.z_gap_rm.data() + static_cast<size_t>(r) * q_tot;
      for (int q = 0; q < q_tot; ++q) {
        const double av = std::fabs(zr[q]);
        if (av > mod.Z_col_max[static_cast<size_t>(q)]) {
          mod.Z_col_max[static_cast<size_t>(q)] = av;
        }
      }
    }

    // Validate all reachable z-row indices.
    for (int s = 0; s < m; ++s) {
      const int sw_idx = pd.n_start_weights > 0 ? pd.start_weight_index[static_cast<size_t>(s)] : 0;
      const int u0 = pd.first_step[static_cast<size_t>(s)] - 1;
      if (sw_idx == 0) {
        const int zr = pd.first_z_row[static_cast<size_t>(s)];
        if (zr < 1 || zr > pd.n_z_gap) {
          cpp11::stop("path_data$stretch_first_z_row must lie in 1..nrow(z_gap).");
        }
      } else {
        const double* sw = pd.start_weights_rm.data() + static_cast<size_t>(sw_idx - 1) * K;
        for (int j = 1; j <= K; ++j) {
          if (!(sw[j - 1] > 0.0)) continue;
          const int zr = pd.step_z_rows_rm[static_cast<size_t>(u0) * K + (j - 1)];
          if (zr < 1 || zr > pd.n_z_gap) {
            cpp11::stop("path_data$step_z_rows needs a row in 1..nrow(z_gap) for every positive-weight start.");
          }
        }
      }
      for (int t = 1; t < pd.n_steps[static_cast<size_t>(s)]; ++t) {
        const int u = u0 + t;
        for (int j = pd.lo[static_cast<size_t>(u - 1)]; j <= pd.hi[static_cast<size_t>(u - 1)]; ++j) {
          if (pd.absorbing[static_cast<size_t>(j - 1)]) continue;
          const int zr = pd.step_z_rows_rm[static_cast<size_t>(u) * K + (j - 1)];
          if (zr < 1 || zr > pd.n_z_gap) {
            cpp11::stop("path_data$step_z_rows needs a row in 1..nrow(z_gap) for every non-absorbing previous state.");
          }
        }
      }
    }
  }

  mod.n_likelihood_terms = mod.n + m;

  // Build stretch-per-patient CSR aligned with mod.n_pat.
  std::vector<int> sp_id;
  bool has_sp_id = false;
  if (s_pat_s != R_NilValue) {
    integers sp_r(s_pat_s);
    if (sp_r.size() > 0) {
      if (static_cast<int>(sp_r.size()) != m) {
        cpp11::stop("path_data$stretch_pat_id must have length 0 or m.");
      }
      has_sp_id = true;
      sp_id.resize(static_cast<size_t>(m));
      for (int s = 0; s < m; ++s) {
        const int pid = sp_r[s];
        if (pid < 0) cpp11::stop("path_data$stretch_pat_id must be non-negative 0-based integers.");
        sp_id[static_cast<size_t>(s)] = pid;
      }
    }
  }

  int n_pat_tot = mod.n_pat;
  if (n_pat_tot_s != R_NilValue && Rf_length(n_pat_tot_s) >= 1) {
    n_pat_tot = std::max(n_pat_tot, cpp11::as_cpp<int>(n_pat_tot_s));
  }

  if (mod.has_pat || has_sp_id) {
    mod.has_pat = true;
    if (has_sp_id) {
      for (int s = 0; s < m; ++s) {
        if (sp_id[static_cast<size_t>(s)] + 1 > n_pat_tot) {
          n_pat_tot = sp_id[static_cast<size_t>(s)] + 1;
        }
      }
    } else {
      // Observed rows were clustered but stretches have no pat_id -> assign each
      // stretch its own cluster id after existing patients.
      sp_id.resize(static_cast<size_t>(m));
      for (int s = 0; s < m; ++s) sp_id[static_cast<size_t>(s)] = n_pat_tot + s;
      n_pat_tot += m;
    }
    // Extend observed pat_ptr if new stretch-only patients increased n_pat.
    if (n_pat_tot > mod.n_pat) {
      mod.pat_ptr.resize(static_cast<size_t>(n_pat_tot + 1), mod.n);
      mod.n_pat = n_pat_tot;
    }
  } else {
    // Unclustered: each observed row (0..n-1) and each stretch (n..n+m-1) is its own unit.
    sp_id.resize(static_cast<size_t>(m));
    for (int s = 0; s < m; ++s) sp_id[static_cast<size_t>(s)] = mod.n + s;
    const int new_npat = mod.n + m;
    mod.pat_ptr.resize(static_cast<size_t>(new_npat + 1), mod.n);
    mod.n_pat = new_npat;
  }

  pd.stretch_pat_ptr.assign(static_cast<size_t>(mod.n_pat + 1), 0);
  for (int s = 0; s < m; ++s) {
    pd.stretch_pat_ptr[static_cast<size_t>(sp_id[static_cast<size_t>(s)] + 1)]++;
  }
  for (int c = 0; c < mod.n_pat; ++c) {
    pd.stretch_pat_ptr[static_cast<size_t>(c + 1)] += pd.stretch_pat_ptr[static_cast<size_t>(c)];
  }
  pd.stretch_pat_idx.resize(static_cast<size_t>(m));
  std::vector<int> cur(pd.stretch_pat_ptr.begin(), pd.stretch_pat_ptr.begin() + mod.n_pat);
  for (int s = 0; s < m; ++s) {
    const int pid = sp_id[static_cast<size_t>(s)];
    pd.stretch_pat_idx[static_cast<size_t>(cur[static_cast<size_t>(pid)]++)] = s;
  }
}

// Collapse term-wise W_t * B_t^T into A [q_tot x G] row-major for fast row eval.
void build_A_matrix(
    const NonpoModel& mod,
    const double* theta,
    std::vector<double>& A_rm) {
  A_rm.assign(static_cast<size_t>(mod.q_tot) * mod.G, 0.0);
  if (mod.G == 0 || mod.p_npo == 0) return;
  const double* gamma = theta + 1 + mod.p_loc + mod.G;
  for (int t = 0; t < mod.n_terms; ++t) {
    const int zs = mod.term_z_start[static_cast<size_t>(t)];
    const int qt = mod.term_z_len[static_cast<size_t>(t)];
    const int ks = mod.term_ks[static_cast<size_t>(t)];
    const double* Wt = gamma + mod.term_gamma_start[static_cast<size_t>(t)];
    const double* Bt = mod.term_B_rm[static_cast<size_t>(t)].data();
    for (int r = 0; r < qt; ++r) {
      double* A_row = A_rm.data() + static_cast<size_t>(zs + r) * mod.G;
      for (int g = 0; g < mod.G; ++g) {
        const double* Bg = Bt + static_cast<size_t>(g) * ks;
        double s = 0.0;
        for (int b = 0; b < ks; ++b) {
          s += Wt[static_cast<size_t>(b) * qt + r] * Bg[b];
        }
        A_row[g] = s;
      }
    }
  }
}

// Assemble full P_mat = sum_r sp[r] * S_r [P_tot x P_tot] column-major.
void assemble_P_mat(
    const NonpoModel& mod,
    const std::vector<double>& sp,
    std::vector<double>& P_mat) {
  P_mat.assign(static_cast<size_t>(mod.P_tot) * mod.P_tot, 0.0);
  for (int r = 0; r < mod.n_sp; ++r) {
    const double lam = sp[static_cast<size_t>(r)];
    if (lam == 0.0) continue;
    const auto& blk = mod.S_blocks[static_cast<size_t>(r)];
    for (int cj = 0; cj < blk.m; ++cj) {
      const int gj = blk.idx[static_cast<size_t>(cj)];
      for (int ci = 0; ci < blk.m; ++ci) {
        const int gi = blk.idx[static_cast<size_t>(ci)];
        P_mat[static_cast<size_t>(gj) * mod.P_tot + gi] +=
            lam * blk.S[static_cast<size_t>(cj) * blk.m + ci];
      }
    }
  }
}

// Compute penalty quadratic form 0.5 * theta^T P theta and gradient P * theta.
double eval_penalty_quad_grad(
    const NonpoModel& mod,
    const std::vector<double>& sp,
    const double* theta,
    double* pen_grad_out) {
  if (pen_grad_out != nullptr) {
    std::fill(pen_grad_out, pen_grad_out + mod.P_tot, 0.0);
  }
  double quad = 0.0;
  for (int r = 0; r < mod.n_sp; ++r) {
    const double lam = sp[static_cast<size_t>(r)];
    if (lam == 0.0) continue;
    const auto& blk = mod.S_blocks[static_cast<size_t>(r)];
    double q_r = 0.0;
    for (int ci = 0; ci < blk.m; ++ci) {
      const int gi = blk.idx[static_cast<size_t>(ci)];
      double s = 0.0;
      for (int cj = 0; cj < blk.m; ++cj) {
        s += blk.S[static_cast<size_t>(cj) * blk.m + ci] *
             theta[blk.idx[static_cast<size_t>(cj)]];
      }
      if (pen_grad_out != nullptr) {
        pen_grad_out[gi] += lam * s;
      }
      q_r += theta[gi] * s;
    }
    quad += lam * q_r;
  }
  return 0.5 * quad;
}

// Compute theta^T S_r theta for a single penalty block r.
double eval_theta_Sr_theta(
    const NonpoModel& mod,
    const int r,
    const double* theta) {
  const auto& blk = mod.S_blocks[static_cast<size_t>(r)];
  double q = 0.0;
  for (int ci = 0; ci < blk.m; ++ci) {
    const int gi = blk.idx[static_cast<size_t>(ci)];
    double s = 0.0;
    for (int cj = 0; cj < blk.m; ++cj) {
      s += blk.S[static_cast<size_t>(cj) * blk.m + ci] *
           theta[blk.idx[static_cast<size_t>(cj)]];
    }
    q += theta[gi] * s;
  }
  return std::max(0.0, q);
}

// Compute tr(V * S_r) where V is symmetric [P_tot x P_tot] col-major.
double eval_tr_V_Sr(
    const NonpoModel& mod,
    const int r,
    const double* V) {
  const auto& blk = mod.S_blocks[static_cast<size_t>(r)];
  double tr = 0.0;
  for (int cj = 0; cj < blk.m; ++cj) {
    const int gj = blk.idx[static_cast<size_t>(cj)];
    for (int ci = 0; ci < blk.m; ++ci) {
      const int gi = blk.idx[static_cast<size_t>(ci)];
      tr += V[static_cast<size_t>(gj) * mod.P_tot + gi] *
            blk.S[static_cast<size_t>(cj) * blk.m + ci];
    }
  }
  return tr;
}

// Compute log_+|P(sp)| and tr(P(sp)^+ S_r) for all r = 0..n_sp-1 using
// precomputed orthonormal range bases Q_c (Wood 2011).
//
// A smoothing parameter fixed at exactly 0 (allowed by `s(..., sp = 0)` and
// `non_po_sp = 0`) leaves its block unpenalised: it adds nothing to P(sp), so
// it is left out of the log-determinant and its directions out of the rank,
// as when the block is not penalised at all. Treating it as log(0) made the
// REML criterion undefined and failed every fit that also selects another sp
// by REML. Only fixed sp can be 0 (free sp live on log scale), so the set of
// zero blocks, and hence the rank, stays the same throughout one REML search.
bool eval_penalty_logdet_and_traces(
    const NonpoModel& mod,
    const std::vector<double>& sp,
    double& logdet_P_out,
    std::vector<double>& tr_Pplus_S) {
  logdet_P_out = 0.0;
  tr_Pplus_S.assign(static_cast<size_t>(mod.n_sp), 0.0);

  for (const auto& comp : mod.components) {
    int rk = comp.rank;
    if (rk == 0) continue;
    int n_pos = 0;
    for (const int r : comp.sp_ids) {
      const double lam = sp[static_cast<size_t>(r)];
      if (!std::isfinite(lam) || lam < 0.0) return false;
      if (lam > 0.0) ++n_pos;
    }
    if (n_pos == 0) continue;  // every block of the component is unpenalised
    if (comp.sp_ids.size() == 1) {
      const int r = comp.sp_ids[0];
      const double lam = sp[static_cast<size_t>(r)];
      logdet_P_out += static_cast<double>(rk) * std::log(lam) + comp.single_logdet;
      tr_Pplus_S[static_cast<size_t>(r)] = static_cast<double>(rk) / lam;
      continue;
    }

    std::vector<double> P_proj(static_cast<size_t>(rk) * rk, 0.0);
    for (size_t k = 0; k < comp.sp_ids.size(); ++k) {
      const double lam = sp[static_cast<size_t>(comp.sp_ids[k])];
      if (lam == 0.0) continue;
      const auto& ps = comp.proj_S[k];
      for (size_t idx = 0; idx < P_proj.size(); ++idx) {
        P_proj[idx] += lam * ps[idx];
      }
    }

    // With some blocks at sp = 0, P_proj is singular on the component's range.
    // Restrict it to the range of the positive-sp blocks, found (as in
    // build_penalty_components) from their max-diagonal-scaled sum so that the
    // rank does not depend on the sp values, and take the log-determinant and
    // pseudo-inverse there.
    std::vector<double> Q2;  // [comp.rank x rk2] basis inside the projected space
    const int rk_full = rk;
    if (n_pos < static_cast<int>(comp.sp_ids.size())) {
      std::vector<double> T(static_cast<size_t>(rk_full) * rk_full, 0.0);
      for (size_t k = 0; k < comp.sp_ids.size(); ++k) {
        if (sp[static_cast<size_t>(comp.sp_ids[k])] == 0.0) continue;
        const auto& ps = comp.proj_S[k];
        double s_max = 0.0;
        for (int i = 0; i < rk_full; ++i) {
          s_max = std::max(s_max, std::fabs(ps[static_cast<size_t>(i) * rk_full + i]));
        }
        if (!(s_max > 0.0)) continue;
        for (size_t idx = 0; idx < T.size(); ++idx) T[idx] += ps[idx] / s_max;
      }
      std::vector<double> ev_t, V_t;
      symmetric_eigen_jacobi(T.data(), rk_full, ev_t, V_t);
      const double emax_t = (ev_t[0] > 0.0) ? ev_t[0] : 0.0;
      int rk2 = 0;
      while (rk2 < rk_full && ev_t[static_cast<size_t>(rk2)] > 1e-10 * emax_t) ++rk2;
      if (rk2 == 0) continue;
      Q2.assign(V_t.begin(), V_t.begin() + static_cast<size_t>(rk_full) * rk2);
      // P_proj <- Q2^T P_proj Q2  [rk2 x rk2]
      std::vector<double> tmp(static_cast<size_t>(rk_full) * rk2, 0.0);
      for (int c = 0; c < rk2; ++c) {
        const double* qc = Q2.data() + static_cast<size_t>(c) * rk_full;
        for (int i = 0; i < rk_full; ++i) {
          double s = 0.0;
          for (int j = 0; j < rk_full; ++j) {
            s += P_proj[static_cast<size_t>(j) * rk_full + i] * qc[j];
          }
          tmp[static_cast<size_t>(c) * rk_full + i] = s;
        }
      }
      std::vector<double> P2(static_cast<size_t>(rk2) * rk2, 0.0);
      for (int c = 0; c < rk2; ++c) {
        for (int r = 0; r < rk2; ++r) {
          const double* qr = Q2.data() + static_cast<size_t>(r) * rk_full;
          const double* tc = tmp.data() + static_cast<size_t>(c) * rk_full;
          double s = 0.0;
          for (int i = 0; i < rk_full; ++i) s += qr[i] * tc[i];
          P2[static_cast<size_t>(c) * rk2 + r] = s;
        }
      }
      P_proj.swap(P2);
      rk = rk2;
    }

    std::vector<double> L(static_cast<size_t>(rk) * rk);
    std::vector<double> P_inv(static_cast<size_t>(rk) * rk);
    double ld = 0.0;
    if (cholesky_lower(P_proj.data(), L.data(), rk, ld)) {
      logdet_P_out += ld;
      cholesky_invert(L.data(), rk, P_inv.data());
    } else {
      std::vector<double> ev, V;
      symmetric_eigen_jacobi(P_proj.data(), rk, ev, V);
      std::fill(P_inv.begin(), P_inv.end(), 0.0);
      ld = 0.0;
      const double floor_e = 1e-14 * std::max(1.0, ev[0]);
      for (int j = 0; j < rk; ++j) {
        const double ej = std::max(ev[static_cast<size_t>(j)], floor_e);
        ld += std::log(ej);
        const double inv_e = 1.0 / ej;
        const double* vj = V.data() + static_cast<size_t>(j) * rk;
        for (int c = 0; c < rk; ++c) {
          for (int r = 0; r < rk; ++r) {
            P_inv[static_cast<size_t>(c) * rk + r] += inv_e * vj[r] * vj[c];
          }
        }
      }
      logdet_P_out += ld;
    }

    if (!Q2.empty()) {
      // Map the pseudo-inverse back to the component's projected space:
      // P^+ = Q2 P2^{-1} Q2^T  [rk_full x rk_full].
      std::vector<double> full(static_cast<size_t>(rk_full) * rk_full, 0.0);
      for (int c = 0; c < rk_full; ++c) {
        for (int r = 0; r < rk_full; ++r) {
          double s = 0.0;
          for (int a = 0; a < rk; ++a) {
            const double qra = Q2[static_cast<size_t>(a) * rk_full + r];
            if (qra == 0.0) continue;
            for (int b = 0; b < rk; ++b) {
              s += qra * P_inv[static_cast<size_t>(b) * rk + a] *
                   Q2[static_cast<size_t>(b) * rk_full + c];
            }
          }
          full[static_cast<size_t>(c) * rk_full + r] = s;
        }
      }
      P_inv.swap(full);
    }

    for (size_t k = 0; k < comp.sp_ids.size(); ++k) {
      const int r = comp.sp_ids[k];
      const auto& ps = comp.proj_S[k];
      double tr = 0.0;
      for (size_t idx = 0; idx < P_inv.size(); ++idx) {
        tr += P_inv[idx] * ps[idx];
      }
      tr_Pplus_S[static_cast<size_t>(r)] = tr;
    }
  }
  return true;
}

// Build a read-only mostr::paths::Problem pointing to mod.paths (stretches only).
mostr::paths::Problem make_po_stretch_problem(const NonpoModel& mod) {
  const auto& pd = mod.paths;
  mostr::paths::Problem prob;
  prob.thresholds = mod.M;
  prob.p = mod.p_loc;
  prob.n_obs = 0;
  prob.n_gap = pd.n_gap;
  prob.x_gap = pd.x_gap_rm.data();
  prob.x_prev = pd.has_prev ? pd.x_prev_rm.data() : nullptr;
  prob.absorbing = pd.absorbing.data();
  prob.m = pd.m;
  prob.first_row = pd.first_row.data();
  prob.first_prev = pd.has_prev ? pd.first_prev.data() : nullptr;
  prob.first_step = pd.first_step.data();
  prob.n_steps = pd.n_steps.data();
  prob.stretch_weight = pd.stretch_weight.data();
  prob.n_steps_total = pd.n_steps_total;
  prob.lo = pd.lo.data();
  prob.hi = pd.hi.data();
  prob.step_rows = pd.step_rows_rm.data();
  if (pd.n_start_weights > 0) {
    prob.n_start_weights = pd.n_start_weights;
    prob.start_weights = pd.start_weights_rm.data();
    prob.start_weight_index = pd.start_weight_index.data();
  }
  return prob;
}

inline void eval_nonpo_cutpoints_range(
    const double eta_mid,
    const double* shifts,
    const int kb,
    const int ke,
    double* up,
    double* low) {
  for (int m = kb; m < ke; ++m) {
    const double z = eta_mid + shifts[m];
    const double e = std::exp(-std::fabs(z));
    const double big = 1.0 / (1.0 + e);
    const double small = e * big;
    up[m] = z >= 0.0 ? big : small;
    low[m] = z >= 0.0 ? small : big;
  }
}

// Compute log-likelihood of stretches only (returns false if |u_g| > kUMaxGuard
// or any weighted stretch is impossible). Uses fixed chunk partitioning for
// 0.0e+00 bit-exactness across 1T vs >1T.
bool eval_stretches_nll_only(
    const NonpoModel& mod,
    const double* theta,
    const std::vector<double>& A_rm,
    const int n_threads,
    double& ll_stretches_out) {
  ll_stretches_out = 0.0;
  const auto& pd = mod.paths;
  if (!pd.has_paths || pd.m == 0) return true;

  const int M = mod.M;
  const int G = mod.G;
  const int K = mod.K;
  const int k0 = mod.k0;
  const int p_loc = mod.p_loc;
  const int q_tot = mod.q_tot;
  const double alpha_mid = theta[0];
  const double* beta = theta + 1;
  const double* delta = theta + 1 + p_loc;

  if (q_tot == 0 || mod.p_npo == 0 || G == 0) {
    std::vector<double> alpha(static_cast<size_t>(M), alpha_mid);
    for (int g = 0; g < G; ++g) {
      if (!std::isfinite(delta[g]) || std::fabs(delta[g]) > kUMaxGuard) return false;
    }
    for (int m = k0 - 1; m >= 0; --m) alpha[static_cast<size_t>(m)] = alpha[static_cast<size_t>(m + 1)] + std::exp(delta[m]);
    for (int m = k0 + 1; m < M; ++m) alpha[static_cast<size_t>(m)] = alpha[static_cast<size_t>(m - 1)] - std::exp(delta[m - 1]);
    mostr::paths::Problem prob = make_po_stretch_problem(mod);
    mostr::paths::Output out;
    out.order = 0;
    mostr::paths::evaluate(prob, alpha.data(), beta, out, n_threads);
    if (!std::isfinite(out.loglik)) return false;
    ll_stretches_out = out.loglik;
    return true;
  }

  // General non_po (q_tot > 0 && p_npo > 0 && G > 0).
  const int n_z = pd.n_z_gap;
  std::vector<double> z_shifts(static_cast<size_t>(n_z) * M, 0.0);
  std::vector<double> gap_buf(static_cast<size_t>(G));
  for (int rz = 0; rz < n_z; ++rz) {
    const double* zr = pd.z_gap_rm.data() + static_cast<size_t>(rz) * q_tot;
    for (int g = 0; g < G; ++g) {
      double ug = delta[g];
      for (int q = 0; q < q_tot; ++q) ug += zr[q] * A_rm[static_cast<size_t>(q) * G + g];
      if (!std::isfinite(ug) || std::fabs(ug) > kUMaxGuard) return false;
      gap_buf[static_cast<size_t>(g)] = std::exp(ug);
    }
    double* sh = z_shifts.data() + static_cast<size_t>(rz) * M;
    sh[k0] = 0.0;
    for (int m = k0 - 1; m >= 0; --m) sh[m] = sh[m + 1] + gap_buf[static_cast<size_t>(m)];
    for (int m = k0 + 1; m < M; ++m) sh[m] = sh[m - 1] - gap_buf[static_cast<size_t>(m - 1)];
  }

  std::vector<double> eta_gap(static_cast<size_t>(pd.n_gap), 0.0);
  for (int r = 0; r < pd.n_gap; ++r) {
    eta_gap[static_cast<size_t>(r)] =
        mostr::paths::detail::dot(pd.x_gap_rm.data() + static_cast<size_t>(r) * p_loc, beta, p_loc);
  }
  std::vector<double> eta_prev(static_cast<size_t>(K), 0.0);
  if (pd.has_prev) {
    for (int j = 0; j < K; ++j) {
      eta_prev[static_cast<size_t>(j)] =
          mostr::paths::detail::dot(pd.x_prev_rm.data() + static_cast<size_t>(j) * p_loc, beta, p_loc);
    }
  }

  const int m_tot = pd.m;
  const int n_chunks = (m_tot >= 256) ? 16 : ((m_tot >= 64) ? 4 : 1);
  std::vector<double> ll_ch(static_cast<size_t>(n_chunks), 0.0);
  std::vector<unsigned char> bad_ch(static_cast<size_t>(n_chunks), 0);

  auto run_chunk = [&](const int ch) {
    const int s0 = static_cast<int>((static_cast<long long>(ch) * m_tot) / n_chunks);
    const int s1 = static_cast<int>((static_cast<long long>(ch + 1) * m_tot) / n_chunks);
    std::vector<double> up(static_cast<size_t>(M));
    std::vector<double> low(static_cast<size_t>(M));
    std::vector<double> a_prev(static_cast<size_t>(K));
    std::vector<double> a_cur(static_cast<size_t>(K));
    double ll_loc = 0.0;

    for (int s = s0; s < s1; ++s) {
      const double weight = pd.stretch_weight[static_cast<size_t>(s)];
      if (weight == 0.0) continue;
      const int first = pd.first_step[static_cast<size_t>(s)] - 1;
      const int steps = pd.n_steps[static_cast<size_t>(s)];
      const int sw_idx = pd.n_start_weights > 0 ? pd.start_weight_index[static_cast<size_t>(s)] : 0;
      const double* sw = sw_idx > 0
          ? pd.start_weights_rm.data() + static_cast<size_t>(sw_idx - 1) * K
          : nullptr;
      const int fprev = (sw == nullptr && pd.has_prev) ? pd.first_prev[static_cast<size_t>(s)] : 1;

      double log_f = 0.0;
      double scale_prod = 1.0;
      for (int t = 1; t <= steps; ++t) {
        const int u = first + t - 1;
        const int out_lo = pd.lo[static_cast<size_t>(u)];
        const int out_hi = pd.hi[static_cast<size_t>(u)];
        const int kb = std::max(1, out_lo - 1) - 1;
        const int ke = std::min(M, out_hi);
        std::fill(a_cur.begin() + (out_lo - 1), a_cur.begin() + out_hi, 0.0);

        if (t == 1) {
          if (sw == nullptr) {
            const int row = pd.first_row[static_cast<size_t>(s)] - 1;
            const int zrow = pd.first_z_row[static_cast<size_t>(s)] - 1;
            const double eta_loc = alpha_mid + eta_gap[static_cast<size_t>(row)] +
                                   eta_prev[static_cast<size_t>(fprev - 1)];
            eval_nonpo_cutpoints_range(eta_loc, z_shifts.data() + static_cast<size_t>(zrow) * M,
                                       kb, ke, up.data(), low.data());
            for (int y = out_lo; y <= out_hi; ++y) {
              const double py = mostr::paths::detail::cell_probability(up.data(), low.data(), M, y);
              if (py < 0.0) { bad_ch[static_cast<size_t>(ch)] = 1; return; }
              a_cur[static_cast<size_t>(y - 1)] = py;
            }
          } else {
            for (int j = 1; j <= K; ++j) {
              const double wj = sw[j - 1];
              if (!(wj > 0.0)) continue;
              const int row = pd.step_rows_rm[static_cast<size_t>(u) * K + (j - 1)] - 1;
              const int zrow = pd.step_z_rows_rm[static_cast<size_t>(u) * K + (j - 1)] - 1;
              const double eta_loc = alpha_mid + eta_gap[static_cast<size_t>(row)] +
                                     eta_prev[static_cast<size_t>(j - 1)];
              eval_nonpo_cutpoints_range(eta_loc, z_shifts.data() + static_cast<size_t>(zrow) * M,
                                         kb, ke, up.data(), low.data());
              for (int y = out_lo; y <= out_hi; ++y) {
                const double py = mostr::paths::detail::cell_probability(up.data(), low.data(), M, y);
                if (py < 0.0) { bad_ch[static_cast<size_t>(ch)] = 1; return; }
                a_cur[static_cast<size_t>(y - 1)] += wj * py;
              }
            }
          }
        } else {
          for (int j = pd.lo[static_cast<size_t>(u - 1)]; j <= pd.hi[static_cast<size_t>(u - 1)]; ++j) {
            const double aj = a_prev[static_cast<size_t>(j - 1)];
            if (pd.absorbing[static_cast<size_t>(j - 1)]) {
              if (j >= out_lo && j <= out_hi) a_cur[static_cast<size_t>(j - 1)] += aj;
              continue;
            }
            const int row = pd.step_rows_rm[static_cast<size_t>(u) * K + (j - 1)] - 1;
            const int zrow = pd.step_z_rows_rm[static_cast<size_t>(u) * K + (j - 1)] - 1;
            const double eta_loc = alpha_mid + eta_gap[static_cast<size_t>(row)] +
                                   eta_prev[static_cast<size_t>(j - 1)];
            eval_nonpo_cutpoints_range(eta_loc, z_shifts.data() + static_cast<size_t>(zrow) * M,
                                       kb, ke, up.data(), low.data());
            for (int y = out_lo; y <= out_hi; ++y) {
              const double py = mostr::paths::detail::cell_probability(up.data(), low.data(), M, y);
              if (py < 0.0) { bad_ch[static_cast<size_t>(ch)] = 1; return; }
              a_cur[static_cast<size_t>(y - 1)] += aj * py;
            }
          }
        }
        double total = 0.0;
        for (int y = out_lo; y <= out_hi; ++y) total += a_cur[static_cast<size_t>(y - 1)];
        if (!(total > 0.0) || !std::isfinite(total)) {
          bad_ch[static_cast<size_t>(ch)] = 1;
          return;
        }
        mostr::paths::detail::accumulate_probability(total, scale_prod, log_f);
        const double inv_tot = 1.0 / total;
        for (int y = out_lo; y <= out_hi; ++y) a_cur[static_cast<size_t>(y - 1)] *= inv_tot;
        a_prev.swap(a_cur);
      }
      log_f += std::log(scale_prod);
      if (!std::isfinite(log_f)) {
        bad_ch[static_cast<size_t>(ch)] = 1;
        return;
      }
      ll_loc += weight * log_f;
    }
    ll_ch[static_cast<size_t>(ch)] = ll_loc;
  };

  if (n_threads > 1 && n_chunks > 1) {
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(n_threads)
    for (int ch = 0; ch < n_chunks; ++ch) run_chunk(ch);
#else
    for (int ch = 0; ch < n_chunks; ++ch) run_chunk(ch);
#endif
  } else {
    for (int ch = 0; ch < n_chunks; ++ch) run_chunk(ch);
  }

  double ll = 0.0;
  for (int ch = 0; ch < n_chunks; ++ch) {
    if (bad_ch[static_cast<size_t>(ch)]) return false;
    ll += ll_ch[static_cast<size_t>(ch)];
  }
  ll_stretches_out = ll;
  return true;
}

// Add stretch log-likelihood, exact NLL gradient, and exact NLL Hessian into
// (ll_out, grad_nll, H_nll). Mirrors lower triangle of H_nll to upper triangle
// on exit when need_hess is true. Deterministic chunked OpenMP guarantees
// 0.0e+00 bit-exactness across 1T vs >1T.
bool eval_stretches_nll_grad_hess(
    const NonpoModel& mod,
    const double* theta,
    const std::vector<double>& A_rm,
    const int n_threads,
    const bool need_hess,
    double& ll_out,
    std::vector<double>& grad_nll,
    std::vector<double>& H_nll) {
  const auto& pd = mod.paths;
  if (!pd.has_paths || pd.m == 0) return true;

  const int K = mod.K;
  const int M = mod.M;
  const int G = mod.G;
  const int k0 = mod.k0;
  const int p_loc = mod.p_loc;
  const int q_tot = mod.q_tot;
  const int P = mod.P_tot;
  const int off_d = 1 + p_loc;
  const int off_g = 1 + p_loc + G;
  const double alpha_mid = theta[0];
  const double* beta = theta + 1;
  const double* delta = theta + off_d;

  // Sub-case A: s()-only (q_tot == 0 || p_npo == 0 || G == 0).
  // Exact Jacobian transformation of mostr::paths::evaluate() PO (score, Hessian)
  // plus diagonal delta_g curvature term.
  if (q_tot == 0 || mod.p_npo == 0 || G == 0) {
    std::vector<double> Delta(static_cast<size_t>(G), 0.0);
    std::vector<double> alpha(static_cast<size_t>(M), alpha_mid);
    for (int g = 0; g < G; ++g) {
      if (!std::isfinite(delta[g]) || std::fabs(delta[g]) > kUMaxGuard) return false;
      Delta[static_cast<size_t>(g)] = std::exp(delta[g]);
    }
    for (int m = k0 - 1; m >= 0; --m) {
      alpha[static_cast<size_t>(m)] = alpha[static_cast<size_t>(m + 1)] + Delta[static_cast<size_t>(m)];
    }
    for (int m = k0 + 1; m < M; ++m) {
      alpha[static_cast<size_t>(m)] = alpha[static_cast<size_t>(m - 1)] - Delta[static_cast<size_t>(m - 1)];
    }

    const int q_po = M + p_loc;
    mostr::paths::Problem prob = make_po_stretch_problem(mod);
    std::vector<double> score_po(static_cast<size_t>(q_po), 0.0);
    std::vector<double> hess_po(need_hess ? static_cast<size_t>(q_po) * q_po : 0, 0.0);
    mostr::paths::Output out;
    out.order = need_hess ? 2 : 1;
    out.total_score = score_po.data();
    out.hessian = need_hess ? hess_po.data() : nullptr;
    mostr::paths::evaluate(prob, alpha.data(), beta, out, n_threads);
    if (!std::isfinite(out.loglik)) return false;

    ll_out += out.loglik;

    // Gradient transformation: grad_nll = -d ell / d theta.
    double sum_ga = 0.0;
    for (int m = 0; m < M; ++m) sum_ga += score_po[static_cast<size_t>(m)];
    grad_nll[0] -= sum_ga;
    for (int j = 0; j < p_loc; ++j) {
      grad_nll[static_cast<size_t>(1 + j)] -= score_po[static_cast<size_t>(M + j)];
    }
    std::vector<double> d_ell_delta(static_cast<size_t>(G), 0.0);
    {
      double psum = 0.0;
      for (int g = 0; g < k0; ++g) {
        psum += score_po[static_cast<size_t>(g)];
        d_ell_delta[static_cast<size_t>(g)] = Delta[static_cast<size_t>(g)] * psum;
      }
      double ssum = 0.0;
      for (int g = G - 1; g >= k0; --g) {
        ssum += score_po[static_cast<size_t>(g + 1)];
        d_ell_delta[static_cast<size_t>(g)] = -Delta[static_cast<size_t>(g)] * ssum;
      }
      for (int g = 0; g < G; ++g) {
        grad_nll[static_cast<size_t>(off_d + g)] -= d_ell_delta[static_cast<size_t>(g)];
      }
    }

    if (need_hess) {
      // Build M x M Jacobian J_alpha[m, c] where c = 0 is alpha_mid and c = 1+g is delta_g.
      std::vector<double> J_a(static_cast<size_t>(M) * M, 0.0);
      std::vector<int> ad_idx(static_cast<size_t>(M));
      ad_idx[0] = 0;
      for (int g = 0; g < G; ++g) ad_idx[static_cast<size_t>(1 + g)] = off_d + g;
      for (int m = 0; m < M; ++m) {
        J_a[static_cast<size_t>(0) * M + m] = 1.0;
        if (m < k0) {
          for (int g = m; g < k0; ++g) J_a[static_cast<size_t>(1 + g) * M + m] = Delta[static_cast<size_t>(g)];
        } else if (m > k0) {
          for (int g = k0; g < m; ++g) J_a[static_cast<size_t>(1 + g) * M + m] = -Delta[static_cast<size_t>(g)];
        }
      }
      // tmp_aa = H_aa * J_a [M x M]
      std::vector<double> tmp_aa(static_cast<size_t>(M) * M, 0.0);
      for (int c = 0; c < M; ++c) {
        for (int m1 = 0; m1 < M; ++m1) {
          double s = 0.0;
          for (int m2 = 0; m2 < M; ++m2) {
            s += hess_po[static_cast<size_t>(m2) * q_po + m1] * J_a[static_cast<size_t>(c) * M + m2];
          }
          tmp_aa[static_cast<size_t>(c) * M + m1] = s;
        }
      }
      // H_nll[ad, ad] -= J_a^T * H_aa * J_a
      for (int c2 = 0; c2 < M; ++c2) {
        const int g2 = ad_idx[static_cast<size_t>(c2)];
        for (int c1 = 0; c1 < M; ++c1) {
          const int g1 = ad_idx[static_cast<size_t>(c1)];
          double s = 0.0;
          for (int m = 0; m < M; ++m) {
            s += J_a[static_cast<size_t>(c1) * M + m] * tmp_aa[static_cast<size_t>(c2) * M + m];
          }
          H_nll[static_cast<size_t>(g2) * P + g1] -= s;
        }
      }
      // Diagonal delta_g curvature: H_nll[delta_g, delta_g] -= d ell / d delta_g.
      for (int g = 0; g < G; ++g) {
        const int gi = off_d + g;
        H_nll[static_cast<size_t>(gi) * P + gi] -= d_ell_delta[static_cast<size_t>(g)];
      }
      // H_nll[ad, beta] and H_nll[beta, ad] -= J_a^T * H_ab
      for (int l = 0; l < p_loc; ++l) {
        const int gl = 1 + l;
        for (int c = 0; c < M; ++c) {
          const int gc = ad_idx[static_cast<size_t>(c)];
          double s = 0.0;
          for (int m = 0; m < M; ++m) {
            s += J_a[static_cast<size_t>(c) * M + m] * hess_po[static_cast<size_t>(M + l) * q_po + m];
          }
          H_nll[static_cast<size_t>(gl) * P + gc] -= s;
          H_nll[static_cast<size_t>(gc) * P + gl] -= s;
        }
      }
      // H_nll[beta, beta] -= H_bb
      for (int l2 = 0; l2 < p_loc; ++l2) {
        for (int l1 = 0; l1 < p_loc; ++l1) {
          H_nll[static_cast<size_t>(1 + l2) * P + (1 + l1)] -=
              hess_po[static_cast<size_t>(M + l2) * q_po + (M + l1)];
        }
      }
    }
    return true;
  }

  // Sub-case B: General non_po (q_tot > 0 && p_npo > 0 && G > 0).
  const int n_z = pd.n_z_gap;
  std::vector<double> z_Delta(static_cast<size_t>(n_z) * G, 0.0);
  std::vector<double> z_shifts(static_cast<size_t>(n_z) * M, 0.0);
  for (int rz = 0; rz < n_z; ++rz) {
    const double* zr = pd.z_gap_rm.data() + static_cast<size_t>(rz) * q_tot;
    double* Dz = z_Delta.data() + static_cast<size_t>(rz) * G;
    for (int g = 0; g < G; ++g) {
      double ug = delta[g];
      for (int q = 0; q < q_tot; ++q) ug += zr[q] * A_rm[static_cast<size_t>(q) * G + g];
      if (!std::isfinite(ug) || std::fabs(ug) > kUMaxGuard) return false;
      Dz[g] = std::exp(ug);
    }
    double* sh = z_shifts.data() + static_cast<size_t>(rz) * M;
    sh[k0] = 0.0;
    for (int m = k0 - 1; m >= 0; --m) sh[m] = sh[m + 1] + Dz[m];
    for (int m = k0 + 1; m < M; ++m) sh[m] = sh[m - 1] - Dz[m - 1];
  }

  // Precompute c_z[rz, m, b_idx] = sum_g sigma_{m, g} * Delta_z[rz, g] * B_t[g, b]
  // when Hessian is requested so g_eta[m] takes O(P) with zero inner G loop.
  std::vector<int> term_b_off(static_cast<size_t>(mod.n_terms), 0);
  int n_b_tot = 0;
  for (int tm = 0; tm < mod.n_terms; ++tm) {
    term_b_off[static_cast<size_t>(tm)] = n_b_tot;
    n_b_tot += mod.term_ks[static_cast<size_t>(tm)];
  }
  std::vector<double> c_z;
  if (need_hess && n_b_tot > 0) {
    c_z.assign(static_cast<size_t>(n_z) * M * n_b_tot, 0.0);
    for (int rz = 0; rz < n_z; ++rz) {
      const double* Dz = z_Delta.data() + static_cast<size_t>(rz) * G;
      for (int m = 0; m < M; ++m) {
        if (m == k0) continue;
        double* cz_m = c_z.data() + (static_cast<size_t>(rz) * M + m) * n_b_tot;
        const int g_lo = (m < k0) ? m : k0;
        const int g_hi = (m < k0) ? k0 : m;
        const double sgn = (m < k0) ? 1.0 : -1.0;
        for (int tm = 0; tm < mod.n_terms; ++tm) {
          const int ks = mod.term_ks[static_cast<size_t>(tm)];
          const int boff = term_b_off[static_cast<size_t>(tm)];
          const double* Bt = mod.term_B_rm[static_cast<size_t>(tm)].data();
          for (int b = 0; b < ks; ++b) {
            double acc = 0.0;
            for (int g = g_lo; g < g_hi; ++g) {
              acc += Dz[g] * Bt[static_cast<size_t>(g) * ks + b];
            }
            cz_m[boff + b] = sgn * acc;
          }
        }
      }
    }
  }

  std::vector<double> eta_gap(static_cast<size_t>(pd.n_gap), 0.0);
  for (int r = 0; r < pd.n_gap; ++r) {
    eta_gap[static_cast<size_t>(r)] =
        mostr::paths::detail::dot(pd.x_gap_rm.data() + static_cast<size_t>(r) * p_loc, beta, p_loc);
  }
  std::vector<double> eta_prev(static_cast<size_t>(K), 0.0);
  if (pd.has_prev) {
    for (int j = 0; j < K; ++j) {
      eta_prev[static_cast<size_t>(j)] =
          mostr::paths::detail::dot(pd.x_prev_rm.data() + static_cast<size_t>(j) * p_loc, beta, p_loc);
    }
  }

  const int m_tot = pd.m;
  const int n_chunks = (m_tot >= 256) ? 16 : ((m_tot >= 64) ? 4 : 1);
  const int q2_sz = q_tot * q_tot;

  std::vector<double> ll_ch(static_cast<size_t>(n_chunks), 0.0);
  std::vector<unsigned char> bad_ch(static_cast<size_t>(n_chunks), 0);
  std::vector<std::vector<double>> grad_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<double>> H_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<double>> d_sum_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<double>> d_z_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<double>> d_Q_ch(static_cast<size_t>(n_chunks));

  for (int ch = 0; ch < n_chunks; ++ch) {
    grad_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(P), 0.0);
    if (need_hess) {
      H_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(P) * P, 0.0);
      d_sum_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(G), 0.0);
      d_z_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(G) * q_tot, 0.0);
      d_Q_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(G) * q2_sz, 0.0);
    }
  }

  auto run_chunk = [&](const int ch) {
    const int s0 = static_cast<int>((static_cast<long long>(ch) * m_tot) / n_chunks);
    const int s1 = static_cast<int>((static_cast<long long>(ch + 1) * m_tot) / n_chunks);
    if (s0 >= s1) return;

    int longest = 1;
    for (int s = s0; s < s1; ++s) longest = std::max(longest, pd.n_steps[static_cast<size_t>(s)]);

    const size_t pairs = static_cast<size_t>(longest + 1) * K;
    std::vector<int> row_tab(pairs, -1);
    std::vector<int> zrow_tab(pairs, -1);
    std::vector<double> prob_tab(pairs * K);
    std::vector<double> s_tab(pairs * M);
    std::vector<double> u_tab(need_hess ? pairs * M : 0);
    std::vector<double> fwd(static_cast<size_t>(longest + 1) * K, 0.0);
    std::vector<double> bwd(static_cast<size_t>(longest + 1) * K, 0.0);
    std::vector<double> scale(static_cast<size_t>(longest + 1), 1.0);
    std::vector<double> up(static_cast<size_t>(M));
    std::vector<double> low(static_cast<size_t>(M));
    std::vector<double> diff(static_cast<size_t>(M));
    std::vector<double> v(static_cast<size_t>(M));
    std::vector<double> wg(static_cast<size_t>(G));
    std::vector<double> x_full(static_cast<size_t>(p_loc));
    std::vector<double> score_s(static_cast<size_t>(P));
    std::vector<double> guZ_s(static_cast<size_t>(G) * q_tot);
    std::vector<double> g_eta(need_hess ? static_cast<size_t>(M) * P : 0);
    std::vector<double> dM_b(need_hess ? static_cast<size_t>(P) : 0);
    std::vector<double> da_in(need_hess ? static_cast<size_t>(K) * P : 0);
    std::vector<double> da_out(da_in.size());

    double* gloc_ch = grad_ch[static_cast<size_t>(ch)].data();
    double* Hloc = need_hess ? H_ch[static_cast<size_t>(ch)].data() : nullptr;
    double* dsum = need_hess ? d_sum_ch[static_cast<size_t>(ch)].data() : nullptr;
    double* dz = need_hess ? d_z_ch[static_cast<size_t>(ch)].data() : nullptr;
    double* dQ = need_hess ? d_Q_ch[static_cast<size_t>(ch)].data() : nullptr;
    double ll_loc = 0.0;

    for (int s = s0; s < s1; ++s) {
      const double weight = pd.stretch_weight[static_cast<size_t>(s)];
      if (weight == 0.0) continue;
      const int first = pd.first_step[static_cast<size_t>(s)] - 1;
      const int steps = pd.n_steps[static_cast<size_t>(s)];
      const int sw_idx = pd.n_start_weights > 0 ? pd.start_weight_index[static_cast<size_t>(s)] : 0;
      const double* sw = sw_idx > 0
          ? pd.start_weights_rm.data() + static_cast<size_t>(sw_idx - 1) * K
          : nullptr;
      const int fprev = (sw == nullptr && pd.has_prev) ? pd.first_prev[static_cast<size_t>(s)] : 1;

      auto pair = [&](int t, int j) {
        return static_cast<size_t>(t) * K + (j - 1);
      };
      auto in_range = [&](int t, int& in_lo, int& in_hi) {
        const int u = first + t - 1;
        if (t == 1) {
          in_lo = sw != nullptr ? 1 : fprev;
          in_hi = sw != nullptr ? K : fprev;
        } else {
          in_lo = pd.lo[static_cast<size_t>(u - 1)];
          in_hi = pd.hi[static_cast<size_t>(u - 1)];
        }
      };

      // Precompute cell probs, s_k, and (if need_hess) u_logis_k.
      for (int t = 1; t <= steps; ++t) {
        const int u = first + t - 1;
        int in_lo, in_hi;
        in_range(t, in_lo, in_hi);
        const int out_lo = pd.lo[static_cast<size_t>(u)];
        const int out_hi = pd.hi[static_cast<size_t>(u)];
        const int kb = std::max(1, out_lo - 1) - 1;
        const int ke = std::min(M, out_hi);
        for (int j = in_lo; j <= in_hi; ++j) {
          if (t == 1 && sw != nullptr && !(sw[j - 1] > 0.0)) continue;
          if (t > 1 && pd.absorbing[static_cast<size_t>(j - 1)]) continue;
          const int row = (t == 1 && sw == nullptr)
              ? pd.first_row[static_cast<size_t>(s)] - 1
              : pd.step_rows_rm[static_cast<size_t>(u) * K + (j - 1)] - 1;
          const int zrow = (t == 1 && sw == nullptr)
              ? pd.first_z_row[static_cast<size_t>(s)] - 1
              : pd.step_z_rows_rm[static_cast<size_t>(u) * K + (j - 1)] - 1;
          const size_t at = pair(t, j);
          row_tab[at] = row;
          zrow_tab[at] = zrow;
          const double eta_loc = alpha_mid + eta_gap[static_cast<size_t>(row)] +
                                 eta_prev[static_cast<size_t>(j - 1)];
          eval_nonpo_cutpoints_range(eta_loc, z_shifts.data() + static_cast<size_t>(zrow) * M,
                                     kb, ke, up.data(), low.data());
          double* prob = prob_tab.data() + at * K;
          for (int y = out_lo; y <= out_hi; ++y) {
            prob[y - 1] = mostr::paths::detail::cell_probability(up.data(), low.data(), M, y);
          }
          double* s_row = s_tab.data() + at * M;
          for (int m = kb; m < ke; ++m) s_row[m] = up[static_cast<size_t>(m)] * low[static_cast<size_t>(m)];
          if (need_hess) {
            double* u_row = u_tab.data() + at * M;
            for (int m = kb; m < ke; ++m) {
              u_row[m] = s_row[m] * (low[static_cast<size_t>(m)] - up[static_cast<size_t>(m)]);
            }
          }
        }
      }

      // Pass 1: forward recursion.
      double log_f = 0.0;
      double scale_prod = 1.0;
      for (int t = 1; t <= steps; ++t) {
        const int u = first + t - 1;
        const int out_lo = pd.lo[static_cast<size_t>(u)];
        const int out_hi = pd.hi[static_cast<size_t>(u)];
        double* a_t = fwd.data() + static_cast<size_t>(t) * K;
        std::fill(a_t + (out_lo - 1), a_t + out_hi, 0.0);
        if (t == 1) {
          if (sw == nullptr) {
            const double* prob = prob_tab.data() + pair(1, fprev) * K;
            for (int y = out_lo; y <= out_hi; ++y) {
              if (prob[y - 1] < 0.0) { bad_ch[static_cast<size_t>(ch)] = 1; return; }
              a_t[y - 1] = prob[y - 1];
            }
          } else {
            for (int j = 1; j <= K; ++j) {
              const double wj = sw[j - 1];
              if (!(wj > 0.0)) continue;
              const double* prob = prob_tab.data() + pair(1, j) * K;
              for (int y = out_lo; y <= out_hi; ++y) {
                if (prob[y - 1] < 0.0) { bad_ch[static_cast<size_t>(ch)] = 1; return; }
                a_t[y - 1] += wj * prob[y - 1];
              }
            }
          }
        } else {
          const double* a_prev = fwd.data() + static_cast<size_t>(t - 1) * K;
          for (int j = pd.lo[static_cast<size_t>(u - 1)]; j <= pd.hi[static_cast<size_t>(u - 1)]; ++j) {
            const double aj = a_prev[j - 1];
            if (pd.absorbing[static_cast<size_t>(j - 1)]) {
              if (j >= out_lo && j <= out_hi) a_t[j - 1] += aj;
              continue;
            }
            const double* prob = prob_tab.data() + pair(t, j) * K;
            for (int y = out_lo; y <= out_hi; ++y) {
              if (prob[y - 1] < 0.0) { bad_ch[static_cast<size_t>(ch)] = 1; return; }
              a_t[y - 1] += aj * prob[y - 1];
            }
          }
        }
        double total = 0.0;
        for (int y = out_lo; y <= out_hi; ++y) total += a_t[y - 1];
        if (!(total > 0.0) || !std::isfinite(total)) {
          bad_ch[static_cast<size_t>(ch)] = 1;
          return;
        }
        scale[static_cast<size_t>(t)] = total;
        mostr::paths::detail::accumulate_probability(total, scale_prod, log_f);
        const double inv_tot = 1.0 / total;
        for (int y = out_lo; y <= out_hi; ++y) a_t[y - 1] *= inv_tot;
      }
      log_f += std::log(scale_prod);
      if (!std::isfinite(log_f)) { bad_ch[static_cast<size_t>(ch)] = 1; return; }
      ll_loc += weight * log_f;

      // Pass 2: backward recursion.
      {
        const int u_last = first + steps - 1;
        double* b_last = bwd.data() + static_cast<size_t>(steps) * K;
        std::fill(b_last, b_last + K, 0.0);
        for (int y = pd.lo[static_cast<size_t>(u_last)]; y <= pd.hi[static_cast<size_t>(u_last)]; ++y) {
          b_last[y - 1] = 1.0;
        }
        for (int t = steps; t >= 2; --t) {
          const int u = first + t - 1;
          const double* b_t = bwd.data() + static_cast<size_t>(t) * K;
          double* b_prev = bwd.data() + static_cast<size_t>(t - 1) * K;
          std::fill(b_prev, b_prev + K, 0.0);
          const int out_lo = pd.lo[static_cast<size_t>(u)];
          const int out_hi = pd.hi[static_cast<size_t>(u)];
          const double inv_s = 1.0 / scale[static_cast<size_t>(t)];
          for (int j = pd.lo[static_cast<size_t>(u - 1)]; j <= pd.hi[static_cast<size_t>(u - 1)]; ++j) {
            double val = 0.0;
            if (pd.absorbing[static_cast<size_t>(j - 1)]) {
              if (j >= out_lo && j <= out_hi) val = b_t[j - 1];
            } else {
              const double* prob = prob_tab.data() + pair(t, j) * K;
              for (int y = out_lo; y <= out_hi; ++y) val += prob[y - 1] * b_t[y - 1];
            }
            b_prev[j - 1] = val * inv_s;
          }
        }
      }

      // Pass 3: exact score and (if need_hess) exact Hessian.
      std::fill(score_s.begin(), score_s.end(), 0.0);
      std::fill(guZ_s.begin(), guZ_s.end(), 0.0);
      for (int t = 1; t <= steps; ++t) {
        const int u = first + t - 1;
        const int out_lo = pd.lo[static_cast<size_t>(u)];
        const int out_hi = pd.hi[static_cast<size_t>(u)];
        const double* b_t = bwd.data() + static_cast<size_t>(t) * K;
        const double inv_scale = 1.0 / scale[static_cast<size_t>(t)];
        const int kb = std::max(1, out_lo - 1) - 1;
        const int ke = std::min(M, out_hi);
        for (int m = kb; m < ke; ++m) {
          const int k1 = m + 1;
          const double b_k = (k1 >= out_lo && k1 <= out_hi) ? b_t[k1 - 1] : 0.0;
          const double b_k1 = (k1 + 1 >= out_lo && k1 + 1 <= out_hi) ? b_t[k1] : 0.0;
          diff[static_cast<size_t>(m)] = b_k1 - b_k;
        }
        const bool propagate = need_hess && (t < steps);
        if (propagate) {
          std::fill(da_out.begin() + static_cast<size_t>(out_lo - 1) * P,
                    da_out.begin() + static_cast<size_t>(out_hi) * P, 0.0);
        }
        int in_lo, in_hi;
        in_range(t, in_lo, in_hi);
        const double* a_prev = fwd.data() + static_cast<size_t>(t - 1) * K;
        for (int j = in_lo; j <= in_hi; ++j) {
          if (t == 1 && sw != nullptr && !(sw[j - 1] > 0.0)) continue;
          const double aj = (t == 1) ? (sw != nullptr ? sw[j - 1] : 1.0) : a_prev[j - 1];
          const double* da_j = (need_hess && t > 1)
              ? (da_in.data() + static_cast<size_t>(j - 1) * P)
              : nullptr;
          if (t > 1 && pd.absorbing[static_cast<size_t>(j - 1)]) {
            if (propagate && j >= out_lo && j <= out_hi) {
              double* da_y = da_out.data() + static_cast<size_t>(j - 1) * P;
              for (int b = 0; b < P; ++b) da_y[b] += da_j[b] * inv_scale;
            }
            continue;
          }

          const size_t at = pair(t, j);
          const int row = row_tab[at];
          const int zrow = zrow_tab[at];
          const double* x = pd.x_gap_rm.data() + static_cast<size_t>(row) * p_loc;
          if (pd.has_prev) {
            const double* xp = pd.x_prev_rm.data() + static_cast<size_t>(j - 1) * p_loc;
            for (int l = 0; l < p_loc; ++l) x_full[static_cast<size_t>(l)] = x[l] + xp[l];
            x = x_full.data();
          }
          const double* z_row = pd.z_gap_rm.data() + static_cast<size_t>(zrow) * q_tot;
          const double* Dz = z_Delta.data() + static_cast<size_t>(zrow) * G;
          const double* s_row = s_tab.data() + at * M;
          const double coef = aj * inv_scale;

          double m_sum = 0.0;
          for (int m = kb; m < ke; ++m) {
            const double vm = s_row[m] * diff[static_cast<size_t>(m)];
            v[static_cast<size_t>(m)] = vm;
            m_sum += vm;
          }
          // O(M) prefix / negative-suffix computation of w_g = Delta_g * sum_m sigma_{m,g} v_m.
          {
            double psum = 0.0;
            for (int g = 0; g < k0; ++g) {
              if (g >= kb && g < ke) psum += v[static_cast<size_t>(g)];
              wg[static_cast<size_t>(g)] = Dz[g] * psum;
            }
            double ssum = 0.0;
            for (int g = G - 1; g >= k0; --g) {
              const int m = g + 1;
              if (m >= kb && m < ke) ssum += v[static_cast<size_t>(m)];
              wg[static_cast<size_t>(g)] = -Dz[g] * ssum;
            }
          }

          // Accumulate log-likelihood score for stretch s.
          const double c_msum = coef * m_sum;
          score_s[0] += c_msum;
          for (int l = 0; l < p_loc; ++l) score_s[static_cast<size_t>(1 + l)] += c_msum * x[l];
          for (int g = 0; g < G; ++g) {
            const double c_wg = coef * wg[static_cast<size_t>(g)];
            score_s[static_cast<size_t>(off_d + g)] += c_wg;
            double* guz_g = guZ_s.data() + static_cast<size_t>(g) * q_tot;
            for (int q = 0; q < q_tot; ++q) guz_g[q] += c_wg * z_row[q];
          }

          if (!need_hess) continue;

          // Build exact gradient vectors g_eta[m] = d eta_m / d theta for m in [kb, ke).
          for (int m = kb; m < ke; ++m) {
            double* gm = g_eta.data() + static_cast<size_t>(m) * P;
            gm[0] = 1.0;
            for (int l = 0; l < p_loc; ++l) gm[1 + l] = x[l];
            std::fill(gm + off_d, gm + off_g, 0.0);
            if (m < k0) {
              for (int g = m; g < k0; ++g) gm[off_d + g] = Dz[g];
            } else if (m > k0) {
              for (int g = k0; g < m; ++g) gm[off_d + g] = -Dz[g];
            }
            if (m == k0) {
              std::fill(gm + off_g, gm + P, 0.0);
            } else {
              const double* cz_m = c_z.data() + (static_cast<size_t>(zrow) * M + m) * n_b_tot;
              for (int tm = 0; tm < mod.n_terms; ++tm) {
                const int zs = mod.term_z_start[static_cast<size_t>(tm)];
                const int qt = mod.term_z_len[static_cast<size_t>(tm)];
                const int ks = mod.term_ks[static_cast<size_t>(tm)];
                const int gbase = off_g + mod.term_gamma_start[static_cast<size_t>(tm)];
                const int boff = term_b_off[static_cast<size_t>(tm)];
                for (int b = 0; b < ks; ++b) {
                  const double cb = cz_m[boff + b];
                  const int col0 = gbase + b * qt;
                  for (int r = 0; r < qt; ++r) gm[col0 + r] = z_row[zs + r] * cb;
                }
              }
            }
          }

          // Hessian Term 1: logistic curvature -sum_m (weight * coef * diff[m] * u_logis[m]) g_eta[m] g_eta[m]^T.
          const double* u_row = u_tab.data() + at * M;
          for (int m = kb; m < ke; ++m) {
            const double hm = weight * coef * diff[static_cast<size_t>(m)] * u_row[m];
            if (hm == 0.0) continue;
            const double* gm = g_eta.data() + static_cast<size_t>(m) * P;
            for (int c = 0; c < P; ++c) {
              const double gc = -hm * gm[c];
              if (gc == 0.0) continue;
              double* Hcol = Hloc + static_cast<size_t>(c) * P;
              for (int r = c; r < P; ++r) Hcol[r] += gc * gm[r];
            }
          }

          // Hessian Term 2: exponential gap curvature -sum_g (weight * coef * w_g) (grad u_g)(grad u_g)^T.
          for (int g = 0; g < G; ++g) {
            const double d_ig = -weight * coef * wg[static_cast<size_t>(g)];
            if (d_ig == 0.0) continue;
            dsum[g] += d_ig;
            double* dz_g = dz + static_cast<size_t>(g) * q_tot;
            double* dQ_g = dQ + static_cast<size_t>(g) * q2_sz;
            for (int q1 = 0; q1 < q_tot; ++q1) {
              const double wz1 = d_ig * z_row[q1];
              dz_g[q1] += wz1;
              double* row_q1 = dQ_g + static_cast<size_t>(q1) * q_tot;
              for (int q2 = q1; q2 < q_tot; ++q2) row_q1[q2] += wz1 * z_row[q2];
            }
          }

          // Hessian Term 3: forward-backward cross term -(weight / scale_t) * (da_j dM_b^T + dM_b da_j^T).
          if (t > 1) {
            dM_b[0] = m_sum;
            for (int l = 0; l < p_loc; ++l) dM_b[static_cast<size_t>(1 + l)] = m_sum * x[l];
            for (int g = 0; g < G; ++g) dM_b[static_cast<size_t>(off_d + g)] = wg[static_cast<size_t>(g)];
            for (int tm = 0; tm < mod.n_terms; ++tm) {
              const int zs = mod.term_z_start[static_cast<size_t>(tm)];
              const int qt = mod.term_z_len[static_cast<size_t>(tm)];
              const int ks = mod.term_ks[static_cast<size_t>(tm)];
              const int gbase = off_g + mod.term_gamma_start[static_cast<size_t>(tm)];
              const double* Bt = mod.term_B_rm[static_cast<size_t>(tm)].data();
              for (int b = 0; b < ks; ++b) {
                double cb = 0.0;
                for (int g = 0; g < G; ++g) {
                  cb += wg[static_cast<size_t>(g)] * Bt[static_cast<size_t>(g) * ks + b];
                }
                const int col0 = gbase + b * qt;
                for (int r = 0; r < qt; ++r) dM_b[static_cast<size_t>(col0 + r)] = z_row[zs + r] * cb;
              }
            }
            const double sc_x = -weight * inv_scale;
            for (int c = 0; c < P; ++c) {
              const double dc = sc_x * da_j[c];
              const double mc = sc_x * dM_b[static_cast<size_t>(c)];
              double* Hcol = Hloc + static_cast<size_t>(c) * P;
              for (int r = c; r < P; ++r) {
                Hcol[r] += dc * dM_b[static_cast<size_t>(r)] + mc * da_j[r];
              }
            }
          }

          // Forward propagation of Da_t(y) for next step.
          if (propagate) {
            const double* prob = prob_tab.data() + at * K;
            for (int y = out_lo; y <= out_hi; ++y) {
              double* da_y = da_out.data() + static_cast<size_t>(y - 1) * P;
              if (da_j != nullptr) {
                const double wp = prob[y - 1] * inv_scale;
                for (int b = 0; b < P; ++b) da_y[b] += da_j[b] * wp;
              }
              if (y - 1 >= 1) {
                const double cs_lo = coef * s_row[y - 2];
                const double* gm_lo = g_eta.data() + static_cast<size_t>(y - 2) * P;
                for (int b = 0; b < P; ++b) da_y[b] += cs_lo * gm_lo[b];
              }
              if (y <= M) {
                const double cs_hi = coef * s_row[y - 1];
                const double* gm_hi = g_eta.data() + static_cast<size_t>(y - 1) * P;
                for (int b = 0; b < P; ++b) da_y[b] -= cs_hi * gm_hi[b];
              }
            }
          }
        }
        if (propagate) std::swap(da_in, da_out);
      }

      // Project guZ_s into score_s[off_g..].
      for (int tm = 0; tm < mod.n_terms; ++tm) {
        const int zs = mod.term_z_start[static_cast<size_t>(tm)];
        const int qt = mod.term_z_len[static_cast<size_t>(tm)];
        const int ks = mod.term_ks[static_cast<size_t>(tm)];
        const int gbase = off_g + mod.term_gamma_start[static_cast<size_t>(tm)];
        const double* Bt = mod.term_B_rm[static_cast<size_t>(tm)].data();
        for (int b = 0; b < ks; ++b) {
          for (int r = 0; r < qt; ++r) {
            double acc = 0.0;
            for (int g = 0; g < G; ++g) {
              acc += guZ_s[static_cast<size_t>(g) * q_tot + zs + r] *
                     Bt[static_cast<size_t>(g) * ks + b];
            }
            score_s[static_cast<size_t>(gbase + b * qt + r)] = acc;
          }
        }
      }

      // Subtract weight * score_s from NLL gradient (grad_nll = -score_ll).
      for (int b = 0; b < P; ++b) {
        gloc_ch[b] -= weight * score_s[static_cast<size_t>(b)];
      }
      // Hessian Term 4: +weight * score_s * score_s^T (for NLL = -log f).
      if (need_hess) {
        for (int c = 0; c < P; ++c) {
          const double sc = weight * score_s[static_cast<size_t>(c)];
          if (sc == 0.0) continue;
          double* Hcol = Hloc + static_cast<size_t>(c) * P;
          for (int r = c; r < P; ++r) Hcol[r] += sc * score_s[static_cast<size_t>(r)];
        }
      }
    }
    ll_ch[static_cast<size_t>(ch)] = ll_loc;
  };

  if (n_threads > 1 && n_chunks > 1) {
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(n_threads)
    for (int ch = 0; ch < n_chunks; ++ch) run_chunk(ch);
#else
    for (int ch = 0; ch < n_chunks; ++ch) run_chunk(ch);
#endif
  } else {
    for (int ch = 0; ch < n_chunks; ++ch) run_chunk(ch);
  }

  for (int ch = 0; ch < n_chunks; ++ch) {
    if (bad_ch[static_cast<size_t>(ch)]) return false;
  }

  // Deterministic sequential reduction over ch = 0..n_chunks-1.
  std::vector<double> dsum_tot(need_hess ? static_cast<size_t>(G) : 0, 0.0);
  std::vector<double> dz_tot(need_hess ? static_cast<size_t>(G) * q_tot : 0, 0.0);
  std::vector<double> dQ_tot(need_hess ? static_cast<size_t>(G) * q2_sz : 0, 0.0);

  for (int ch = 0; ch < n_chunks; ++ch) {
    ll_out += ll_ch[static_cast<size_t>(ch)];
    const auto& gc = grad_ch[static_cast<size_t>(ch)];
    for (int b = 0; b < P; ++b) grad_nll[static_cast<size_t>(b)] += gc[static_cast<size_t>(b)];
    if (need_hess) {
      const auto& Hc = H_ch[static_cast<size_t>(ch)];
      for (int c = 0; c < P; ++c) {
        for (int r = c; r < P; ++r) {
          H_nll[static_cast<size_t>(c) * P + r] += Hc[static_cast<size_t>(c) * P + r];
        }
      }
      for (int g = 0; g < G; ++g) dsum_tot[static_cast<size_t>(g)] += d_sum_ch[static_cast<size_t>(ch)][static_cast<size_t>(g)];
      for (size_t idx = 0; idx < dz_tot.size(); ++idx) dz_tot[idx] += d_z_ch[static_cast<size_t>(ch)][idx];
      for (size_t idx = 0; idx < dQ_tot.size(); ++idx) dQ_tot[idx] += d_Q_ch[static_cast<size_t>(ch)][idx];
    }
  }

  if (need_hess) {
    for (int g = 0; g < G; ++g) {
      double* dQ_g = dQ_tot.data() + static_cast<size_t>(g) * q2_sz;
      for (int q1 = 0; q1 < q_tot; ++q1) {
        for (int q2 = q1 + 1; q2 < q_tot; ++q2) {
          dQ_g[static_cast<size_t>(q2) * q_tot + q1] = dQ_g[static_cast<size_t>(q1) * q_tot + q2];
        }
      }
    }
    for (int g = 0; g < G; ++g) {
      H_nll[static_cast<size_t>(off_d + g) * P + (off_d + g)] += dsum_tot[static_cast<size_t>(g)];
    }
    for (int t = 0; t < mod.n_terms; ++t) {
      const int zs = mod.term_z_start[static_cast<size_t>(t)];
      const int qt = mod.term_z_len[static_cast<size_t>(t)];
      const int ks = mod.term_ks[static_cast<size_t>(t)];
      const int gbase = off_g + mod.term_gamma_start[static_cast<size_t>(t)];
      const double* Bt = mod.term_B_rm[static_cast<size_t>(t)].data();
      for (int g = 0; g < G; ++g) {
        const int col = off_d + g;
        const double* dz_g = dz_tot.data() + static_cast<size_t>(g) * q_tot;
        for (int b = 0; b < ks; ++b) {
          const double Bgb = Bt[static_cast<size_t>(g) * ks + b];
          if (Bgb == 0.0) continue;
          for (int r = 0; r < qt; ++r) {
            const int row = gbase + b * qt + r;
            H_nll[static_cast<size_t>(col) * P + row] += Bgb * dz_g[zs + r];
          }
        }
      }
    }
    for (int t1 = 0; t1 < mod.n_terms; ++t1) {
      const int zs1 = mod.term_z_start[static_cast<size_t>(t1)];
      const int q1t = mod.term_z_len[static_cast<size_t>(t1)];
      const int ks1 = mod.term_ks[static_cast<size_t>(t1)];
      const int gb1 = off_g + mod.term_gamma_start[static_cast<size_t>(t1)];
      const double* B1 = mod.term_B_rm[static_cast<size_t>(t1)].data();
      for (int t2 = 0; t2 <= t1; ++t2) {
        const int zs2 = mod.term_z_start[static_cast<size_t>(t2)];
        const int q2t = mod.term_z_len[static_cast<size_t>(t2)];
        const int ks2 = mod.term_ks[static_cast<size_t>(t2)];
        const int gb2 = off_g + mod.term_gamma_start[static_cast<size_t>(t2)];
        const double* B2 = mod.term_B_rm[static_cast<size_t>(t2)].data();
        for (int b1 = 0; b1 < ks1; ++b1) {
          const int b2_max = (t1 == t2) ? b1 : (ks2 - 1);
          for (int b2 = 0; b2 <= b2_max; ++b2) {
            for (int r1 = 0; r1 < q1t; ++r1) {
              const int row = gb1 + b1 * q1t + r1;
              const int r2_max = (t1 == t2 && b1 == b2) ? r1 : (q2t - 1);
              for (int r2 = 0; r2 <= r2_max; ++r2) {
                const int col = gb2 + b2 * q2t + r2;
                double s = 0.0;
                for (int g = 0; g < G; ++g) {
                  const double bb = B1[static_cast<size_t>(g) * ks1 + b1] *
                                    B2[static_cast<size_t>(g) * ks2 + b2];
                  if (bb != 0.0) {
                    s += bb * dQ_tot[static_cast<size_t>(g) * q2_sz +
                                     static_cast<size_t>(zs1 + r1) * q_tot +
                                     (zs2 + r2)];
                  }
                }
                H_nll[static_cast<size_t>(col) * P + row] += s;
              }
            }
          }
        }
      }
    }
    for (int j = 0; j < P; ++j) {
      for (int i = j + 1; i < P; ++i) {
        H_nll[static_cast<size_t>(i) * P + j] = H_nll[static_cast<size_t>(j) * P + i];
      }
    }
  }
  return true;
}

// Fast negative log-likelihood-only evaluation for Armijo line search.
// Uses fixed chunk partitioning (independent of n_threads) for 0.0e+00
// bit-exactness across n_threads = 1 vs n_threads > 1.
double eval_nll_only(
    const NonpoModel& mod,
    const double* w,
    const double* theta,
    const std::vector<double>& sp,
    const int n_threads,
    double& ll_out) {
  const int n = mod.n;
  const int p_loc = mod.p_loc;
  const int q_tot = mod.q_tot;
  const int M = mod.M;
  const int G = mod.G;
  const int k0 = mod.k0;

  const double alpha_mid = theta[0];
  const double* beta = theta + 1;
  const double* delta = theta + 1 + p_loc;

  std::vector<double> A_rm;
  build_A_matrix(mod, theta, A_rm);

  double ll = 0.0;
  if (n > 0) {
  const int n_chunks = (n >= 2048) ? 8 : ((n >= 512) ? 4 : 1);
  std::vector<double> ll_chunks(static_cast<size_t>(n_chunks), 0.0);
  std::vector<unsigned char> bad_chunks(static_cast<size_t>(n_chunks), 0);

  auto run_chunk = [&](const int ch) {
    const int r0 = static_cast<int>((static_cast<long long>(ch) * n) / n_chunks);
    const int r1 = static_cast<int>((static_cast<long long>(ch + 1) * n) / n_chunks);
    std::vector<double> u_buf(static_cast<size_t>(std::max(G, 1)));
    std::vector<double> d_buf(static_cast<size_t>(std::max(G, 1)));
    double ll_loc = 0.0;
    for (int i = r0; i < r1; ++i) {
      const double wi = (w != nullptr) ? w[i] : 1.0;
      if (wi == 0.0) continue;

      double eta0 = alpha_mid;
      if (p_loc > 0) {
        const double* xi = mod.X_loc_rm.data() + static_cast<size_t>(i) * p_loc;
        for (int j = 0; j < p_loc; ++j) eta0 += xi[j] * beta[j];
      }
      const int yi = mod.y[static_cast<size_t>(i)];

      int g_lo = 0, g_hi = 0;
      if (G > 0) {
        if (yi == 0) {
          g_lo = 0; g_hi = k0;
        } else if (yi == M) {
          g_lo = k0; g_hi = G;
        } else if (yi <= k0) {
          g_lo = yi - 1; g_hi = k0;
        } else {
          g_lo = k0; g_hi = yi;
        }
        const double* zi = (q_tot > 0)
            ? (mod.Z_npo_rm.data() + static_cast<size_t>(i) * q_tot)
            : nullptr;
        for (int g = g_lo; g < g_hi; ++g) {
          double ug = delta[g];
          for (int q = 0; q < q_tot; ++q) {
            ug += zi[q] * A_rm[static_cast<size_t>(q) * G + g];
          }
          if (!std::isfinite(ug) || std::fabs(ug) > kUMaxGuard) {
            bad_chunks[static_cast<size_t>(ch)] = 1;
            return;
          }
          u_buf[static_cast<size_t>(g)] = ug;
          d_buf[static_cast<size_t>(g)] = std::exp(ug);
        }
      }

      double lli = 0.0;
      if (yi == 0) {
        double b = eta0;
        for (int g = 0; g < k0; ++g) b += d_buf[static_cast<size_t>(g)];
        lli = -log1pexp(b);
      } else if (yi == M) {
        double a = eta0;
        for (int g = k0; g < G; ++g) a -= d_buf[static_cast<size_t>(g)];
        lli = -log1pexp(-a);
      } else if (yi <= k0) {
        double b = eta0;
        for (int g = yi; g < k0; ++g) b += d_buf[static_cast<size_t>(g)];
        const double d = d_buf[static_cast<size_t>(yi - 1)];
        const double a = b + d;
        lli = -log1pexp(-a) - log1pexp(b) +
              gap_phi_only(u_buf[static_cast<size_t>(yi - 1)], d);
      } else {
        double a = eta0;
        for (int g = k0; g < yi - 1; ++g) a -= d_buf[static_cast<size_t>(g)];
        const double d = d_buf[static_cast<size_t>(yi - 1)];
        const double b = a - d;
        lli = -log1pexp(-a) - log1pexp(b) +
              gap_phi_only(u_buf[static_cast<size_t>(yi - 1)], d);
      }
      if (!std::isfinite(lli)) {
        bad_chunks[static_cast<size_t>(ch)] = 1;
        return;
      }
      ll_loc += wi * lli;
    }
    ll_chunks[static_cast<size_t>(ch)] = ll_loc;
  };

  if (n_threads > 1 && n_chunks > 1) {
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(n_threads)
    for (int ch = 0; ch < n_chunks; ++ch) {
      run_chunk(ch);
    }
#else
    for (int ch = 0; ch < n_chunks; ++ch) run_chunk(ch);
#endif
  } else {
    for (int ch = 0; ch < n_chunks; ++ch) run_chunk(ch);
  }

  for (int ch = 0; ch < n_chunks; ++ch) {
    if (bad_chunks[static_cast<size_t>(ch)]) {
      ll_out = -std::numeric_limits<double>::infinity();
      return std::numeric_limits<double>::infinity();
    }
    ll += ll_chunks[static_cast<size_t>(ch)];
  }
  }  // if (n > 0)

  if (mod.paths.has_paths) {
    double ll_s = 0.0;
    if (!eval_stretches_nll_only(mod, theta, A_rm, n_threads, ll_s)) {
      ll_out = -std::numeric_limits<double>::infinity();
      return std::numeric_limits<double>::infinity();
    }
    ll += ll_s;
  }

  ll_out = ll;
  const double pen = eval_penalty_quad_grad(mod, sp, theta, nullptr);
  return -ll + pen;
}

// Exact log-likelihood, unpenalized NLL gradient, and exact unpenalized NLL
// Hessian using the rank-2 (J_a, J_b) + diagonal (D_diag) factorization.
// Fixed chunk partitioning ensures 0.0e+00 bit-exactness for 1T vs >1T.
bool eval_nll_grad_hess(
    const NonpoModel& mod,
    const double* w,
    const double* theta,
    const int n_threads,
    const bool need_hess,
    double& ll_out,
    std::vector<double>& grad_nll,
    std::vector<double>& H_nll) {
  const int n = mod.n;
  const int p_loc = mod.p_loc;
  const int q_tot = mod.q_tot;
  const int M = mod.M;
  const int G = mod.G;
  const int k0 = mod.k0;
  const int P = mod.P_tot;
  const int off_d = 1 + p_loc;
  const int off_g = 1 + p_loc + G;

  const double alpha_mid = theta[0];
  const double* beta = theta + 1;
  const double* delta = theta + off_d;

  std::vector<double> A_rm;
  build_A_matrix(mod, theta, A_rm);

  double ll = 0.0;
  grad_nll.assign(static_cast<size_t>(P), 0.0);
  if (need_hess) H_nll.assign(static_cast<size_t>(P) * P, 0.0);

  if (n > 0) {
  const int n_chunks = (n >= 2048) ? 8 : ((n >= 512) ? 4 : 1);
  const int q2_sz = q_tot * q_tot;

  std::vector<double> ll_chunks(static_cast<size_t>(n_chunks), 0.0);
  std::vector<unsigned char> bad_chunks(static_cast<size_t>(n_chunks), 0);
  std::vector<std::vector<double>> g_loc_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<double>> g_del_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<double>> g_uZ_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<double>> H_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<double>> d_sum_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<double>> d_z_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<double>> d_Q_ch(static_cast<size_t>(n_chunks));

  for (int ch = 0; ch < n_chunks; ++ch) {
    g_loc_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(1 + p_loc), 0.0);
    g_del_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(G), 0.0);
    g_uZ_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(G) * q_tot, 0.0);
    if (need_hess) {
      H_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(P) * P, 0.0);
      d_sum_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(G), 0.0);
      d_z_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(G) * q_tot, 0.0);
      d_Q_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(G) * q2_sz, 0.0);
    }
  }

  constexpr int kTileMax = 128;

  auto run_chunk = [&](const int ch) {
    const int r0 = static_cast<int>((static_cast<long long>(ch) * n) / n_chunks);
    const int r1 = static_cast<int>((static_cast<long long>(ch + 1) * n) / n_chunks);

    double* gloc = g_loc_ch[static_cast<size_t>(ch)].data();
    double* gdel = g_del_ch[static_cast<size_t>(ch)].data();
    double* guZ = g_uZ_ch[static_cast<size_t>(ch)].data();
    double* Hloc = need_hess ? H_ch[static_cast<size_t>(ch)].data() : nullptr;
    double* dsum = need_hess ? d_sum_ch[static_cast<size_t>(ch)].data() : nullptr;
    double* dz = need_hess ? d_z_ch[static_cast<size_t>(ch)].data() : nullptr;
    double* dQ = need_hess ? d_Q_ch[static_cast<size_t>(ch)].data() : nullptr;

    std::vector<double> u_buf(static_cast<size_t>(std::max(G, 1)));
    std::vector<double> d_buf(static_cast<size_t>(std::max(G, 1)));
    // Tile buffer J_tile [kTileMax x P] column-major for rank-2 SYRK updates.
    std::vector<double> J_tile(need_hess ? static_cast<size_t>(kTileMax) * P : 0, 0.0);
    int n_tile = 0;

    auto flush_tile = [&]() {
      if (n_tile == 0) return;
      if (n_tile == kTileMax) {
        syrk_self_tile_lower_add(J_tile.data(), kTileMax, P, Hloc);
      } else {
        // Pack active rows contiguously into [n_tile x P] col-major.
        std::vector<double> J_pack(static_cast<size_t>(n_tile) * P);
        for (int c = 0; c < P; ++c) {
          std::memcpy(
              J_pack.data() + static_cast<size_t>(c) * n_tile,
              J_tile.data() + static_cast<size_t>(c) * kTileMax,
              static_cast<size_t>(n_tile) * sizeof(double));
        }
        syrk_self_tile_lower_add(J_pack.data(), n_tile, P, Hloc);
      }
      n_tile = 0;
    };

    // Helper to append one scaled Jacobian vector (sqrt(wq) * J) to J_tile.
    // v_sign in {-1, +1} on gaps [v_lo, v_hi), zero elsewhere.
    auto push_J_vec = [&](const double scale,
                          const double* xi,
                          const double* zi,
                          const int v_lo,
                          const int v_hi,
                          const double v_sign) {
      if (!(scale > 0.0)) return;
      const int row = n_tile++;
      // Location block
      J_tile[static_cast<size_t>(0) * kTileMax + row] = scale;
      for (int j = 0; j < p_loc; ++j) {
        J_tile[static_cast<size_t>(1 + j) * kTileMax + row] = scale * xi[j];
      }
      // Delta block
      for (int g = 0; g < G; ++g) {
        const double vg = (g >= v_lo && g < v_hi) ? (scale * v_sign * d_buf[static_cast<size_t>(g)]) : 0.0;
        J_tile[static_cast<size_t>(off_d + g) * kTileMax + row] = vg;
      }
      // Gamma block: for each term t, c_b = sum_{g=v_lo}^{v_hi-1} v_g * B_t[g, b],
      // entry (r, b) = zi[zs + r] * c_b.
      for (int t = 0; t < mod.n_terms; ++t) {
        const int zs = mod.term_z_start[static_cast<size_t>(t)];
        const int qt = mod.term_z_len[static_cast<size_t>(t)];
        const int ks = mod.term_ks[static_cast<size_t>(t)];
        const int gbase = off_g + mod.term_gamma_start[static_cast<size_t>(t)];
        const double* Bt = mod.term_B_rm[static_cast<size_t>(t)].data();
        for (int b = 0; b < ks; ++b) {
          double cb = 0.0;
          for (int g = v_lo; g < v_hi; ++g) {
            cb += d_buf[static_cast<size_t>(g)] * Bt[static_cast<size_t>(g) * ks + b];
          }
          cb *= (scale * v_sign);
          const int col0 = gbase + b * qt;
          for (int r = 0; r < qt; ++r) {
            J_tile[static_cast<size_t>(col0 + r) * kTileMax + row] = zi[zs + r] * cb;
          }
        }
      }
      if (n_tile == kTileMax) flush_tile();
    };

    auto accum_diag = [&](const int g, const double d_ig, const double* zi) {
      dsum[g] += d_ig;
      if (q_tot > 0) {
        double* dz_g = dz + static_cast<size_t>(g) * q_tot;
        double* dQ_g = dQ + static_cast<size_t>(g) * q2_sz;
        for (int q1 = 0; q1 < q_tot; ++q1) {
          const double wz1 = d_ig * zi[q1];
          dz_g[q1] += wz1;
          double* row_q1 = dQ_g + static_cast<size_t>(q1) * q_tot;
          for (int q2 = q1; q2 < q_tot; ++q2) {
            row_q1[q2] += wz1 * zi[q2];
          }
        }
      }
    };

    auto accum_ru = [&](const int g, const double w_ru, const double* zi) {
      gdel[g] += w_ru;
      if (q_tot > 0) {
        double* guz_g = guZ + static_cast<size_t>(g) * q_tot;
        for (int q = 0; q < q_tot; ++q) {
          guz_g[q] += w_ru * zi[q];
        }
      }
    };

    double ll_loc = 0.0;
    for (int i = r0; i < r1; ++i) {
      const double wi = (w != nullptr) ? w[i] : 1.0;
      if (wi == 0.0) continue;

      const double* xi = (p_loc > 0)
          ? (mod.X_loc_rm.data() + static_cast<size_t>(i) * p_loc)
          : nullptr;
      const double* zi = (q_tot > 0)
          ? (mod.Z_npo_rm.data() + static_cast<size_t>(i) * q_tot)
          : nullptr;

      double eta0 = alpha_mid;
      for (int j = 0; j < p_loc; ++j) eta0 += xi[j] * beta[j];
      const int yi = mod.y[static_cast<size_t>(i)];

      int g_lo = 0, g_hi = 0;
      if (G > 0) {
        if (yi == 0) {
          g_lo = 0; g_hi = k0;
        } else if (yi == M) {
          g_lo = k0; g_hi = G;
        } else if (yi <= k0) {
          g_lo = yi - 1; g_hi = k0;
        } else {
          g_lo = k0; g_hi = yi;
        }
        for (int g = g_lo; g < g_hi; ++g) {
          double ug = delta[g];
          for (int q = 0; q < q_tot; ++q) {
            ug += zi[q] * A_rm[static_cast<size_t>(q) * G + g];
          }
          if (!std::isfinite(ug) || std::fabs(ug) > kUMaxGuard) {
            bad_chunks[static_cast<size_t>(ch)] = 1;
            return;
          }
          u_buf[static_cast<size_t>(g)] = ug;
          d_buf[static_cast<size_t>(g)] = std::exp(ug);
        }
      }

      if (yi == 0) {
        double b = eta0;
        for (int g = 0; g < k0; ++g) b += d_buf[static_cast<size_t>(g)];
        ll_loc -= wi * log1pexp(b);
        double F_b = 0.0, Fm_b = 0.0, q_b = 0.0;
        logistic_f_pq(b, F_b, Fm_b, q_b);
        const double w_gb = wi * F_b;
        gloc[0] += w_gb;
        for (int j = 0; j < p_loc; ++j) gloc[1 + j] += w_gb * xi[j];
        for (int g = 0; g < k0; ++g) {
          const double w_ru = w_gb * d_buf[static_cast<size_t>(g)];
          accum_ru(g, w_ru, zi);
          if (need_hess) accum_diag(g, w_ru, zi);
        }
        if (need_hess && q_b > 0.0) {
          push_J_vec(std::sqrt(wi * q_b), xi, zi, 0, k0, +1.0);
        }
      } else if (yi == M) {
        double a = eta0;
        for (int g = k0; g < G; ++g) a -= d_buf[static_cast<size_t>(g)];
        ll_loc -= wi * log1pexp(-a);
        double F_a = 0.0, Fm_a = 0.0, q_a = 0.0;
        logistic_f_pq(a, F_a, Fm_a, q_a);
        const double w_ga = -wi * Fm_a;
        gloc[0] += w_ga;
        for (int j = 0; j < p_loc; ++j) gloc[1 + j] += w_ga * xi[j];
        for (int g = k0; g < G; ++g) {
          const double w_ru = -w_ga * d_buf[static_cast<size_t>(g)];
          accum_ru(g, w_ru, zi);
          if (need_hess) accum_diag(g, w_ru, zi);
        }
        if (need_hess && q_a > 0.0) {
          push_J_vec(std::sqrt(wi * q_a), xi, zi, k0, G, -1.0);
        }
      } else if (yi <= k0) {
        double b = eta0;
        for (int g = yi; g < k0; ++g) b += d_buf[static_cast<size_t>(g)];
        const double d = d_buf[static_cast<size_t>(yi - 1)];
        const double a = b + d;
        double phi = 0.0, d_dphi = 0.0, psi = 0.0;
        gap_u_terms(u_buf[static_cast<size_t>(yi - 1)], d, phi, d_dphi, psi);
        ll_loc += wi * (-log1pexp(-a) - log1pexp(b) + phi);

        double F_a = 0.0, Fm_a = 0.0, q_a = 0.0;
        double F_b = 0.0, Fm_b = 0.0, q_b = 0.0;
        logistic_f_pq(a, F_a, Fm_a, q_a);
        logistic_f_pq(b, F_b, Fm_b, q_b);

        const double r_eta = F_b - Fm_a;
        const double w_reta = wi * r_eta;
        gloc[0] += w_reta;
        for (int j = 0; j < p_loc; ++j) gloc[1 + j] += w_reta * xi[j];

        // Active gap g = yi - 1: alpha_g = +1, beta_g = 0
        const int ga = yi - 1;
        accum_ru(ga, -wi * (Fm_a * d + d_dphi), zi);
        if (need_hess) {
          accum_diag(ga, wi * (-Fm_a * d + psi), zi);
        }
        // Gaps g = yi .. k0 - 1: alpha_g = +1, beta_g = +1
        for (int g = yi; g < k0; ++g) {
          const double w_ru = w_reta * d_buf[static_cast<size_t>(g)];
          accum_ru(g, w_ru, zi);
          if (need_hess) accum_diag(g, w_ru, zi);
        }
        if (need_hess) {
          if (q_a > 0.0) push_J_vec(std::sqrt(wi * q_a), xi, zi, yi - 1, k0, +1.0);
          if (q_b > 0.0) push_J_vec(std::sqrt(wi * q_b), xi, zi, yi, k0, +1.0);
        }
      } else {
        // k0 < yi <= M - 1
        double a = eta0;
        for (int g = k0; g < yi - 1; ++g) a -= d_buf[static_cast<size_t>(g)];
        const double d = d_buf[static_cast<size_t>(yi - 1)];
        const double b = a - d;
        double phi = 0.0, d_dphi = 0.0, psi = 0.0;
        gap_u_terms(u_buf[static_cast<size_t>(yi - 1)], d, phi, d_dphi, psi);
        ll_loc += wi * (-log1pexp(-a) - log1pexp(b) + phi);

        double F_a = 0.0, Fm_a = 0.0, q_a = 0.0;
        double F_b = 0.0, Fm_b = 0.0, q_b = 0.0;
        logistic_f_pq(a, F_a, Fm_a, q_a);
        logistic_f_pq(b, F_b, Fm_b, q_b);

        const double r_eta = F_b - Fm_a;
        const double w_reta = wi * r_eta;
        gloc[0] += w_reta;
        for (int j = 0; j < p_loc; ++j) gloc[1 + j] += w_reta * xi[j];

        // Gaps g = k0 .. yi - 2: alpha_g = -1, beta_g = -1
        for (int g = k0; g < yi - 1; ++g) {
          const double w_ru = -w_reta * d_buf[static_cast<size_t>(g)];
          accum_ru(g, w_ru, zi);
          if (need_hess) accum_diag(g, w_ru, zi);
        }
        // Active gap g = yi - 1: alpha_g = 0, beta_g = -1
        const int gb = yi - 1;
        accum_ru(gb, -wi * (F_b * d + d_dphi), zi);
        if (need_hess) {
          accum_diag(gb, wi * (-F_b * d + psi), zi);
        }
        if (need_hess) {
          if (q_a > 0.0) push_J_vec(std::sqrt(wi * q_a), xi, zi, k0, yi - 1, -1.0);
          if (q_b > 0.0) push_J_vec(std::sqrt(wi * q_b), xi, zi, k0, yi, -1.0);
        }
      }
    }
    if (need_hess) flush_tile();
    ll_chunks[static_cast<size_t>(ch)] = ll_loc;
  };

  if (n_threads > 1 && n_chunks > 1) {
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(n_threads)
    for (int ch = 0; ch < n_chunks; ++ch) {
      run_chunk(ch);
    }
#else
    for (int ch = 0; ch < n_chunks; ++ch) run_chunk(ch);
#endif
  } else {
    for (int ch = 0; ch < n_chunks; ++ch) run_chunk(ch);
  }

  for (int ch = 0; ch < n_chunks; ++ch) {
    if (bad_chunks[static_cast<size_t>(ch)]) {
      ll_out = -std::numeric_limits<double>::infinity();
      return false;
    }
  }

  // Deterministic sequential reduction over ch = 0..n_chunks-1.
  std::vector<double> guZ_tot(static_cast<size_t>(G) * q_tot, 0.0);
  std::vector<double> dsum_tot(need_hess ? static_cast<size_t>(G) : 0, 0.0);
  std::vector<double> dz_tot(need_hess ? static_cast<size_t>(G) * q_tot : 0, 0.0);
  std::vector<double> dQ_tot(need_hess ? static_cast<size_t>(G) * q2_sz : 0, 0.0);

  for (int ch = 0; ch < n_chunks; ++ch) {
    ll += ll_chunks[static_cast<size_t>(ch)];
    for (int j = 0; j <= p_loc; ++j) {
      grad_nll[static_cast<size_t>(j)] += g_loc_ch[static_cast<size_t>(ch)][static_cast<size_t>(j)];
    }
    for (int g = 0; g < G; ++g) {
      grad_nll[static_cast<size_t>(off_d + g)] += g_del_ch[static_cast<size_t>(ch)][static_cast<size_t>(g)];
    }
    for (size_t idx = 0; idx < guZ_tot.size(); ++idx) {
      guZ_tot[idx] += g_uZ_ch[static_cast<size_t>(ch)][idx];
    }
    if (need_hess) {
      const auto& Hc = H_ch[static_cast<size_t>(ch)];
      for (int j = 0; j < P; ++j) {
        for (int i = j; i < P; ++i) {
          H_nll[static_cast<size_t>(j) * P + i] += Hc[static_cast<size_t>(j) * P + i];
        }
      }
      for (int g = 0; g < G; ++g) {
        dsum_tot[static_cast<size_t>(g)] += d_sum_ch[static_cast<size_t>(ch)][static_cast<size_t>(g)];
      }
      for (size_t idx = 0; idx < dz_tot.size(); ++idx) {
        dz_tot[idx] += d_z_ch[static_cast<size_t>(ch)][idx];
      }
      for (size_t idx = 0; idx < dQ_tot.size(); ++idx) {
        dQ_tot[idx] += d_Q_ch[static_cast<size_t>(ch)][idx];
      }
    }
  }

  // Project guZ_tot into grad_nll[gamma].
  for (int t = 0; t < mod.n_terms; ++t) {
    const int zs = mod.term_z_start[static_cast<size_t>(t)];
    const int qt = mod.term_z_len[static_cast<size_t>(t)];
    const int ks = mod.term_ks[static_cast<size_t>(t)];
    const int gbase = off_g + mod.term_gamma_start[static_cast<size_t>(t)];
    const double* Bt = mod.term_B_rm[static_cast<size_t>(t)].data();
    for (int b = 0; b < ks; ++b) {
      for (int r = 0; r < qt; ++r) {
        double s = 0.0;
        for (int g = 0; g < G; ++g) {
          s += guZ_tot[static_cast<size_t>(g) * q_tot + zs + r] *
               Bt[static_cast<size_t>(g) * ks + b];
        }
        grad_nll[static_cast<size_t>(gbase + b * qt + r)] = s;
      }
    }
  }

  // Project diagonal (D_diag) contributions into lower triangle of H_nll,
  // then mirror lower triangle to upper triangle.
  if (need_hess) {
    // Mirror upper triangles of dQ_tot[g] so dQ_tot[g, q1, q2] is symmetric.
    for (int g = 0; g < G; ++g) {
      double* dQ_g = dQ_tot.data() + static_cast<size_t>(g) * q2_sz;
      for (int q1 = 0; q1 < q_tot; ++q1) {
        for (int q2 = q1 + 1; q2 < q_tot; ++q2) {
          dQ_g[static_cast<size_t>(q2) * q_tot + q1] =
              dQ_g[static_cast<size_t>(q1) * q_tot + q2];
        }
      }
    }

    // (delta_g, delta_g)
    for (int g = 0; g < G; ++g) {
      H_nll[static_cast<size_t>(off_d + g) * P + (off_d + g)] += dsum_tot[static_cast<size_t>(g)];
    }

    // (gamma_t(r,b), delta_g): row > col always
    for (int t = 0; t < mod.n_terms; ++t) {
      const int zs = mod.term_z_start[static_cast<size_t>(t)];
      const int qt = mod.term_z_len[static_cast<size_t>(t)];
      const int ks = mod.term_ks[static_cast<size_t>(t)];
      const int gbase = off_g + mod.term_gamma_start[static_cast<size_t>(t)];
      const double* Bt = mod.term_B_rm[static_cast<size_t>(t)].data();
      for (int g = 0; g < G; ++g) {
        const int col = off_d + g;
        const double* dz_g = dz_tot.data() + static_cast<size_t>(g) * q_tot;
        for (int b = 0; b < ks; ++b) {
          const double Bgb = Bt[static_cast<size_t>(g) * ks + b];
          if (Bgb == 0.0) continue;
          for (int r = 0; r < qt; ++r) {
            const int row = gbase + b * qt + r;
            H_nll[static_cast<size_t>(col) * P + row] += Bgb * dz_g[zs + r];
          }
        }
      }
    }

    // (gamma_t(r,b), gamma_{t'}(r',b')): lower triangle (row >= col)
    for (int t1 = 0; t1 < mod.n_terms; ++t1) {
      const int zs1 = mod.term_z_start[static_cast<size_t>(t1)];
      const int q1t = mod.term_z_len[static_cast<size_t>(t1)];
      const int ks1 = mod.term_ks[static_cast<size_t>(t1)];
      const int gb1 = off_g + mod.term_gamma_start[static_cast<size_t>(t1)];
      const double* B1 = mod.term_B_rm[static_cast<size_t>(t1)].data();

      for (int t2 = 0; t2 <= t1; ++t2) {
        const int zs2 = mod.term_z_start[static_cast<size_t>(t2)];
        const int q2t = mod.term_z_len[static_cast<size_t>(t2)];
        const int ks2 = mod.term_ks[static_cast<size_t>(t2)];
        const int gb2 = off_g + mod.term_gamma_start[static_cast<size_t>(t2)];
        const double* B2 = mod.term_B_rm[static_cast<size_t>(t2)].data();

        for (int b1 = 0; b1 < ks1; ++b1) {
          const int b2_max = (t1 == t2) ? b1 : (ks2 - 1);
          for (int b2 = 0; b2 <= b2_max; ++b2) {
            for (int r1 = 0; r1 < q1t; ++r1) {
              const int row = gb1 + b1 * q1t + r1;
              const int r2_max = (t1 == t2 && b1 == b2) ? r1 : (q2t - 1);
              for (int r2 = 0; r2 <= r2_max; ++r2) {
                const int col = gb2 + b2 * q2t + r2;
                double s = 0.0;
                for (int g = 0; g < G; ++g) {
                  const double bb = B1[static_cast<size_t>(g) * ks1 + b1] *
                                    B2[static_cast<size_t>(g) * ks2 + b2];
                  if (bb != 0.0) {
                    s += bb * dQ_tot[static_cast<size_t>(g) * q2_sz +
                                     static_cast<size_t>(zs1 + r1) * q_tot +
                                     (zs2 + r2)];
                  }
                }
                H_nll[static_cast<size_t>(col) * P + row] += s;
              }
            }
          }
        }
      }
    }

    // Mirror lower triangle -> upper triangle.
    for (int j = 0; j < P; ++j) {
      for (int i = j + 1; i < P; ++i) {
        H_nll[static_cast<size_t>(i) * P + j] = H_nll[static_cast<size_t>(j) * P + i];
      }
    }
  }
  }  // if (n > 0)

  if (mod.paths.has_paths) {
    if (!eval_stretches_nll_grad_hess(mod, theta, A_rm, n_threads, need_hess,
                                      ll, grad_nll, H_nll)) {
      ll_out = -std::numeric_limits<double>::infinity();
      return false;
    }
  }

  ll_out = ll;
  return true;
}

// Compute patient-clustered score outer product J_cluster [P x P] (col-major),
// subtracting (P * theta) / n_active_clusters from each represented cluster's
// log-likelihood score so penalized cluster scores sum to 0 (matching robcov_orm).
// When V_for_rob and V_rob_out are supplied, also accumulates the exact Gram
// sandwich V_rob = sum_c (V * sc_c)(V * sc_c)^T in the same pass so every
// diagonal entry is a sum of squares >= 0 even under complete separation (where
// forming (V * J_cluster) * V can suffer catastrophic cancellation).
//
// cluster_copies (length n_pat, or nullptr) gives the number of independent
// copies of each patient that `w` stands for, as in an ordinary bootstrap draw
// where w = prior weight * k for a patient drawn k times. Each copy is its own
// cluster with score s_c / k, so the patient adds k * (s_c / k)(s_c / k)^T, and
// the penalty share is split over all copies; treating the k copies as one
// cluster of weight k would add s_c s_c^T = k^2 (s_c / k)(s_c / k)^T and
// inflate the quasi-REML dispersion. Genuine weights (prior or fractional
// weighted bootstrap) keep one cluster per patient (nullptr).
void eval_J_cluster(
    const NonpoModel& mod,
    const double* w,
    const double* theta,
    const std::vector<double>& sp,
    const int n_threads,
    std::vector<double>& J_out,
    const double* V_for_rob = nullptr,
    std::vector<double>* V_rob_out = nullptr,
    const double* cluster_copies = nullptr) {
  const int P = mod.P_tot;
  const int p_loc = mod.p_loc;
  const int q_tot = mod.q_tot;
  const int M = mod.M;
  const int G = mod.G;
  const int k0 = mod.k0;
  const int off_d = 1 + p_loc;
  const int off_g = 1 + p_loc + G;
  const int n_pat = mod.n_pat;

  const double alpha_mid = theta[0];
  const double* beta = theta + 1;
  const double* delta = theta + off_d;

  std::vector<double> A_rm;
  build_A_matrix(mod, theta, A_rm);

  std::vector<double> pen_grad(static_cast<size_t>(P), 0.0);
  eval_penalty_quad_grad(mod, sp, theta, pen_grad.data());

  // Count represented clusters (at least one positive-weight observed row or stretch).
  double n_active_pat = 0.0;
  std::vector<unsigned char> pat_active(static_cast<size_t>(n_pat), 0);
  for (int c = 0; c < n_pat; ++c) {
    bool active = false;
    const int p0 = mod.pat_ptr[static_cast<size_t>(c)];
    const int p1 = mod.pat_ptr[static_cast<size_t>(c + 1)];
    for (int k = p0; k < p1; ++k) {
      const int i = mod.pat_rows[static_cast<size_t>(k)];
      if (w == nullptr || w[i] != 0.0) {
        active = true;
        break;
      }
    }
    if (!active && mod.paths.has_paths) {
      const int sp0 = mod.paths.stretch_pat_ptr[static_cast<size_t>(c)];
      const int sp1 = mod.paths.stretch_pat_ptr[static_cast<size_t>(c + 1)];
      for (int k = sp0; k < sp1; ++k) {
        const int s = mod.paths.stretch_pat_idx[static_cast<size_t>(k)];
        if (mod.paths.stretch_weight[static_cast<size_t>(s)] != 0.0) {
          active = true;
          break;
        }
      }
    }
    if (active && cluster_copies != nullptr && !(cluster_copies[c] > 0.0)) {
      active = false;
    }
    if (active) {
      pat_active[static_cast<size_t>(c)] = 1;
      n_active_pat += (cluster_copies != nullptr) ? cluster_copies[c] : 1.0;
    }
  }

  // Precompute stretch lookup tables once when paths are present.
  const bool path_active = mod.paths.has_paths && mod.paths.m > 0;
  const bool path_npo = path_active && (q_tot > 0 && mod.p_npo > 0 && G > 0);
  std::vector<double> p_eta_gap;
  std::vector<double> p_eta_prev;
  std::vector<double> p_Delta;
  std::vector<double> p_shifts;
  int p_max_steps = 1;
  if (path_active) {
    const auto& pd = mod.paths;
    for (int s = 0; s < pd.m; ++s) {
      if (pd.n_steps[static_cast<size_t>(s)] > p_max_steps) {
        p_max_steps = pd.n_steps[static_cast<size_t>(s)];
      }
    }
    p_eta_gap.assign(static_cast<size_t>(pd.n_gap), 0.0);
    for (int r = 0; r < pd.n_gap; ++r) {
      p_eta_gap[static_cast<size_t>(r)] =
          mostr::paths::detail::dot(pd.x_gap_rm.data() + static_cast<size_t>(r) * p_loc, beta, p_loc);
    }
    p_eta_prev.assign(static_cast<size_t>(mod.K), 0.0);
    if (pd.has_prev) {
      for (int j = 0; j < mod.K; ++j) {
        p_eta_prev[static_cast<size_t>(j)] =
            mostr::paths::detail::dot(pd.x_prev_rm.data() + static_cast<size_t>(j) * p_loc, beta, p_loc);
      }
    }
    if (path_npo) {
      p_Delta.assign(static_cast<size_t>(pd.n_z_gap) * G, 0.0);
      p_shifts.assign(static_cast<size_t>(pd.n_z_gap) * M, 0.0);
      for (int rz = 0; rz < pd.n_z_gap; ++rz) {
        const double* zr = pd.z_gap_rm.data() + static_cast<size_t>(rz) * q_tot;
        double* Dz = p_Delta.data() + static_cast<size_t>(rz) * G;
        for (int g = 0; g < G; ++g) {
          double ug = delta[g];
          for (int q = 0; q < q_tot; ++q) ug += zr[q] * A_rm[static_cast<size_t>(q) * G + g];
          Dz[g] = std::exp(std::max(-500.0, std::min(500.0, ug)));
        }
        double* sh = p_shifts.data() + static_cast<size_t>(rz) * M;
        sh[k0] = 0.0;
        for (int m = k0 - 1; m >= 0; --m) sh[m] = sh[m + 1] + Dz[m];
        for (int m = k0 + 1; m < M; ++m) sh[m] = sh[m - 1] - Dz[m - 1];
      }
    } else {
      p_Delta.assign(static_cast<size_t>(std::max(G, 1)), 0.0);
      p_shifts.assign(static_cast<size_t>(M), 0.0);
      for (int g = 0; g < G; ++g) p_Delta[static_cast<size_t>(g)] = std::exp(std::max(-500.0, std::min(500.0, delta[g])));
      p_shifts[static_cast<size_t>(k0)] = 0.0;
      for (int m = k0 - 1; m >= 0; --m) p_shifts[static_cast<size_t>(m)] = p_shifts[static_cast<size_t>(m + 1)] + p_Delta[static_cast<size_t>(m)];
      for (int m = k0 + 1; m < M; ++m) p_shifts[static_cast<size_t>(m)] = p_shifts[static_cast<size_t>(m - 1)] - p_Delta[static_cast<size_t>(m - 1)];
    }
  }

  std::vector<double> pen_share(static_cast<size_t>(P), 0.0);
  if (n_active_pat > 0.0) {
    const double inv_nc = 1.0 / n_active_pat;
    for (int j = 0; j < P; ++j) pen_share[static_cast<size_t>(j)] = pen_grad[static_cast<size_t>(j)] * inv_nc;
  }

  const bool do_vrob = (V_for_rob != nullptr && V_rob_out != nullptr);
  const int n_chunks = (n_pat >= 256) ? 16 : 1;
  std::vector<std::vector<double>> J_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<double>> V_ch(static_cast<size_t>(do_vrob ? n_chunks : 0));
  for (int ch = 0; ch < n_chunks; ++ch) {
    J_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(P) * P, 0.0);
    if (do_vrob) {
      V_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(P) * P, 0.0);
    }
  }

  auto run_chunk = [&](const int ch) {
    const int c0 = static_cast<int>((static_cast<long long>(ch) * n_pat) / n_chunks);
    const int c1 = static_cast<int>((static_cast<long long>(ch + 1) * n_pat) / n_chunks);
    double* Jloc = J_ch[static_cast<size_t>(ch)].data();
    double* Vloc = do_vrob ? V_ch[static_cast<size_t>(ch)].data() : nullptr;
    std::vector<double> u_buf(static_cast<size_t>(std::max(G, 1)));
    std::vector<double> d_buf(static_cast<size_t>(std::max(G, 1)));
    std::vector<double> sc(static_cast<size_t>(P));
    std::vector<double> z_rob(static_cast<size_t>(do_vrob ? P : 0));
    std::vector<double> guZ(static_cast<size_t>(G) * q_tot);

    // Per-chunk stretch scratch buffers (allocated only when path_active).
    const int K = mod.K;
    const size_t p_pairs = path_active ? static_cast<size_t>(p_max_steps + 1) * K : 0;
    std::vector<int> p_row_tab(p_pairs, -1);
    std::vector<int> p_zrow_tab(path_npo ? p_pairs : 0, -1);
    std::vector<double> p_prob_tab(p_pairs * K);
    std::vector<double> p_s_tab(p_pairs * M);
    std::vector<double> p_fwd(path_active ? static_cast<size_t>(p_max_steps + 1) * K : 0);
    std::vector<double> p_bwd(path_active ? static_cast<size_t>(p_max_steps + 1) * K : 0);
    std::vector<double> p_scale(path_active ? static_cast<size_t>(p_max_steps + 1) : 0);
    std::vector<double> p_up(path_active ? static_cast<size_t>(M) : 0);
    std::vector<double> p_low(path_active ? static_cast<size_t>(M) : 0);
    std::vector<double> p_diff(path_active ? static_cast<size_t>(M) : 0);
    std::vector<double> p_v(path_active ? static_cast<size_t>(M) : 0);
    std::vector<double> p_wg(path_active ? static_cast<size_t>(std::max(G, 1)) : 0);
    std::vector<double> p_xfull(path_active ? static_cast<size_t>(p_loc) : 0);

    for (int c = c0; c < c1; ++c) {
      if (!pat_active[static_cast<size_t>(c)]) continue;
      std::fill(sc.begin(), sc.end(), 0.0);
      std::fill(guZ.begin(), guZ.end(), 0.0);

      const int p0 = mod.pat_ptr[static_cast<size_t>(c)];
      const int p1 = mod.pat_ptr[static_cast<size_t>(c + 1)];
      for (int idx = p0; idx < p1; ++idx) {
        const int i = mod.pat_rows[static_cast<size_t>(idx)];
        const double wi = (w != nullptr) ? w[i] : 1.0;
        if (wi == 0.0) continue;

        const double* xi = (p_loc > 0)
            ? (mod.X_loc_rm.data() + static_cast<size_t>(i) * p_loc)
            : nullptr;
        const double* zi = (q_tot > 0)
            ? (mod.Z_npo_rm.data() + static_cast<size_t>(i) * q_tot)
            : nullptr;

        double eta0 = alpha_mid;
        for (int j = 0; j < p_loc; ++j) eta0 += xi[j] * beta[j];
        const int yi = mod.y[static_cast<size_t>(i)];

        int g_lo = 0, g_hi = 0;
        if (G > 0) {
          if (yi == 0) { g_lo = 0; g_hi = k0; }
          else if (yi == M) { g_lo = k0; g_hi = G; }
          else if (yi <= k0) { g_lo = yi - 1; g_hi = k0; }
          else { g_lo = k0; g_hi = yi; }
          for (int g = g_lo; g < g_hi; ++g) {
            double ug = delta[g];
            for (int q = 0; q < q_tot; ++q) {
              ug += zi[q] * A_rm[static_cast<size_t>(q) * G + g];
            }
            u_buf[static_cast<size_t>(g)] = ug;
            d_buf[static_cast<size_t>(g)] = std::exp(ug);
          }
        }

        // Accumulate NLL gradient (negative log-likelihood score); sign cancels
        // in outer product s_c s_c^T once we add pen_share (= -(-pen_grad)/nc).
        auto add_ru = [&](const int g, const double w_ru) {
          sc[static_cast<size_t>(off_d + g)] += w_ru;
          for (int q = 0; q < q_tot; ++q) {
            guZ[static_cast<size_t>(g) * q_tot + q] += w_ru * zi[q];
          }
        };

        if (yi == 0) {
          double b = eta0;
          for (int g = 0; g < k0; ++g) b += d_buf[static_cast<size_t>(g)];
          double F_b = 0.0, Fm_b = 0.0, q_b = 0.0;
          logistic_f_pq(b, F_b, Fm_b, q_b);
          const double w_gb = wi * F_b;
          sc[0] += w_gb;
          for (int j = 0; j < p_loc; ++j) sc[static_cast<size_t>(1 + j)] += w_gb * xi[j];
          for (int g = 0; g < k0; ++g) add_ru(g, w_gb * d_buf[static_cast<size_t>(g)]);
        } else if (yi == M) {
          double a = eta0;
          for (int g = k0; g < G; ++g) a -= d_buf[static_cast<size_t>(g)];
          double F_a = 0.0, Fm_a = 0.0, q_a = 0.0;
          logistic_f_pq(a, F_a, Fm_a, q_a);
          const double w_ga = -wi * Fm_a;
          sc[0] += w_ga;
          for (int j = 0; j < p_loc; ++j) sc[static_cast<size_t>(1 + j)] += w_ga * xi[j];
          for (int g = k0; g < G; ++g) add_ru(g, -w_ga * d_buf[static_cast<size_t>(g)]);
        } else if (yi <= k0) {
          double b = eta0;
          for (int g = yi; g < k0; ++g) b += d_buf[static_cast<size_t>(g)];
          const double d = d_buf[static_cast<size_t>(yi - 1)];
          const double a = b + d;
          double phi = 0.0, d_dphi = 0.0, psi = 0.0;
          gap_u_terms(u_buf[static_cast<size_t>(yi - 1)], d, phi, d_dphi, psi);
          double F_a = 0.0, Fm_a = 0.0, q_a = 0.0;
          double F_b = 0.0, Fm_b = 0.0, q_b = 0.0;
          logistic_f_pq(a, F_a, Fm_a, q_a);
          logistic_f_pq(b, F_b, Fm_b, q_b);
          const double w_reta = wi * (F_b - Fm_a);
          sc[0] += w_reta;
          for (int j = 0; j < p_loc; ++j) sc[static_cast<size_t>(1 + j)] += w_reta * xi[j];
          add_ru(yi - 1, -wi * (Fm_a * d + d_dphi));
          for (int g = yi; g < k0; ++g) add_ru(g, w_reta * d_buf[static_cast<size_t>(g)]);
        } else {
          double a = eta0;
          for (int g = k0; g < yi - 1; ++g) a -= d_buf[static_cast<size_t>(g)];
          const double d = d_buf[static_cast<size_t>(yi - 1)];
          const double b = a - d;
          double phi = 0.0, d_dphi = 0.0, psi = 0.0;
          gap_u_terms(u_buf[static_cast<size_t>(yi - 1)], d, phi, d_dphi, psi);
          double F_a = 0.0, Fm_a = 0.0, q_a = 0.0;
          double F_b = 0.0, Fm_b = 0.0, q_b = 0.0;
          logistic_f_pq(a, F_a, Fm_a, q_a);
          logistic_f_pq(b, F_b, Fm_b, q_b);
          const double w_reta = wi * (F_b - Fm_a);
          sc[0] += w_reta;
          for (int j = 0; j < p_loc; ++j) sc[static_cast<size_t>(1 + j)] += w_reta * xi[j];
          for (int g = k0; g < yi - 1; ++g) add_ru(g, -w_reta * d_buf[static_cast<size_t>(g)]);
          add_ru(yi - 1, -wi * (F_b * d + d_dphi));
        }
      }

      // Accumulate stretch NLL scores (-weight * d log f / d theta) for patient c.
      if (path_active) {
        const auto& pd = mod.paths;
        const int sp0 = pd.stretch_pat_ptr[static_cast<size_t>(c)];
        const int sp1 = pd.stretch_pat_ptr[static_cast<size_t>(c + 1)];
        auto pair = [&](int t, int j) { return static_cast<size_t>(t) * K + (j - 1); };
        for (int s_idx = sp0; s_idx < sp1; ++s_idx) {
          const int s = pd.stretch_pat_idx[static_cast<size_t>(s_idx)];
          const double weight = pd.stretch_weight[static_cast<size_t>(s)];
          if (weight == 0.0) continue;
          const int first = pd.first_step[static_cast<size_t>(s)] - 1;
          const int steps = pd.n_steps[static_cast<size_t>(s)];
          const int sw_idx = pd.n_start_weights > 0 ? pd.start_weight_index[static_cast<size_t>(s)] : 0;
          const double* sw = sw_idx > 0
              ? pd.start_weights_rm.data() + static_cast<size_t>(sw_idx - 1) * K
              : nullptr;
          const int fprev = (sw == nullptr && pd.has_prev) ? pd.first_prev[static_cast<size_t>(s)] : 1;

          auto in_range = [&](int t, int& in_lo, int& in_hi) {
            const int u = first + t - 1;
            if (t == 1) {
              in_lo = sw != nullptr ? 1 : fprev;
              in_hi = sw != nullptr ? K : fprev;
            } else {
              in_lo = pd.lo[static_cast<size_t>(u - 1)];
              in_hi = pd.hi[static_cast<size_t>(u - 1)];
            }
          };

          for (int t = 1; t <= steps; ++t) {
            const int u = first + t - 1;
            int in_lo, in_hi;
            in_range(t, in_lo, in_hi);
            const int out_lo = pd.lo[static_cast<size_t>(u)];
            const int out_hi = pd.hi[static_cast<size_t>(u)];
            const int kb = std::max(1, out_lo - 1) - 1;
            const int ke = std::min(M, out_hi);
            for (int j = in_lo; j <= in_hi; ++j) {
              if (t == 1 && sw != nullptr && !(sw[j - 1] > 0.0)) continue;
              if (t > 1 && pd.absorbing[static_cast<size_t>(j - 1)]) continue;
              const int row = (t == 1 && sw == nullptr)
                  ? pd.first_row[static_cast<size_t>(s)] - 1
                  : pd.step_rows_rm[static_cast<size_t>(u) * K + (j - 1)] - 1;
              const size_t at = pair(t, j);
              p_row_tab[at] = row;
              const double* sh = p_shifts.data();
              if (path_npo) {
                const int zrow = (t == 1 && sw == nullptr)
                    ? pd.first_z_row[static_cast<size_t>(s)] - 1
                    : pd.step_z_rows_rm[static_cast<size_t>(u) * K + (j - 1)] - 1;
                p_zrow_tab[at] = zrow;
                sh = p_shifts.data() + static_cast<size_t>(zrow) * M;
              }
              const double eta_loc = alpha_mid + p_eta_gap[static_cast<size_t>(row)] +
                                     p_eta_prev[static_cast<size_t>(j - 1)];
              eval_nonpo_cutpoints_range(eta_loc, sh, kb, ke, p_up.data(), p_low.data());
              double* prob = p_prob_tab.data() + at * K;
              for (int y = out_lo; y <= out_hi; ++y) {
                prob[y - 1] = mostr::paths::detail::cell_probability(p_up.data(), p_low.data(), M, y);
              }
              double* s_row = p_s_tab.data() + at * M;
              for (int m = kb; m < ke; ++m) s_row[m] = p_up[static_cast<size_t>(m)] * p_low[static_cast<size_t>(m)];
            }
          }

          // Pass 1: forward.
          bool ok_s = true;
          for (int t = 1; t <= steps && ok_s; ++t) {
            const int u = first + t - 1;
            const int out_lo = pd.lo[static_cast<size_t>(u)];
            const int out_hi = pd.hi[static_cast<size_t>(u)];
            double* a_t = p_fwd.data() + static_cast<size_t>(t) * K;
            std::fill(a_t + (out_lo - 1), a_t + out_hi, 0.0);
            if (t == 1) {
              if (sw == nullptr) {
                const double* prob = p_prob_tab.data() + pair(1, fprev) * K;
                for (int y = out_lo; y <= out_hi; ++y) a_t[y - 1] = prob[y - 1];
              } else {
                for (int j = 1; j <= K; ++j) {
                  const double wj = sw[j - 1];
                  if (!(wj > 0.0)) continue;
                  const double* prob = p_prob_tab.data() + pair(1, j) * K;
                  for (int y = out_lo; y <= out_hi; ++y) a_t[y - 1] += wj * prob[y - 1];
                }
              }
            } else {
              const double* a_prev = p_fwd.data() + static_cast<size_t>(t - 1) * K;
              for (int j = pd.lo[static_cast<size_t>(u - 1)]; j <= pd.hi[static_cast<size_t>(u - 1)]; ++j) {
                const double aj = a_prev[j - 1];
                if (pd.absorbing[static_cast<size_t>(j - 1)]) {
                  if (j >= out_lo && j <= out_hi) a_t[j - 1] += aj;
                  continue;
                }
                const double* prob = p_prob_tab.data() + pair(t, j) * K;
                for (int y = out_lo; y <= out_hi; ++y) a_t[y - 1] += aj * prob[y - 1];
              }
            }
            double total = 0.0;
            for (int y = out_lo; y <= out_hi; ++y) total += a_t[y - 1];
            if (!(total > 0.0) || !std::isfinite(total)) { ok_s = false; break; }
            p_scale[static_cast<size_t>(t)] = total;
            const double inv_tot = 1.0 / total;
            for (int y = out_lo; y <= out_hi; ++y) a_t[y - 1] *= inv_tot;
          }
          if (!ok_s) continue;

          // Pass 2: backward.
          {
            const int u_last = first + steps - 1;
            double* b_last = p_bwd.data() + static_cast<size_t>(steps) * K;
            std::fill(b_last, b_last + K, 0.0);
            for (int y = pd.lo[static_cast<size_t>(u_last)]; y <= pd.hi[static_cast<size_t>(u_last)]; ++y) {
              b_last[y - 1] = 1.0;
            }
            for (int t = steps; t >= 2; --t) {
              const int u = first + t - 1;
              const double* b_t = p_bwd.data() + static_cast<size_t>(t) * K;
              double* b_prev = p_bwd.data() + static_cast<size_t>(t - 1) * K;
              std::fill(b_prev, b_prev + K, 0.0);
              const int out_lo = pd.lo[static_cast<size_t>(u)];
              const int out_hi = pd.hi[static_cast<size_t>(u)];
              const double inv_s = 1.0 / p_scale[static_cast<size_t>(t)];
              for (int j = pd.lo[static_cast<size_t>(u - 1)]; j <= pd.hi[static_cast<size_t>(u - 1)]; ++j) {
                double val = 0.0;
                if (pd.absorbing[static_cast<size_t>(j - 1)]) {
                  if (j >= out_lo && j <= out_hi) val = b_t[j - 1];
                } else {
                  const double* prob = p_prob_tab.data() + pair(t, j) * K;
                  for (int y = out_lo; y <= out_hi; ++y) val += prob[y - 1] * b_t[y - 1];
                }
                b_prev[j - 1] = val * inv_s;
              }
            }
          }

          // Pass 3: subtract weight * (d log f / d theta) into sc & guZ (NLL sign).
          for (int t = 1; t <= steps; ++t) {
            const int u = first + t - 1;
            const int out_lo = pd.lo[static_cast<size_t>(u)];
            const int out_hi = pd.hi[static_cast<size_t>(u)];
            const double* b_t = p_bwd.data() + static_cast<size_t>(t) * K;
            const double inv_scale = 1.0 / p_scale[static_cast<size_t>(t)];
            const int kb = std::max(1, out_lo - 1) - 1;
            const int ke = std::min(M, out_hi);
            for (int m = kb; m < ke; ++m) {
              const int k1 = m + 1;
              const double b_k = (k1 >= out_lo && k1 <= out_hi) ? b_t[k1 - 1] : 0.0;
              const double b_k1 = (k1 + 1 >= out_lo && k1 + 1 <= out_hi) ? b_t[k1] : 0.0;
              p_diff[static_cast<size_t>(m)] = b_k1 - b_k;
            }
            int in_lo, in_hi;
            in_range(t, in_lo, in_hi);
            const double* a_prev = p_fwd.data() + static_cast<size_t>(t - 1) * K;
            for (int j = in_lo; j <= in_hi; ++j) {
              if (t == 1 && sw != nullptr && !(sw[j - 1] > 0.0)) continue;
              if (t > 1 && pd.absorbing[static_cast<size_t>(j - 1)]) continue;
              const double aj = (t == 1) ? (sw != nullptr ? sw[j - 1] : 1.0) : a_prev[j - 1];
              const size_t at = pair(t, j);
              const int row = p_row_tab[at];
              const double* x = pd.x_gap_rm.data() + static_cast<size_t>(row) * p_loc;
              if (pd.has_prev) {
                const double* xp = pd.x_prev_rm.data() + static_cast<size_t>(j - 1) * p_loc;
                for (int l = 0; l < p_loc; ++l) p_xfull[static_cast<size_t>(l)] = x[l] + xp[l];
                x = p_xfull.data();
              }
              const double* s_row = p_s_tab.data() + at * M;
              const double ncoef = -weight * aj * inv_scale;  // negative -> NLL gradient
              double m_sum = 0.0;
              for (int m = kb; m < ke; ++m) {
                const double vm = s_row[m] * p_diff[static_cast<size_t>(m)];
                p_v[static_cast<size_t>(m)] = vm;
                m_sum += vm;
              }
              const double c_msum = ncoef * m_sum;
              sc[0] += c_msum;
              for (int l = 0; l < p_loc; ++l) sc[static_cast<size_t>(1 + l)] += c_msum * x[l];

              if (G > 0) {
                const double* Dz = path_npo
                    ? (p_Delta.data() + static_cast<size_t>(p_zrow_tab[at]) * G)
                    : p_Delta.data();
                const double* z_row = path_npo
                    ? (pd.z_gap_rm.data() + static_cast<size_t>(p_zrow_tab[at]) * q_tot)
                    : nullptr;
                double psum = 0.0;
                for (int g = 0; g < k0; ++g) {
                  if (g >= kb && g < ke) psum += p_v[static_cast<size_t>(g)];
                  p_wg[static_cast<size_t>(g)] = Dz[g] * psum;
                }
                double ssum = 0.0;
                for (int g = G - 1; g >= k0; --g) {
                  const int m = g + 1;
                  if (m >= kb && m < ke) ssum += p_v[static_cast<size_t>(m)];
                  p_wg[static_cast<size_t>(g)] = -Dz[g] * ssum;
                }
                for (int g = 0; g < G; ++g) {
                  const double c_wg = ncoef * p_wg[static_cast<size_t>(g)];
                  sc[static_cast<size_t>(off_d + g)] += c_wg;
                  if (path_npo) {
                    double* guz_g = guZ.data() + static_cast<size_t>(g) * q_tot;
                    for (int q = 0; q < q_tot; ++q) guz_g[q] += c_wg * z_row[q];
                  }
                }
              }
            }
          }
        }
      }

      // Project guZ into sc[gamma].
      for (int t = 0; t < mod.n_terms; ++t) {
        const int zs = mod.term_z_start[static_cast<size_t>(t)];
        const int qt = mod.term_z_len[static_cast<size_t>(t)];
        const int ks = mod.term_ks[static_cast<size_t>(t)];
        const int gbase = off_g + mod.term_gamma_start[static_cast<size_t>(t)];
        const double* Bt = mod.term_B_rm[static_cast<size_t>(t)].data();
        for (int b = 0; b < ks; ++b) {
          for (int r = 0; r < qt; ++r) {
            double s = 0.0;
            for (int g = 0; g < G; ++g) {
              s += guZ[static_cast<size_t>(g) * q_tot + zs + r] *
                   Bt[static_cast<size_t>(g) * ks + b];
            }
            sc[static_cast<size_t>(gbase + b * qt + r)] = s;
          }
        }
      }

      // sc currently holds NLL score (-d ll_c / d theta).
      // Penalized NLL score is (-d ll_c / d theta) + (P * theta) / n_active_pat,
      // which equals -(ll_score_c - (P * theta) / n_active_pat).
      // With cluster_copies, sc is the sum over k identical copies: score one
      // copy and count it k times in the outer products below.
      const double copies = (cluster_copies != nullptr) ? cluster_copies[c] : 1.0;
      const double inv_copies = 1.0 / copies;
      for (int j = 0; j < P; ++j) {
        sc[static_cast<size_t>(j)] =
            sc[static_cast<size_t>(j)] * inv_copies + pen_share[static_cast<size_t>(j)];
      }

      for (int j = 0; j < P; ++j) {
        const double sj = copies * sc[static_cast<size_t>(j)];
        if (sj == 0.0) continue;
        double* col_j = Jloc + static_cast<size_t>(j) * P;
        for (int i = j; i < P; ++i) {
          col_j[i] += sc[static_cast<size_t>(i)] * sj;
        }
      }

      if (do_vrob) {
        std::fill(z_rob.begin(), z_rob.end(), 0.0);
        for (int j = 0; j < P; ++j) {
          const double sj = sc[static_cast<size_t>(j)];
          if (sj == 0.0) continue;
          const double* vj = V_for_rob + static_cast<size_t>(j) * P;
          for (int i = 0; i < P; ++i) {
            z_rob[static_cast<size_t>(i)] += vj[i] * sj;
          }
        }
        for (int j = 0; j < P; ++j) {
          const double zj = copies * z_rob[static_cast<size_t>(j)];
          if (zj == 0.0) continue;
          double* col_j = Vloc + static_cast<size_t>(j) * P;
          for (int i = j; i < P; ++i) {
            col_j[i] += z_rob[static_cast<size_t>(i)] * zj;
          }
        }
      }
    }
  };

  if (n_threads > 1 && n_chunks > 1) {
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(n_threads)
    for (int ch = 0; ch < n_chunks; ++ch) {
      run_chunk(ch);
    }
#else
    for (int ch = 0; ch < n_chunks; ++ch) run_chunk(ch);
#endif
  } else {
    for (int ch = 0; ch < n_chunks; ++ch) run_chunk(ch);
  }

  J_out.assign(static_cast<size_t>(P) * P, 0.0);
  if (do_vrob) {
    V_rob_out->assign(static_cast<size_t>(P) * P, 0.0);
  }
  for (int ch = 0; ch < n_chunks; ++ch) {
    const auto& Jc = J_ch[static_cast<size_t>(ch)];
    for (int j = 0; j < P; ++j) {
      for (int i = j; i < P; ++i) {
        J_out[static_cast<size_t>(j) * P + i] += Jc[static_cast<size_t>(j) * P + i];
      }
    }
    if (do_vrob) {
      const auto& Vc = V_ch[static_cast<size_t>(ch)];
      for (int j = 0; j < P; ++j) {
        for (int i = j; i < P; ++i) {
          (*V_rob_out)[static_cast<size_t>(j) * P + i] += Vc[static_cast<size_t>(j) * P + i];
        }
      }
    }
  }
  for (int j = 0; j < P; ++j) {
    for (int i = j + 1; i < P; ++i) {
      J_out[static_cast<size_t>(i) * P + j] = J_out[static_cast<size_t>(j) * P + i];
      if (do_vrob) {
        (*V_rob_out)[static_cast<size_t>(i) * P + j] = (*V_rob_out)[static_cast<size_t>(j) * P + i];
      }
    }
  }
}

// Compute default intercept-only starting values from empirical state weights.
void compute_default_theta_init(
    const NonpoModel& mod,
    const double* w,
    std::vector<double>& theta) {
  theta.assign(static_cast<size_t>(mod.P_tot), 0.0);
  std::vector<double> cnt(static_cast<size_t>(mod.K), 0.0);
  double wtot = 0.0;
  for (int i = 0; i < mod.n; ++i) {
    const double wi = (w != nullptr) ? w[i] : 1.0;
    if (wi > 0.0) {
      cnt[static_cast<size_t>(mod.y[static_cast<size_t>(i)])] += wi;
      wtot += wi;
    }
  }
  if (mod.n == 0 && mod.paths.has_paths) {
    const auto& pd = mod.paths;
    for (int s = 0; s < pd.m; ++s) {
      const double ws = pd.stretch_weight[static_cast<size_t>(s)];
      if (!(ws > 0.0)) continue;
      const int first = pd.first_step[static_cast<size_t>(s)] - 1;
      const int steps = pd.n_steps[static_cast<size_t>(s)];
      for (int t = 0; t < steps; ++t) {
        const int u = first + t;
        if (pd.lo[static_cast<size_t>(u)] == pd.hi[static_cast<size_t>(u)]) {
          cnt[static_cast<size_t>(pd.lo[static_cast<size_t>(u)] - 1)] += ws;
          wtot += ws;
        }
      }
    }
  }
  for (int k = 0; k < mod.K; ++k) {
    if (cnt[static_cast<size_t>(k)] <= 0.0) {
      cnt[static_cast<size_t>(k)] = 0.5;
      wtot += 0.5;
    }
  }
  std::vector<double> alpha(static_cast<size_t>(mod.M), 0.0);
  double cum_above = 0.0;
  for (int m = mod.M - 1; m >= 0; --m) {
    cum_above += cnt[static_cast<size_t>(m + 1)] / wtot;
    const double c = std::min(1.0 - 1e-6, std::max(1e-6, cum_above));
    alpha[static_cast<size_t>(m)] = std::log(c / (1.0 - c));
  }
  theta[0] = alpha[static_cast<size_t>(mod.k0)];
  for (int g = 0; g < mod.G; ++g) {
    const double gap = std::max(alpha[static_cast<size_t>(g)] - alpha[static_cast<size_t>(g + 1)], 1e-4);
    theta[static_cast<size_t>(1 + mod.p_loc + g)] = std::log(gap);
  }
}

struct InnerResult {
  std::vector<double> theta;
  double ll = 0.0;
  double nll_pen = 0.0;
  std::vector<double> grad;
  std::vector<double> H_nll;
  std::vector<double> H_pen;
  std::vector<double> L_pen;
  double logdet_H_pen = 0.0;
  bool H_pen_pd = false;
  int iter = 0;
  bool converged = false;
  bool fail = false;
};

// Damped Newton-Raphson inner solver with minimal Levenberg-Marquardt ridge
// fallback, log-spacing step cap (|du| <= 3.0), and Armijo backtracking.
InnerResult solve_inner(
    const NonpoModel& mod,
    const double* w,
    const std::vector<double>& sp,
    const std::vector<double>& theta_start,
    const int maxit,
    const double gtol,
    const int n_threads) {
  const int P = mod.P_tot;
  const int p_loc = mod.p_loc;
  const int G = mod.G;
  const int off_d = 1 + p_loc;

  InnerResult res;
  res.theta = theta_start;
  std::vector<double> P_mat;
  assemble_P_mat(mod, sp, P_mat);

  std::vector<double> grad_nll, pen_grad(static_cast<size_t>(P));
  if (!eval_nll_grad_hess(mod, w, res.theta.data(), n_threads, true,
                          res.ll, grad_nll, res.H_nll)) {
    res.fail = true;
    return res;
  }
  double pen_q = eval_penalty_quad_grad(mod, sp, res.theta.data(), pen_grad.data());
  res.nll_pen = -res.ll + pen_q;
  res.grad.resize(static_cast<size_t>(P));
  res.H_pen.resize(static_cast<size_t>(P) * P);
  res.L_pen.resize(static_cast<size_t>(P) * P);

  auto refresh_pen_state = [&]() {
    for (int j = 0; j < P; ++j) {
      res.grad[static_cast<size_t>(j)] = grad_nll[static_cast<size_t>(j)] + pen_grad[static_cast<size_t>(j)];
    }
    for (size_t idx = 0; idx < res.H_pen.size(); ++idx) {
      res.H_pen[idx] = res.H_nll[idx] + P_mat[idx];
    }
  };
  refresh_pen_state();

  auto max_abs = [](const std::vector<double>& v) {
    double mx = 0.0;
    for (const double x : v) {
      const double ax = std::fabs(x);
      if (ax > mx) mx = ax;
    }
    return mx;
  };

  std::vector<double> H_work(static_cast<size_t>(P) * P);
  std::vector<double> step(static_cast<size_t>(P));
  std::vector<double> theta_try(static_cast<size_t>(P));
  std::vector<double> dA_rm;

  for (int it = 0; it < maxit; ++it) {
    const double ginf = max_abs(res.grad);
    if (!std::isfinite(ginf)) {
      res.fail = true;
      return res;
    }
    if (ginf <= gtol) {
      res.converged = true;
      break;
    }

    // Factor H_pen with minimal LM ridge fallback if non-PD or non-descent.
    double max_diag = 1.0;
    for (int j = 0; j < P; ++j) {
      const double dj = std::fabs(res.H_pen[static_cast<size_t>(j) * P + j]);
      if (dj > max_diag) max_diag = dj;
    }
    double ridge = 0.0;
    bool step_ok = false;
    double slope = 0.0;
    for (int try_lm = 0; try_lm < 18; ++try_lm) {
      std::memcpy(H_work.data(), res.H_pen.data(), static_cast<size_t>(P) * P * sizeof(double));
      if (ridge > 0.0) {
        for (int j = 0; j < P; ++j) {
          H_work[static_cast<size_t>(j) * P + j] += ridge;
        }
      }
      double ld = 0.0;
      // Reject machine-zero pivots (~1e-14 * diag) on the unridged try so
      // numerically rank-deficient directions trigger the LM ridge cleanly
      // without blocking genuine Newton steps along curved separation valleys.
      const double rel_tol = (ridge == 0.0) ? 1e-14 : 0.0;
      if (cholesky_lower(H_work.data(), res.L_pen.data(), P, ld, rel_tol, 0.0)) {
        for (int j = 0; j < P; ++j) step[static_cast<size_t>(j)] = -res.grad[static_cast<size_t>(j)];
        cholesky_solve_vec(res.L_pen.data(), P, step.data());
        slope = 0.0;
        for (int j = 0; j < P; ++j) {
          slope += res.grad[static_cast<size_t>(j)] * step[static_cast<size_t>(j)];
        }
        if (std::isfinite(slope) && slope < 0.0) {
          step_ok = true;
          break;
        }
      }
      ridge = (ridge == 0.0) ? (1e-6 * max_diag) : (ridge * 10.0);
    }
    if (!step_ok) {
      // Fall back to steepest descent scaled by max_diag.
      const double inv = 1.0 / max_diag;
      slope = 0.0;
      for (int j = 0; j < P; ++j) {
        step[static_cast<size_t>(j)] = -res.grad[static_cast<size_t>(j)] * inv;
        slope += res.grad[static_cast<size_t>(j)] * step[static_cast<size_t>(j)];
      }
    }

    // Cap log-spacing change |du| <= kMaxDuStep using fast upper bound on Z_npo.
    if (G > 0) {
      double max_du_bound = 0.0;
      build_A_matrix(mod, step.data(), dA_rm);
      for (int g = 0; g < G; ++g) {
        double du_g = std::fabs(step[static_cast<size_t>(off_d + g)]);
        for (int q = 0; q < mod.q_tot; ++q) {
          du_g += std::fabs(dA_rm[static_cast<size_t>(q) * G + g]) *
                  mod.Z_col_max[static_cast<size_t>(q)];
        }
        if (du_g > max_du_bound) max_du_bound = du_g;
      }
      if (max_du_bound > kMaxDuStep) {
        const double sc = kMaxDuStep / max_du_bound;
        for (int j = 0; j < P; ++j) step[static_cast<size_t>(j)] *= sc;
        slope *= sc;
      }
    }
    if (std::fabs(step[0]) > 10.0) {
      const double sc = 10.0 / std::fabs(step[0]);
      for (int j = 0; j < P; ++j) step[static_cast<size_t>(j)] *= sc;
      slope *= sc;
    }

    // Armijo backtracking line search. Only allow a roundoff-scale flat
    // tolerance once the expected directional decrease is itself at float64
    // noise scale so curved-valley overshoots (which increase nll_pen and
    // spike |grad|) are never accepted.
    double alpha_ls = 1.0;
    double nll_try = std::numeric_limits<double>::infinity();
    double ll_try = -std::numeric_limits<double>::infinity();
    bool accepted = false;
    const double nll_scale_ls = 1.0 + std::fabs(res.nll_pen);
    const double tol_flat = 1e-14 * nll_scale_ls;
    for (int ls = 0; ls < 28; ++ls) {
      for (int j = 0; j < P; ++j) {
        const double dj = alpha_ls * step[static_cast<size_t>(j)];
        if (j >= off_d && j < off_d + G && dj > -0.5) {
          // Exact linear-spacing retraction for baseline log-spacings d_g:
          // exp(d_g + log1p(alpha * step_g)) = exp(d_g) * (1 + alpha * step_g)
          // matches the tangent derivative step_g at alpha = 0 while keeping
          // linear-predictor/threshold-spacing relations (such as complete
          // separation rays beta + exp(d_g) = const) exact at full step alpha = 1.
          theta_try[static_cast<size_t>(j)] =
              res.theta[static_cast<size_t>(j)] + std::log1p(dj);
        } else {
          theta_try[static_cast<size_t>(j)] =
              res.theta[static_cast<size_t>(j)] + dj;
        }
      }
      nll_try = eval_nll_only(mod, w, theta_try.data(), sp, n_threads, ll_try);
      if (std::isfinite(nll_try) &&
          (nll_try <= res.nll_pen + 1e-4 * alpha_ls * slope ||
           (-alpha_ls * slope <= tol_flat && nll_try <= res.nll_pen + tol_flat))) {
        accepted = true;
        break;
      }
      alpha_ls *= 0.5;
    }

    const double flat_ginf_tol = std::max(100.0 * gtol, 1e-7);
    if (!accepted) {
      if (ginf <= flat_ginf_tol) {
        res.converged = true;
      }
      break;
    }
    // On a curved complete-separation asymptote (e.g. beta + exp(d) = const),
    // the objective reaches the float64 noise floor while straight tangent
    // steps still require heavy backtracking (alpha_ls < 0.25) and would bump
    // theta off the valley, inflating |grad|. Stop cleanly at the on-valley
    // iterate instead of oscillating until maxit.
    if (ginf <= flat_ginf_tol && alpha_ls < 0.25 &&
        res.nll_pen - nll_try <= 1e-13 * nll_scale_ls) {
      res.converged = true;
      break;
    }

    const double old_nll = res.nll_pen;
    double step_inf = 0.0;
    double theta_inf = 1.0;
    for (int j = 0; j < P; ++j) {
      const double d = std::fabs(theta_try[static_cast<size_t>(j)] - res.theta[static_cast<size_t>(j)]);
      if (d > step_inf) step_inf = d;
      const double at = std::fabs(theta_try[static_cast<size_t>(j)]);
      if (at > theta_inf) theta_inf = at;
    }

    res.theta.swap(theta_try);
    res.iter = it + 1;

    if (!eval_nll_grad_hess(mod, w, res.theta.data(), n_threads, true,
                            res.ll, grad_nll, res.H_nll)) {
      res.fail = true;
      return res;
    }
    pen_q = eval_penalty_quad_grad(mod, sp, res.theta.data(), pen_grad.data());
    res.nll_pen = -res.ll + pen_q;
    refresh_pen_state();

    const double ginf_new = max_abs(res.grad);
    if (ginf_new <= gtol) {
      res.converged = true;
      break;
    }
    if (step_inf <= 1e-11 * theta_inf &&
        std::fabs(old_nll - res.nll_pen) <= 1e-12 * (1.0 + std::fabs(res.nll_pen)) &&
        ginf_new <= 1e-4) {
      res.converged = true;
      break;
    }
  }

  // Final Cholesky of H_pen for logdet and covariance.
  // Under complete separation, H_pen can have a machine-zero eigenvalue
  // (~ 1e-15 down to negative FMA roundoff across x86_64/ARM64). Trigger the
  // spectral check on C = D^-1 H_pen D^-1 well above the floor (pivot < 1e-10
  // vs floor = 1e-12) so (1) the transition into the floor is strictly
  // continuous with zero jump in logdet_H_pen / REML, and (2) legitimate curved
  // separation valleys converging to gtol = 1e-9 (where min_ev(C) ~ 5e-12) are
  // not prematurely floored before reaching the gradient tolerance. Exact
  // Gram-form V_rob and V_hyb guarantee PSD covariances even when V_bayes has
  // condition number up to 1e12.
  double nll_scale = 1.0;
  for (int j = 0; j < P; ++j) {
    const double dj = std::fabs(res.H_nll[static_cast<size_t>(j) * P + j]);
    if (dj > nll_scale) nll_scale = dj;
  }
  constexpr double kCorrEvFloor = 1e-12;
  res.H_pen_pd = cholesky_lower(
      res.H_pen.data(), res.L_pen.data(), P, res.logdet_H_pen,
      1e-10, 1e-14 * nll_scale);
  if (!res.H_pen_pd) {
    std::vector<double> s_diag(static_cast<size_t>(P), 1.0);
    const double diag_floor = 1e-12 * nll_scale;
    for (int j = 0; j < P; ++j) {
      const double dj = res.H_pen[static_cast<size_t>(j) * P + j];
      s_diag[static_cast<size_t>(j)] = std::sqrt((dj > diag_floor) ? dj : diag_floor);
    }
    std::vector<double> C_mat(static_cast<size_t>(P) * P, 0.0);
    for (int j = 0; j < P; ++j) {
      const double inv_sj = 1.0 / s_diag[static_cast<size_t>(j)];
      for (int i = 0; i < P; ++i) {
        const double inv_si = 1.0 / s_diag[static_cast<size_t>(i)];
        C_mat[static_cast<size_t>(j) * P + i] =
            res.H_pen[static_cast<size_t>(j) * P + i] * inv_si * inv_sj;
      }
    }
    std::vector<double> ev, U;
    symmetric_eigen_jacobi(C_mat.data(), P, ev, U);
    std::fill(H_work.begin(), H_work.end(), 0.0);
    for (int m = 0; m < P; ++m) {
      const double dm = (ev[static_cast<size_t>(m)] > kCorrEvFloor)
          ? ev[static_cast<size_t>(m)]
          : kCorrEvFloor;
      const double* um = U.data() + static_cast<size_t>(m) * P;
      for (int j = 0; j < P; ++j) {
        const double dm_uj = dm * um[j];
        for (int i = j; i < P; ++i) {
          H_work[static_cast<size_t>(j) * P + i] += dm_uj * um[i];
        }
      }
    }
    for (int j = 0; j < P; ++j) {
      for (int i = j + 1; i < P; ++i) {
        H_work[static_cast<size_t>(i) * P + j] = H_work[static_cast<size_t>(j) * P + i];
      }
    }
    double logdet_C = 0.0;
    res.H_pen_pd = cholesky_lower(H_work.data(), res.L_pen.data(), P, logdet_C);
    if (res.H_pen_pd) {
      double sum_log_s = 0.0;
      for (int i = 0; i < P; ++i) {
        const double si = s_diag[static_cast<size_t>(i)];
        sum_log_s += std::log(si);
        for (int j = 0; j <= i; ++j) {
          res.L_pen[static_cast<size_t>(j) * P + i] *= si;
        }
      }
      res.logdet_H_pen = logdet_C + 2.0 * sum_log_s;
    }
  }
  return res;
}

struct RemlEval {
  InnerResult inner;
  std::vector<double> V_bayes;
  double reml = std::numeric_limits<double>::infinity();
  double logdet_P = 0.0;
  std::vector<double> tr_Pplus_S;
  std::vector<double> grad_fs;  // Fellner-Schall gradient wrt rho = log(sp)
  std::vector<double> a_fs;     // sp_r * (tr(P^+ S_r) - tr(V S_r))
  std::vector<double> b_fs;     // sp_r * (theta^T S_r theta) / phi
  bool ok = false;
};

RemlEval evaluate_reml(
    const NonpoModel& mod,
    const double* w,
    const std::vector<double>& sp,
    const double phi,
    const std::vector<double>& theta_warm,
    const int maxit,
    const double gtol,
    const int n_threads) {
  RemlEval out;
  out.inner = solve_inner(mod, w, sp, theta_warm, maxit, gtol, n_threads);
  if (out.inner.fail || !out.inner.H_pen_pd) {
    return out;
  }
  if (!eval_penalty_logdet_and_traces(mod, sp, out.logdet_P, out.tr_Pplus_S)) {
    return out;
  }
  const int P = mod.P_tot;
  out.V_bayes.resize(static_cast<size_t>(P) * P);
  cholesky_invert(out.inner.L_pen.data(), P, out.V_bayes.data());

  out.reml = (out.inner.nll_pen / phi) + 0.5 * out.inner.logdet_H_pen - 0.5 * out.logdet_P;
  out.grad_fs.assign(static_cast<size_t>(mod.n_sp), 0.0);
  out.a_fs.assign(static_cast<size_t>(mod.n_sp), 0.0);
  out.b_fs.assign(static_cast<size_t>(mod.n_sp), 0.0);
  for (int r = 0; r < mod.n_sp; ++r) {
    const double lam = sp[static_cast<size_t>(r)];
    const double tr_vs = eval_tr_V_Sr(mod, r, out.V_bayes.data());
    const double tSt = eval_theta_Sr_theta(mod, r, out.inner.theta.data());
    const double ar = std::max(0.0, lam * (out.tr_Pplus_S[static_cast<size_t>(r)] - tr_vs));
    const double br = std::max(0.0, lam * tSt / phi);
    out.a_fs[static_cast<size_t>(r)] = ar;
    out.b_fs[static_cast<size_t>(r)] = br;
    out.grad_fs[static_cast<size_t>(r)] = 0.5 * (br - ar);
  }
  out.ok = std::isfinite(out.reml);
  return out;
}

struct FullFitResult {
  InnerResult inner;
  std::vector<double> sp;
  std::vector<double> V_bayes;
  std::vector<double> J_cluster;
  std::vector<double> V_rob;
  std::vector<double> V_hyb;
  std::vector<double> V_uncond_add;
  std::vector<double> edf_diag;
  double reml = NA_REAL;
  double phi = 1.0;
  int iter_inner_total = 0;
  int iter_outer = 0;
  bool converged = false;
  bool fail = false;
};

// Optimize free smoothing parameters for fixed dispersion phi using
// warm-started Fellner-Schall updates followed by damped BFGS polish on
// V_REML(rho; phi) if overlapping penalties haven't converged tightly.
void optimize_reml_for_phi(
    const NonpoModel& mod,
    const double* w,
    const std::vector<int>& free_idx,
    const double phi,
    const int maxit,
    const double inner_gtol,
    const int max_outer,
    const double reml_tol,
    const int n_threads,
    std::vector<double>& sp,
    RemlEval& cur,
    int& iter_outer_acc,
    int& iter_inner_acc,
    bool& outer_conv) {
  const int R = static_cast<int>(free_idx.size());
  outer_conv = false;
  if (R == 0 || max_outer <= 0) {
    outer_conv = true;
    return;
  }

  std::vector<double> rho(static_cast<size_t>(mod.n_sp), 0.0);
  for (int r = 0; r < mod.n_sp; ++r) {
    rho[static_cast<size_t>(r)] = std::log(std::max(sp[static_cast<size_t>(r)], 1e-12));
  }

  // Phase 1: Warm-started Fellner-Schall with monotone REML safeguard.
  auto fs_stationary = [&](const RemlEval& ev_s, const std::vector<double>& r_vec) -> bool {
    for (int k = 0; k < R; ++k) {
      const int r = free_idx[static_cast<size_t>(k)];
      const double gr = ev_s.grad_fs[static_cast<size_t>(r)];
      const double ar = ev_s.a_fs[static_cast<size_t>(r)];
      const double br = ev_s.b_fs[static_cast<size_t>(r)];
      const double rr = r_vec[static_cast<size_t>(r)];
      if (rr <= kRhoMin + 1e-5 && gr >= 0.0) continue;
      if (rr >= kRhoMax - 1e-5 && gr <= 0.0) continue;
      // Already completely shrunk to null/PO (EDF < 2e-3) on flat upper plateau.
      if (ar <= 2e-3 && (gr <= 0.0 || br <= 2e-3)) continue;
      if (std::fabs(gr) > std::max(reml_tol, 1e-4)) return false;
    }
    return true;
  };

  const int max_fs = std::min(15, max_outer);
  int used_outer = 0;
  bool fs_stalled = false;
  for (int ot = 0; ot < max_fs; ++ot) {
    if (fs_stationary(cur, rho)) {
      outer_conv = true;
      break;
    }

    std::vector<double> d_rho(static_cast<size_t>(R), 0.0);
    double max_step = 0.0;
    for (int k = 0; k < R; ++k) {
      const int r = free_idx[static_cast<size_t>(k)];
      const double ar = cur.a_fs[static_cast<size_t>(r)];
      const double br = cur.b_fs[static_cast<size_t>(r)];
      double dr = 0.0;
      if (ar <= 2e-3 && (cur.grad_fs[static_cast<size_t>(r)] <= 0.0 || br <= 2e-3)) {
        dr = 0.0;
      } else if (ar > 1e-10 && br > 1e-12) {
        dr = std::log(ar / br);
      } else if (ar > 1e-10 && br <= 1e-12) {
        dr = 4.0;
      } else {
        dr = 0.0;
      }
      dr = std::max(-4.0, std::min(4.0, dr));
      const double r_new = std::max(kRhoMin, std::min(kRhoMax, rho[static_cast<size_t>(r)] + dr));
      dr = r_new - rho[static_cast<size_t>(r)];
      d_rho[static_cast<size_t>(k)] = dr;
      if (std::fabs(dr) > max_step) max_step = std::fabs(dr);
    }

    if (max_step <= reml_tol) {
      outer_conv = true;
      break;
    }

    double alpha_s = 1.0;
    bool accepted = false;
    RemlEval cand;
    std::vector<double> sp_try = sp;
    std::vector<double> rho_try = rho;
    // Only try full and half FS step before handing off to exact-FD BFGS,
    // avoiding wasted line searches when grad_fs differs slightly from exact
    // REML gradient near the optimum.
    for (int ls = 0; ls < 3; ++ls) {
      for (int k = 0; k < R; ++k) {
        const int r = free_idx[static_cast<size_t>(k)];
        rho_try[static_cast<size_t>(r)] =
            std::max(kRhoMin, std::min(kRhoMax, rho[static_cast<size_t>(r)] + alpha_s * d_rho[static_cast<size_t>(k)]));
        sp_try[static_cast<size_t>(r)] = std::exp(rho_try[static_cast<size_t>(r)]);
      }
      cand = evaluate_reml(mod, w, sp_try, phi, cur.inner.theta, maxit, inner_gtol, n_threads);
      iter_inner_acc += cand.inner.iter;
      if (cand.ok && cand.reml <= cur.reml + 1e-9 * (1.0 + std::fabs(cur.reml))) {
        accepted = true;
        break;
      }
      alpha_s *= 0.5;
    }
    ++used_outer;
    ++iter_outer_acc;

    if (!accepted) {
      fs_stalled = true;
      break;
    }

    const double reml_diff = std::fabs(cur.reml - cand.reml);
    const double reml_scale = 1.0 + std::fabs(cur.reml);
    rho.swap(rho_try);
    sp.swap(sp_try);
    cur = std::move(cand);

    if ((alpha_s * max_step <= reml_tol || fs_stationary(cur, rho) ||
         (reml_diff <= 1e-7 * reml_scale && alpha_s * max_step <= 5e-2)) &&
        reml_diff <= std::max(reml_tol, 1e-5) * reml_scale) {
      outer_conv = true;
      break;
    }
  }

  // Phase 2: Damped BFGS polish. Uses exact 1-sided FD REML gradient directly
  // when Fellner-Schall stalled on the O(1/n) dH/drho gap, or free grad_fs
  // when Phase 1 hit max_fs on an overlapping 2D valley.
  if (!outer_conv && used_outer < max_outer) {
    auto extract_fs_grad = [&](const RemlEval& ev_s, std::vector<double>& g_out) {
      g_out.assign(static_cast<size_t>(R), 0.0);
      for (int k = 0; k < R; ++k) {
        g_out[static_cast<size_t>(k)] = ev_s.grad_fs[static_cast<size_t>(free_idx[static_cast<size_t>(k)])];
      }
    };

    auto eval_fd_reml_grad = [&](const std::vector<double>& r_vec,
                                 const double base_reml,
                                 const std::vector<double>& th_base,
                                 std::vector<double>& g_out) {
      g_out.assign(static_cast<size_t>(R), 0.0);
      constexpr double h = 1e-4;
      // Fixed sp keep their exact values: rho holds log(max(sp, 1e-12)), so
      // rebuilding them from rho would turn a fixed sp = 0 into 1e-12.
      std::vector<double> sp_p = sp;
      for (int k = 0; k < R; ++k) {
        const int r = free_idx[static_cast<size_t>(k)];
        sp_p[static_cast<size_t>(r)] = std::exp(r_vec[static_cast<size_t>(r)]);
      }
      for (int k = 0; k < R; ++k) {
        const int r = free_idx[static_cast<size_t>(k)];
        // Skip FD on already-shrunk null components on flat plateau.
        if (cur.a_fs[static_cast<size_t>(r)] <= 2e-3 &&
            (cur.grad_fs[static_cast<size_t>(r)] <= 0.0 || cur.b_fs[static_cast<size_t>(r)] <= 2e-3)) {
          continue;
        }
        const double r0 = r_vec[static_cast<size_t>(r)];
        const double step_h = (r0 + h <= kRhoMax) ? h : -h;
        sp_p[static_cast<size_t>(r)] = std::exp(r0 + step_h);
        auto ep = evaluate_reml(mod, w, sp_p, phi, th_base, maxit, inner_gtol, n_threads);
        iter_inner_acc += ep.inner.iter;
        sp_p[static_cast<size_t>(r)] = std::exp(r0);
        if (ep.ok) {
          g_out[static_cast<size_t>(k)] = (ep.reml - base_reml) / step_h;
        }
      }
    };

    std::vector<double> B_inv(static_cast<size_t>(R) * R, 0.0);
    for (int k = 0; k < R; ++k) B_inv[static_cast<size_t>(k) * R + k] = 1.0;

    bool use_fd = fs_stalled;
    std::vector<double> g_cur;
    if (use_fd) {
      eval_fd_reml_grad(rho, cur.reml, cur.inner.theta, g_cur);
    } else {
      extract_fs_grad(cur, g_cur);
    }

    auto is_null_plateau = [&](const int r, const double gk) -> bool {
      return (cur.a_fs[static_cast<size_t>(r)] <= 2e-3 &&
              (gk <= 0.0 || cur.b_fs[static_cast<size_t>(r)] <= 2e-3));
    };

    for (; used_outer < max_outer; ++used_outer) {
      double pg_inf = 0.0;
      for (int k = 0; k < R; ++k) {
        const int r = free_idx[static_cast<size_t>(k)];
        double gk = g_cur[static_cast<size_t>(k)];
        if ((rho[static_cast<size_t>(r)] <= kRhoMin + 1e-5 && gk >= 0.0) ||
            (rho[static_cast<size_t>(r)] >= kRhoMax - 1e-5 && gk <= 0.0) ||
            is_null_plateau(r, gk)) {
          gk = 0.0;
        }
        if (std::fabs(gk) > pg_inf) pg_inf = std::fabs(gk);
      }
      if (pg_inf <= std::max(reml_tol, 1e-4)) {
        outer_conv = true;
        break;
      }

      std::vector<double> d_rho(static_cast<size_t>(R), 0.0);
      double slope = 0.0;
      for (int k = 0; k < R; ++k) {
        double s = 0.0;
        for (int j = 0; j < R; ++j) s -= B_inv[static_cast<size_t>(j) * R + k] * g_cur[static_cast<size_t>(j)];
        const int r = free_idx[static_cast<size_t>(k)];
        if ((rho[static_cast<size_t>(r)] <= kRhoMin + 1e-5 && s < 0.0) ||
            (rho[static_cast<size_t>(r)] >= kRhoMax - 1e-5 && s > 0.0) ||
            is_null_plateau(r, g_cur[static_cast<size_t>(k)])) {
          s = 0.0;
        }
        d_rho[static_cast<size_t>(k)] = s;
        slope += g_cur[static_cast<size_t>(k)] * s;
      }
      if (!(slope < 0.0)) {
        std::fill(B_inv.begin(), B_inv.end(), 0.0);
        slope = 0.0;
        for (int k = 0; k < R; ++k) {
          B_inv[static_cast<size_t>(k) * R + k] = 1.0;
          const int r = free_idx[static_cast<size_t>(k)];
          double s = -g_cur[static_cast<size_t>(k)];
          if ((rho[static_cast<size_t>(r)] <= kRhoMin + 1e-5 && s < 0.0) ||
              (rho[static_cast<size_t>(r)] >= kRhoMax - 1e-5 && s > 0.0) ||
              is_null_plateau(r, g_cur[static_cast<size_t>(k)])) {
            s = 0.0;
          }
          d_rho[static_cast<size_t>(k)] = s;
          slope += g_cur[static_cast<size_t>(k)] * s;
        }
      }
      double max_d = 0.0;
      for (int k = 0; k < R; ++k) {
        if (std::fabs(d_rho[static_cast<size_t>(k)]) > max_d) {
          max_d = std::fabs(d_rho[static_cast<size_t>(k)]);
        }
      }
      if (max_d <= 1e-12) {
        outer_conv = true;
        break;
      }
      if (max_d > 3.0) {
        const double sc = 3.0 / max_d;
        for (int k = 0; k < R; ++k) d_rho[static_cast<size_t>(k)] *= sc;
        slope *= sc;
      }

      double alpha_s = 1.0;
      bool accepted = false;
      RemlEval cand;
      std::vector<double> rho_try = rho;
      std::vector<double> sp_try = sp;
      for (int ls = 0; ls < 8; ++ls) {
        for (int k = 0; k < R; ++k) {
          const int r = free_idx[static_cast<size_t>(k)];
          rho_try[static_cast<size_t>(r)] =
              std::max(kRhoMin, std::min(kRhoMax, rho[static_cast<size_t>(r)] + alpha_s * d_rho[static_cast<size_t>(k)]));
          sp_try[static_cast<size_t>(r)] = std::exp(rho_try[static_cast<size_t>(r)]);
        }
        cand = evaluate_reml(mod, w, sp_try, phi, cur.inner.theta, maxit, inner_gtol, n_threads);
        iter_inner_acc += cand.inner.iter;
        if (cand.ok && cand.reml <= cur.reml + 1e-4 * alpha_s * slope) {
          accepted = true;
          break;
        }
        alpha_s *= 0.5;
      }
      ++iter_outer_acc;
      if (!accepted) {
        if (!use_fd) {
          // Escalate once to finite-difference exact REML gradient.
          use_fd = true;
          std::fill(B_inv.begin(), B_inv.end(), 0.0);
          for (int k = 0; k < R; ++k) B_inv[static_cast<size_t>(k) * R + k] = 1.0;
          eval_fd_reml_grad(rho, cur.reml, cur.inner.theta, g_cur);
          continue;
        }
        // Line search on exact FD gradient could not decrease V_REML even at
        // step 2^-7: already at numerical minimum of V_REML.
        outer_conv = true;
        break;
      }

      std::vector<double> s_vec(static_cast<size_t>(R));
      double max_s = 0.0;
      for (int k = 0; k < R; ++k) {
        const int r = free_idx[static_cast<size_t>(k)];
        s_vec[static_cast<size_t>(k)] = rho_try[static_cast<size_t>(r)] - rho[static_cast<size_t>(r)];
        if (std::fabs(s_vec[static_cast<size_t>(k)]) > max_s) {
          max_s = std::fabs(s_vec[static_cast<size_t>(k)]);
        }
      }
      const double reml_diff = std::fabs(cur.reml - cand.reml);
      const double reml_scale = 1.0 + std::fabs(cur.reml);

      rho.swap(rho_try);
      sp.swap(sp_try);
      cur = std::move(cand);

      if ((max_s <= reml_tol || reml_diff <= 1e-7 * reml_scale) &&
          reml_diff <= reml_tol * reml_scale) {
        outer_conv = true;
        break;
      }

      std::vector<double> g_new;
      if (use_fd) {
        eval_fd_reml_grad(rho, cur.reml, cur.inner.theta, g_new);
      } else {
        extract_fs_grad(cur, g_new);
      }
      std::vector<double> y_vec(static_cast<size_t>(R));
      double sy = 0.0;
      for (int k = 0; k < R; ++k) {
        y_vec[static_cast<size_t>(k)] = g_new[static_cast<size_t>(k)] - g_cur[static_cast<size_t>(k)];
        sy += s_vec[static_cast<size_t>(k)] * y_vec[static_cast<size_t>(k)];
      }
      if (sy > 1e-12) {
        std::vector<double> Hy(static_cast<size_t>(R), 0.0);
        double yHy = 0.0;
        for (int i = 0; i < R; ++i) {
          for (int j = 0; j < R; ++j) Hy[static_cast<size_t>(i)] += B_inv[static_cast<size_t>(j) * R + i] * y_vec[static_cast<size_t>(j)];
          yHy += y_vec[static_cast<size_t>(i)] * Hy[static_cast<size_t>(i)];
        }
        const double inv_sy = 1.0 / sy;
        const double fac = (sy + yHy) * inv_sy * inv_sy;
        for (int j = 0; j < R; ++j) {
          for (int i = 0; i < R; ++i) {
            B_inv[static_cast<size_t>(j) * R + i] +=
                fac * s_vec[static_cast<size_t>(i)] * s_vec[static_cast<size_t>(j)] -
                inv_sy * (Hy[static_cast<size_t>(i)] * s_vec[static_cast<size_t>(j)] +
                          s_vec[static_cast<size_t>(i)] * Hy[static_cast<size_t>(j)]);
          }
        }
      }
      g_cur.swap(g_new);
    }
  }
}

// Compute Wood (2016) unconditional covariance correction V_uncond_add [P x P].
void compute_wood_uncond_vcov(
    const NonpoModel& mod,
    const double* w,
    const std::vector<int>& free_idx,
    const std::vector<double>& sp,
    const double phi,
    const std::vector<double>& theta_hat,
    const std::vector<double>& V_bayes,
    const int maxit,
    const double gtol,
    const int n_threads,
    std::vector<double>& V_uncond_add) {
  const int P = mod.P_tot;
  const int R = static_cast<int>(free_idx.size());
  V_uncond_add.assign(static_cast<size_t>(P) * P, 0.0);
  if (R == 0) return;

  // 1. Exact analytic Jacobian J_rho[:, k] = d theta_hat / d rho_k = -V_bayes * (sp_r * S_r * theta_hat).
  std::vector<double> J_rho(static_cast<size_t>(P) * R, 0.0);
  std::vector<double> tmp(static_cast<size_t>(P));
  for (int k = 0; k < R; ++k) {
    const int r = free_idx[static_cast<size_t>(k)];
    const double lam = sp[static_cast<size_t>(r)];
    const auto& blk = mod.S_blocks[static_cast<size_t>(r)];
    std::fill(tmp.begin(), tmp.end(), 0.0);
    for (int ci = 0; ci < blk.m; ++ci) {
      const int gi = blk.idx[static_cast<size_t>(ci)];
      double s = 0.0;
      for (int cj = 0; cj < blk.m; ++cj) {
        s += blk.S[static_cast<size_t>(cj) * blk.m + ci] *
             theta_hat[static_cast<size_t>(blk.idx[static_cast<size_t>(cj)])];
      }
      tmp[static_cast<size_t>(gi)] = lam * s;
    }
    double* jk = J_rho.data() + static_cast<size_t>(k) * P;
    for (int i = 0; i < P; ++i) {
      double s = 0.0;
      for (int j = 0; j < P; ++j) {
        if (tmp[static_cast<size_t>(j)] != 0.0) {
          s -= V_bayes[static_cast<size_t>(j) * P + i] * tmp[static_cast<size_t>(j)];
        }
      }
      jk[i] = s;
    }
  }

  // 2. Outer REML Hessian H_rho [R x R] via central finite differences of
  //    grad_fs(rho) using 2 * R warm-started inner solves.
  std::vector<double> H_rho(static_cast<size_t>(R) * R, 0.0);
  const double fd_gtol = std::min(gtol, 1e-8);
  constexpr double h = 1e-3;
  std::vector<double> sp_try = sp;
  for (int k = 0; k < R; ++k) {
    const int r = free_idx[static_cast<size_t>(k)];
    const double r0 = std::log(std::max(sp[static_cast<size_t>(r)], 1e-12));
    const double rp = std::min(kRhoMax, r0 + h);
    const double rm = std::max(kRhoMin, r0 - h);
    if (rp - rm < 1e-7) {
      H_rho[static_cast<size_t>(k) * R + k] = 1.0;
      continue;
    }
    sp_try[static_cast<size_t>(r)] = std::exp(rp);
    auto ep = evaluate_reml(mod, w, sp_try, phi, theta_hat, maxit, fd_gtol, n_threads);
    sp_try[static_cast<size_t>(r)] = std::exp(rm);
    auto em = evaluate_reml(mod, w, sp_try, phi, theta_hat, maxit, fd_gtol, n_threads);
    sp_try[static_cast<size_t>(r)] = sp[static_cast<size_t>(r)];
    if (ep.ok && em.ok) {
      const double inv_2h = 1.0 / (rp - rm);
      for (int s = 0; s < R; ++s) {
        const int rs = free_idx[static_cast<size_t>(s)];
        H_rho[static_cast<size_t>(k) * R + s] =
            (ep.grad_fs[static_cast<size_t>(rs)] - em.grad_fs[static_cast<size_t>(rs)]) * inv_2h;
      }
    } else {
      H_rho[static_cast<size_t>(k) * R + k] = 1.0;
    }
  }

  // Symmetrize H_rho and invert via Wood (2016) eigenvalue regularization
  // (floor = max(0.05, 1e-4 * d_max)) so flat REML plateaus stay well-behaved.
  for (int j = 0; j < R; ++j) {
    for (int i = j + 1; i < R; ++i) {
      const double avg = 0.5 * (H_rho[static_cast<size_t>(j) * R + i] +
                                H_rho[static_cast<size_t>(i) * R + j]);
      H_rho[static_cast<size_t>(j) * R + i] = avg;
      H_rho[static_cast<size_t>(i) * R + j] = avg;
    }
  }
  std::vector<double> ev, U;
  symmetric_eigen_jacobi(H_rho.data(), R, ev, U);
  const double d_max = (R > 0 && ev[0] > 0.0) ? ev[0] : 1.0;
  const double d_floor = std::max(0.05, 1e-4 * d_max);
  std::vector<double> V_rho(static_cast<size_t>(R) * R, 0.0);
  for (int m = 0; m < R; ++m) {
    const double dm = std::max(ev[static_cast<size_t>(m)], d_floor);
    const double inv_d = 1.0 / dm;
    const double* um = U.data() + static_cast<size_t>(m) * R;
    for (int j = 0; j < R; ++j) {
      for (int i = 0; i < R; ++i) {
        V_rho[static_cast<size_t>(j) * R + i] += inv_d * um[i] * um[j];
      }
    }
  }

  // V_uncond_add = J_rho * V_rho * J_rho^T.
  std::vector<double> JV(static_cast<size_t>(P) * R, 0.0);
  for (int s = 0; s < R; ++s) {
    double* jvs = JV.data() + static_cast<size_t>(s) * P;
    for (int k = 0; k < R; ++k) {
      const double vr = V_rho[static_cast<size_t>(s) * R + k];
      const double* jk = J_rho.data() + static_cast<size_t>(k) * P;
      for (int i = 0; i < P; ++i) jvs[i] += jk[i] * vr;
    }
  }
  for (int j = 0; j < P; ++j) {
    for (int i = j; i < P; ++i) {
      double s = 0.0;
      for (int k = 0; k < R; ++k) {
        s += JV[static_cast<size_t>(k) * P + i] * J_rho[static_cast<size_t>(k) * P + j];
      }
      V_uncond_add[static_cast<size_t>(j) * P + i] = s;
      V_uncond_add[static_cast<size_t>(i) * P + j] = s;
    }
  }
}

// Accumulate V * P_mat * V onto out [P x P] col-major in exact PSD Gram form:
// for each penalty block S_r = sum_k d_k u_k u_k^T (d_k > 0), adds
// sum_k (sp_r * d_k) * (V * u_k)(V * u_k)^T so V_hyb = V_rob + V P V stays
// strictly PSD with zero cancellation even under complete separation.
void add_penalty_sandwich_psd(
    const NonpoModel& mod,
    const std::vector<double>& sp,
    const double* V,
    std::vector<double>& out) {
  const int P = mod.P_tot;
  std::vector<double> vu(static_cast<size_t>(P));
  for (int r = 0; r < mod.n_sp; ++r) {
    const double lam = sp[static_cast<size_t>(r)];
    if (!(lam > 0.0)) continue;
    const auto& blk = mod.S_blocks[static_cast<size_t>(r)];
    const int m = blk.m;
    if (m <= 0) continue;
    std::vector<double> ev, U;
    symmetric_eigen_jacobi(blk.S.data(), m, ev, U);
    for (int k = 0; k < m; ++k) {
      const double dk = ev[static_cast<size_t>(k)];
      if (!(dk > 0.0)) continue;
      const double w_k = lam * dk;
      const double* uk = U.data() + static_cast<size_t>(k) * m;
      std::fill(vu.begin(), vu.end(), 0.0);
      for (int c = 0; c < m; ++c) {
        const double uck = uk[c];
        if (uck == 0.0) continue;
        const int gj = blk.idx[static_cast<size_t>(c)];
        const double* vj = V + static_cast<size_t>(gj) * P;
        for (int i = 0; i < P; ++i) vu[static_cast<size_t>(i)] += vj[i] * uck;
      }
      for (int j = 0; j < P; ++j) {
        const double w_vj = w_k * vu[static_cast<size_t>(j)];
        if (w_vj == 0.0) continue;
        for (int i = j; i < P; ++i) {
          out[static_cast<size_t>(j) * P + i] += w_vj * vu[static_cast<size_t>(i)];
        }
      }
    }
  }
  for (int j = 0; j < P; ++j) {
    for (int i = j + 1; i < P; ++i) {
      out[static_cast<size_t>(i) * P + j] = out[static_cast<size_t>(j) * P + i];
    }
  }
}

// End-to-end single-fit routine shared by cpp_mostr_nonpo_fit and
// cpp_mostr_nonpo_bootstrap_batch.
FullFitResult fit_nonpo_core(
    const NonpoModel& mod,
    const double* w,
    const std::vector<double>& sp_init,
    const std::vector<unsigned char>& sp_fixed,
    const bool use_quasi_reml,
    const std::vector<double>& theta_init,
    const int maxit,
    const double gtol,
    const int max_outer,
    const double reml_tol,
    const bool compute_vcov,
    const bool compute_uncond_vcov,
    const int n_threads,
    const double* cluster_copies = nullptr) {
  const int P = mod.P_tot;
  FullFitResult out;
  out.sp = sp_init;
  out.phi = 1.0;

  std::vector<double> theta0 = theta_init;
  if (static_cast<int>(theta0.size()) != P) {
    compute_default_theta_init(mod, w, theta0);
  }

  std::vector<int> free_idx;
  for (int r = 0; r < mod.n_sp; ++r) {
    if (!sp_fixed[static_cast<size_t>(r)]) free_idx.push_back(r);
  }

  const bool do_reml = (!free_idx.empty() && max_outer > 0);
  const double inner_gtol = do_reml ? std::min(gtol, 1e-8) : gtol;

  if (!do_reml) {
    out.inner = solve_inner(mod, w, out.sp, theta0, maxit, inner_gtol, n_threads);
    out.iter_inner_total = out.inner.iter;
    out.converged = out.inner.converged && !out.inner.fail;
    out.fail = out.inner.fail;
    if (out.fail) return out;
    if (out.inner.H_pen_pd) {
      out.V_bayes.resize(static_cast<size_t>(P) * P);
      cholesky_invert(out.inner.L_pen.data(), P, out.V_bayes.data());
      if (mod.n_sp > 0) {
        double ldP = 0.0;
        std::vector<double> trP;
        if (eval_penalty_logdet_and_traces(mod, out.sp, ldP, trP)) {
          out.reml = out.inner.nll_pen + 0.5 * out.inner.logdet_H_pen - 0.5 * ldP;
        }
      }
    }
  } else {
    RemlEval cur = evaluate_reml(mod, w, out.sp, 1.0, theta0, maxit, inner_gtol, n_threads);
    out.iter_inner_total += cur.inner.iter;
    if (!cur.ok) {
      out.fail = true;
      out.inner = std::move(cur.inner);
      return out;
    }

    bool outer_conv = false;
    optimize_reml_for_phi(
        mod, w, free_idx, 1.0, maxit, inner_gtol, max_outer, reml_tol, n_threads,
        out.sp, cur, out.iter_outer, out.iter_inner_total, outer_conv);

    // Quasi-REML clustering protection when multiple likelihood terms share pat_id.
    if (use_quasi_reml && mod.has_pat && mod.n_pat < mod.n_likelihood_terms) {
      auto estimate_phi = [&](const RemlEval& ev_state, std::vector<double>& J_tmp) -> double {
        eval_J_cluster(mod, w, ev_state.inner.theta.data(), out.sp, n_threads, J_tmp,
                       nullptr, nullptr, cluster_copies);
        double tr_VJ = 0.0;
        double tr_VH = 0.0;
        for (int j = 0; j < P; ++j) {
          for (int i = 0; i < P; ++i) {
            const double vij = ev_state.V_bayes[static_cast<size_t>(j) * P + i];
            tr_VJ += vij * J_tmp[static_cast<size_t>(j) * P + i];
            tr_VH += vij * ev_state.inner.H_nll[static_cast<size_t>(j) * P + i];
          }
        }
        const double edf = std::max(tr_VH, 1.0);
        const double raw = tr_VJ / edf;
        if (!std::isfinite(raw) || raw <= 1.0) return 1.0;
        return std::min(raw, 100.0);
      };

      std::vector<double> J_tmp;
      double phi_hat = estimate_phi(cur, J_tmp);
      if (phi_hat > 1.02) {
        out.phi = phi_hat;
        // Re-evaluate REML at phi = phi_hat and re-optimize sp (up to 2 passes).
        for (int pass = 0; pass < 2; ++pass) {
          cur = evaluate_reml(mod, w, out.sp, out.phi, cur.inner.theta, maxit, inner_gtol, n_threads);
          out.iter_inner_total += cur.inner.iter;
          if (!cur.ok) break;
          optimize_reml_for_phi(
              mod, w, free_idx, out.phi, maxit, inner_gtol, max_outer, reml_tol, n_threads,
              out.sp, cur, out.iter_outer, out.iter_inner_total, outer_conv);
          if (pass == 0) {
            const double phi_new = estimate_phi(cur, J_tmp);
            if (std::fabs(phi_new - out.phi) / out.phi <= 0.05) {
              break;
            }
            out.phi = phi_new;
          }
        }
      }
    }

    out.inner = std::move(cur.inner);
    out.V_bayes = std::move(cur.V_bayes);
    out.reml = cur.reml;
    out.converged = out.inner.converged && outer_conv && !out.inner.fail;
    out.fail = out.inner.fail;
  }

  // Per-parameter EDF diagonal: diag(V_bayes * H_nll).
  out.edf_diag.assign(static_cast<size_t>(P), 0.0);
  if (!out.V_bayes.empty()) {
    for (int i = 0; i < P; ++i) {
      double s = 0.0;
      for (int k = 0; k < P; ++k) {
        s += out.V_bayes[static_cast<size_t>(k) * P + i] *
             out.inner.H_nll[static_cast<size_t>(i) * P + k];
      }
      out.edf_diag[static_cast<size_t>(i)] = s;
    }
  }

  if (compute_vcov && !out.V_bayes.empty()) {
    // Compute J_cluster and Gram-form V_rob = sum_c (V_bayes sc_c)(V_bayes sc_c)^T
    // together so V_rob is guaranteed PSD even under complete separation.
    eval_J_cluster(mod, w, out.inner.theta.data(), out.sp, n_threads,
                   out.J_cluster, out.V_bayes.data(), &out.V_rob, cluster_copies);

    // V_hyb = V_bayes * (J_cluster + P_mat) * V_bayes
    //       = V_rob + V_bayes * P_mat * V_bayes (exact & guaranteed PSD!).
    out.V_hyb = out.V_rob;
    add_penalty_sandwich_psd(mod, out.sp, out.V_bayes.data(), out.V_hyb);

    if (compute_uncond_vcov && do_reml) {
      compute_wood_uncond_vcov(
          mod, w, free_idx, out.sp, out.phi, out.inner.theta, out.V_bayes,
          maxit, inner_gtol, n_threads, out.V_uncond_add);
    } else {
      out.V_uncond_add.assign(static_cast<size_t>(P) * P, 0.0);
    }
  }

  return out;
}

writable::doubles_matrix<> vec_to_r_matrix(
    const std::vector<double>& v,
    const int nr,
    const int nc) {
  writable::doubles_matrix<> mat(nr, nc);
  if (nr > 0 && nc > 0 && !v.empty()) {
    std::memcpy(REAL(static_cast<SEXP>(mat)), v.data(),
                static_cast<size_t>(nr) * nc * sizeof(double));
  }
  return mat;
}

writable::doubles vec_to_r_doubles(const std::vector<double>& v) {
  writable::doubles out(static_cast<R_xlen_t>(v.size()));
  if (!v.empty()) {
    std::memcpy(REAL(static_cast<SEXP>(out)), v.data(),
                v.size() * sizeof(double));
  }
  return out;
}

}  // namespace

[[cpp11::register]] list cpp_mostr_nonpo_fit(
    doubles_matrix<> X_loc,
    doubles_matrix<> Z_npo,
    integers y,
    int K,
    int kmid,
    doubles weights,
    integers pat_id,
    integers term_z_start,
    integers term_z_len,
    list term_B_list,
    list S_list,
    doubles sp_init,
    logicals sp_fixed_mask,
    bool use_quasi_reml,
    doubles theta_init,
    int maxit,
    double gtol,
    int max_outer,
    double reml_tol,
    bool compute_vcov,
    bool compute_uncond_vcov,
    int n_threads) {
  NonpoModel mod;
  build_model(X_loc, Z_npo, y, K, kmid, pat_id,
              term_z_start, term_z_len, term_B_list, S_list, mod);

  if (weights.size() != 0 && weights.size() != mod.n) {
    cpp11::stop("weights length must be 0 or nrow(X_loc).");
  }
  std::vector<double> w_vec;
  const double* w_ptr = nullptr;
  if (weights.size() == mod.n) {
    w_vec.resize(static_cast<size_t>(mod.n));
    for (int i = 0; i < mod.n; ++i) {
      const double wi = weights[i];
      if (!std::isfinite(wi) || wi < 0.0) {
        cpp11::stop("weights must be finite and non-negative.");
      }
      w_vec[static_cast<size_t>(i)] = wi;
    }
    w_ptr = w_vec.data();
  }

  if (sp_init.size() != mod.n_sp || sp_fixed_mask.size() != mod.n_sp) {
    cpp11::stop("sp_init and sp_fixed_mask lengths must equal length(S_list).");
  }
  std::vector<double> sp_v(static_cast<size_t>(mod.n_sp));
  std::vector<unsigned char> sp_fix(static_cast<size_t>(mod.n_sp));
  for (int r = 0; r < mod.n_sp; ++r) {
    const double sr = sp_init[r];
    if (!std::isfinite(sr) || sr < 0.0) {
      cpp11::stop("sp_init entries must be finite and non-negative.");
    }
    sp_v[static_cast<size_t>(r)] = sr;
    sp_fix[static_cast<size_t>(r)] = (sp_fixed_mask[r] == TRUE) ? 1 : 0;
  }

  std::vector<double> th_init;
  if (theta_init.size() > 0) {
    if (theta_init.size() != mod.P_tot) {
      cpp11::stop("theta_init length must be 0 or P_tot.");
    }
    th_init.resize(static_cast<size_t>(mod.P_tot));
    for (int j = 0; j < mod.P_tot; ++j) th_init[static_cast<size_t>(j)] = theta_init[j];
  }

  const int eff_threads = (n_threads > 1) ? n_threads : 1;
  FullFitResult res = fit_nonpo_core(
      mod, w_ptr, sp_v, sp_fix, use_quasi_reml, th_init,
      maxit, gtol, max_outer, reml_tol, compute_vcov, compute_uncond_vcov,
      eff_threads);

  const int P = mod.P_tot;
  const int vc_dim = (compute_vcov && !res.V_bayes.empty()) ? P : 0;

  return writable::list({
    "theta"_nm = vec_to_r_doubles(res.inner.theta),
    "ll"_nm = res.inner.ll,
    "nll_pen"_nm = res.inner.nll_pen,
    "reml"_nm = res.reml,
    "grad"_nm = vec_to_r_doubles(res.inner.grad),
    "H_nll"_nm = vec_to_r_matrix(res.inner.H_nll, res.inner.H_nll.empty() ? 0 : P, res.inner.H_nll.empty() ? 0 : P),
    "H_pen"_nm = vec_to_r_matrix(res.inner.H_pen, res.inner.H_pen.empty() ? 0 : P, res.inner.H_pen.empty() ? 0 : P),
    "J_cluster"_nm = vec_to_r_matrix(res.J_cluster, vc_dim, vc_dim),
    "V_bayes"_nm = vec_to_r_matrix(res.V_bayes, res.V_bayes.empty() ? 0 : P, res.V_bayes.empty() ? 0 : P),
    "V_rob"_nm = vec_to_r_matrix(res.V_rob, vc_dim, vc_dim),
    "V_hyb"_nm = vec_to_r_matrix(res.V_hyb, vc_dim, vc_dim),
    "V_uncond_add"_nm = vec_to_r_matrix(res.V_uncond_add, vc_dim, vc_dim),
    "sp"_nm = vec_to_r_doubles(res.sp),
    "phi"_nm = res.phi,
    "edf_diag"_nm = vec_to_r_doubles(res.edf_diag),
    "iter_inner"_nm = res.iter_inner_total,
    "iter_outer"_nm = res.iter_outer,
    "converged"_nm = res.converged,
    "fail"_nm = res.fail
  });
}

// pat_copies: for an ordinary bootstrap, the n_pat x B matrix of how many
// times each patient was drawn (pat_weights may be rescaled by normwt, so it
// cannot stand in for the counts); a 0-column matrix for genuine weights
// (fractional weighted bootstrap). Quasi-REML then scores each drawn copy as
// its own cluster, as an R refit of the materialised resample does.
[[cpp11::register]] list cpp_mostr_nonpo_bootstrap_batch(
    doubles_matrix<> X_loc,
    doubles_matrix<> Z_npo,
    integers y,
    int K,
    int kmid,
    doubles orig_weights,
    integers row_pat_idx,
    doubles_matrix<> pat_weights,
    doubles_matrix<> pat_copies,
    logicals skip_draws,
    integers term_z_start,
    integers term_z_len,
    list term_B_list,
    list S_list,
    doubles sp_init,
    logicals sp_fixed_mask,
    bool use_quasi_reml,
    bool refit_sp,
    doubles theta_init,
    int maxit,
    double gtol,
    int max_outer,
    double reml_tol,
    int n_threads) {
  NonpoModel mod;
  build_model(X_loc, Z_npo, y, K, kmid, row_pat_idx,
              term_z_start, term_z_len, term_B_list, S_list, mod);

  const int n = mod.n;
  const int P = mod.P_tot;
  const int B = pat_weights.ncol();
  const int n_pat_w = pat_weights.nrow();
  if (row_pat_idx.size() != n) {
    cpp11::stop("row_pat_idx length must equal nrow(X_loc).");
  }
  if (mod.n_pat > n_pat_w) {
    cpp11::stop("row_pat_idx exceeds nrow(pat_weights).");
  }
  if (skip_draws.size() != B) {
    cpp11::stop("skip_draws length must equal ncol(pat_weights).");
  }
  const bool has_copies = pat_copies.ncol() > 0;
  if (has_copies && (pat_copies.ncol() != B || pat_copies.nrow() != n_pat_w)) {
    cpp11::stop("pat_copies must have no columns or the dimensions of pat_weights.");
  }
  if (orig_weights.size() != 0 && orig_weights.size() != n) {
    cpp11::stop("orig_weights length must be 0 or nrow(X_loc).");
  }
  if (sp_init.size() != mod.n_sp || sp_fixed_mask.size() != mod.n_sp) {
    cpp11::stop("sp_init and sp_fixed_mask lengths must equal length(S_list).");
  }

  std::vector<double> orig_w(static_cast<size_t>(n), 1.0);
  if (orig_weights.size() == n) {
    for (int i = 0; i < n; ++i) orig_w[static_cast<size_t>(i)] = orig_weights[i];
  }
  std::vector<int> rpat(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) rpat[static_cast<size_t>(i)] = row_pat_idx[i];

  std::vector<double> sp_v(static_cast<size_t>(mod.n_sp));
  std::vector<unsigned char> sp_fix(static_cast<size_t>(mod.n_sp));
  for (int r = 0; r < mod.n_sp; ++r) {
    sp_v[static_cast<size_t>(r)] = sp_init[r];
    sp_fix[static_cast<size_t>(r)] = (!refit_sp || sp_fixed_mask[r] == TRUE) ? 1 : 0;
  }

  std::vector<double> th_init;
  if (theta_init.size() == P) {
    th_init.resize(static_cast<size_t>(P));
    for (int j = 0; j < P; ++j) th_init[static_cast<size_t>(j)] = theta_init[j];
  }

  std::vector<unsigned char> skip_vec(static_cast<size_t>(B), 0);
  for (int b = 0; b < B; ++b) {
    skip_vec[static_cast<size_t>(b)] = (skip_draws[b] == TRUE) ? 1 : 0;
  }

  const double* pw_ptr = (n_pat_w > 0 && B > 0) ? REAL(static_cast<SEXP>(pat_weights)) : nullptr;
  const double* pc_ptr = (has_copies && n_pat_w > 0) ? REAL(static_cast<SEXP>(pat_copies)) : nullptr;

  writable::doubles_matrix<> theta_mat(P, B);
  writable::doubles_matrix<> sp_mat(mod.n_sp, B);
  writable::logicals conv_out(B);
  writable::integers status_out(B);

  double* th_out_ptr = (P > 0 && B > 0) ? REAL(static_cast<SEXP>(theta_mat)) : nullptr;
  double* sp_out_ptr = (mod.n_sp > 0 && B > 0) ? REAL(static_cast<SEXP>(sp_mat)) : nullptr;
  int* conv_ptr = LOGICAL(static_cast<SEXP>(conv_out));
  int* stat_ptr = INTEGER(static_cast<SEXP>(status_out));

  auto run_draw = [&](const int b) {
    double* th_col = (th_out_ptr != nullptr) ? (th_out_ptr + static_cast<R_xlen_t>(b) * P) : nullptr;
    double* sp_col = (sp_out_ptr != nullptr) ? (sp_out_ptr + static_cast<R_xlen_t>(b) * mod.n_sp) : nullptr;

    auto mark_na = [&]() {
      if (th_col != nullptr) {
        for (int j = 0; j < P; ++j) th_col[j] = NA_REAL;
      }
      if (sp_col != nullptr) {
        for (int r = 0; r < mod.n_sp; ++r) sp_col[r] = NA_REAL;
      }
    };

    if (skip_vec[static_cast<size_t>(b)]) {
      mark_na();
      conv_ptr[b] = FALSE;
      stat_ptr[b] = 1;  // skipped
      return;
    }

    const double* pw_col = pw_ptr + static_cast<R_xlen_t>(b) * n_pat_w;
    std::vector<double> w_draw(static_cast<size_t>(n));
    std::vector<double> state_w(static_cast<size_t>(K), 0.0);
    for (int i = 0; i < n; ++i) {
      const double wi = orig_w[static_cast<size_t>(i)] * pw_col[rpat[static_cast<size_t>(i)]];
      w_draw[static_cast<size_t>(i)] = wi;
      if (wi > 0.0) {
        state_w[static_cast<size_t>(mod.y[static_cast<size_t>(i)])] += wi;
      }
    }

    for (int k = 0; k < K; ++k) {
      if (!(state_w[static_cast<size_t>(k)] > 0.0)) {
        mark_na();
        conv_ptr[b] = FALSE;
        stat_ptr[b] = 2;  // dropped_state
        return;
      }
    }

    // Inside each draw, run strictly 1-threaded to avoid nested OpenMP
    // and guarantee 0.0e+00 bit-exactness between n_threads = 1 and > 1.
    FullFitResult res = fit_nonpo_core(
        mod, w_draw.data(), sp_v, sp_fix,
        refit_sp ? use_quasi_reml : false,
        th_init, maxit, gtol, refit_sp ? max_outer : 0, reml_tol,
        false, false, 1,
        pc_ptr != nullptr ? pc_ptr + static_cast<R_xlen_t>(b) * n_pat_w : nullptr);

    if (res.fail || static_cast<int>(res.inner.theta.size()) != P) {
      mark_na();
      conv_ptr[b] = FALSE;
      stat_ptr[b] = 3;  // fail
      return;
    }
    bool all_fin = true;
    for (int j = 0; j < P; ++j) {
      if (!std::isfinite(res.inner.theta[static_cast<size_t>(j)])) {
        all_fin = false;
        break;
      }
    }
    if (!all_fin) {
      mark_na();
      conv_ptr[b] = FALSE;
      stat_ptr[b] = 3;
      return;
    }

    if (th_col != nullptr) {
      std::memcpy(th_col, res.inner.theta.data(), static_cast<size_t>(P) * sizeof(double));
    }
    if (sp_col != nullptr) {
      std::memcpy(sp_col, res.sp.data(), static_cast<size_t>(mod.n_sp) * sizeof(double));
    }
    conv_ptr[b] = res.converged ? TRUE : FALSE;
    stat_ptr[b] = res.converged ? 0 : 3;
  };

  if (n_threads > 1 && B > 1) {
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 1) num_threads(n_threads)
    for (int b = 0; b < B; ++b) {
      run_draw(b);
    }
#else
    for (int b = 0; b < B; ++b) run_draw(b);
#endif
  } else {
    for (int b = 0; b < B; ++b) {
      run_draw(b);
    }
  }

  return writable::list({
    "theta_mat"_nm = theta_mat,
    "sp_mat"_nm = sp_mat,
    "converged"_nm = conv_out,
    "status"_nm = status_out
  });
}

// Direct evaluator for NonpoModel with optional intermittent-missingness
// stretches (allows nrow(X_loc) == 0 whenever path_data has m > 0 stretches).
[[cpp11::register]] list cpp_mostr_nonpo_path_eval(
    doubles_matrix<> X_loc,
    doubles_matrix<> Z_npo,
    integers y,
    int K,
    int kmid,
    doubles weights,
    integers pat_id,
    integers term_z_start,
    integers term_z_len,
    list term_B_list,
    list S_list,
    doubles sp,
    list path_data,
    doubles theta,
    bool need_hess,
    bool compute_J_cluster,
    int n_threads) {
  NonpoModel mod;
  build_model(X_loc, Z_npo, y, K, kmid, pat_id,
              term_z_start, term_z_len, term_B_list, S_list, mod, true);
  build_path_data(path_data, mod);

  if (weights.size() != 0 && weights.size() != mod.n) {
    cpp11::stop("weights length must be 0 or nrow(X_loc).");
  }
  std::vector<double> w_vec;
  const double* w_ptr = nullptr;
  if (weights.size() == mod.n && mod.n > 0) {
    w_vec.resize(static_cast<size_t>(mod.n));
    for (int i = 0; i < mod.n; ++i) {
      const double wi = weights[i];
      if (!std::isfinite(wi) || wi < 0.0) cpp11::stop("weights must be finite and non-negative.");
      w_vec[static_cast<size_t>(i)] = wi;
    }
    w_ptr = w_vec.data();
  }

  if (sp.size() != mod.n_sp) {
    cpp11::stop("sp length must equal length(S_list).");
  }
  std::vector<double> sp_v(static_cast<size_t>(mod.n_sp));
  for (int r = 0; r < mod.n_sp; ++r) sp_v[static_cast<size_t>(r)] = sp[r];

  if (theta.size() != mod.P_tot) {
    cpp11::stop("theta length must equal P_tot.");
  }
  std::vector<double> th_v(static_cast<size_t>(mod.P_tot));
  for (int j = 0; j < mod.P_tot; ++j) th_v[static_cast<size_t>(j)] = theta[j];

  const int eff_threads = (n_threads > 1) ? n_threads : 1;
  double ll = 0.0;
  std::vector<double> grad_nll, H_nll;
  const bool ok = eval_nll_grad_hess(
      mod, w_ptr, th_v.data(), eff_threads, need_hess, ll, grad_nll, H_nll);

  std::vector<double> pen_grad(static_cast<size_t>(mod.P_tot), 0.0);
  const double pen_q = eval_penalty_quad_grad(mod, sp_v, th_v.data(), pen_grad.data());
  std::vector<double> grad_pen(static_cast<size_t>(mod.P_tot), 0.0);
  for (int j = 0; j < mod.P_tot; ++j) {
    grad_pen[static_cast<size_t>(j)] =
        (ok ? grad_nll[static_cast<size_t>(j)] : NA_REAL) + pen_grad[static_cast<size_t>(j)];
  }
  const double nll_pen = ok ? (-ll + pen_q) : std::numeric_limits<double>::infinity();

  std::vector<double> J_cluster;
  if (compute_J_cluster && ok) {
    eval_J_cluster(mod, w_ptr, th_v.data(), sp_v, eff_threads, J_cluster);
  }

  const int P = mod.P_tot;
  return writable::list({
    "ok"_nm = ok,
    "ll"_nm = ll,
    "nll_pen"_nm = nll_pen,
    "grad_nll"_nm = vec_to_r_doubles(grad_nll),
    "grad_pen"_nm = vec_to_r_doubles(grad_pen),
    "H_nll"_nm = vec_to_r_matrix(H_nll, (ok && need_hess) ? P : 0, (ok && need_hess) ? P : 0),
    "J_cluster"_nm = vec_to_r_matrix(J_cluster, (ok && compute_J_cluster) ? P : 0, (ok && compute_J_cluster) ? P : 0)
  });
}

// Companion REML + damped-Newton fitter for NonpoModel with intermittent-
// missingness stretches. Shares fit_nonpo_core() verbatim with complete-data
// cpp_mostr_nonpo_fit() while allowing nrow(X_loc) == 0 when m > 0.
[[cpp11::register]] list cpp_mostr_nonpo_path_fit(
    doubles_matrix<> X_loc,
    doubles_matrix<> Z_npo,
    integers y,
    int K,
    int kmid,
    doubles weights,
    integers pat_id,
    integers term_z_start,
    integers term_z_len,
    list term_B_list,
    list S_list,
    doubles sp_init,
    logicals sp_fixed_mask,
    bool use_quasi_reml,
    doubles theta_init,
    int maxit,
    double gtol,
    int max_outer,
    double reml_tol,
    bool compute_vcov,
    bool compute_uncond_vcov,
    list path_data,
    int n_threads) {
  NonpoModel mod;
  build_model(X_loc, Z_npo, y, K, kmid, pat_id,
              term_z_start, term_z_len, term_B_list, S_list, mod, true);
  build_path_data(path_data, mod);

  if (weights.size() != 0 && weights.size() != mod.n) {
    cpp11::stop("weights length must be 0 or nrow(X_loc).");
  }
  std::vector<double> w_vec;
  const double* w_ptr = nullptr;
  if (weights.size() == mod.n && mod.n > 0) {
    w_vec.resize(static_cast<size_t>(mod.n));
    for (int i = 0; i < mod.n; ++i) {
      const double wi = weights[i];
      if (!std::isfinite(wi) || wi < 0.0) {
        cpp11::stop("weights must be finite and non-negative.");
      }
      w_vec[static_cast<size_t>(i)] = wi;
    }
    w_ptr = w_vec.data();
  }

  if (sp_init.size() != mod.n_sp || sp_fixed_mask.size() != mod.n_sp) {
    cpp11::stop("sp_init and sp_fixed_mask lengths must equal length(S_list).");
  }
  std::vector<double> sp_v(static_cast<size_t>(mod.n_sp));
  std::vector<unsigned char> sp_fix(static_cast<size_t>(mod.n_sp));
  for (int r = 0; r < mod.n_sp; ++r) {
    const double sr = sp_init[r];
    if (!std::isfinite(sr) || sr < 0.0) {
      cpp11::stop("sp_init entries must be finite and non-negative.");
    }
    sp_v[static_cast<size_t>(r)] = sr;
    sp_fix[static_cast<size_t>(r)] = (sp_fixed_mask[r] == TRUE) ? 1 : 0;
  }

  std::vector<double> th_init;
  if (theta_init.size() > 0) {
    if (theta_init.size() != mod.P_tot) {
      cpp11::stop("theta_init length must be 0 or P_tot.");
    }
    th_init.resize(static_cast<size_t>(mod.P_tot));
    for (int j = 0; j < mod.P_tot; ++j) th_init[static_cast<size_t>(j)] = theta_init[j];
  }

  const int eff_threads = (n_threads > 1) ? n_threads : 1;
  FullFitResult res = fit_nonpo_core(
      mod, w_ptr, sp_v, sp_fix, use_quasi_reml, th_init,
      maxit, gtol, max_outer, reml_tol, compute_vcov, compute_uncond_vcov,
      eff_threads);

  const int P = mod.P_tot;
  const int vc_dim = (compute_vcov && !res.V_bayes.empty()) ? P : 0;

  return writable::list({
    "theta"_nm = vec_to_r_doubles(res.inner.theta),
    "ll"_nm = res.inner.ll,
    "nll_pen"_nm = res.inner.nll_pen,
    "reml"_nm = res.reml,
    "grad"_nm = vec_to_r_doubles(res.inner.grad),
    "H_nll"_nm = vec_to_r_matrix(res.inner.H_nll, res.inner.H_nll.empty() ? 0 : P, res.inner.H_nll.empty() ? 0 : P),
    "H_pen"_nm = vec_to_r_matrix(res.inner.H_pen, res.inner.H_pen.empty() ? 0 : P, res.inner.H_pen.empty() ? 0 : P),
    "J_cluster"_nm = vec_to_r_matrix(res.J_cluster, vc_dim, vc_dim),
    "V_bayes"_nm = vec_to_r_matrix(res.V_bayes, res.V_bayes.empty() ? 0 : P, res.V_bayes.empty() ? 0 : P),
    "V_rob"_nm = vec_to_r_matrix(res.V_rob, vc_dim, vc_dim),
    "V_hyb"_nm = vec_to_r_matrix(res.V_hyb, vc_dim, vc_dim),
    "V_uncond_add"_nm = vec_to_r_matrix(res.V_uncond_add, vc_dim, vc_dim),
    "sp"_nm = vec_to_r_doubles(res.sp),
    "phi"_nm = res.phi,
    "edf_diag"_nm = vec_to_r_doubles(res.edf_diag),
    "iter_inner"_nm = res.iter_inner_total,
    "iter_outer"_nm = res.iter_outer,
    "converged"_nm = res.converged,
    "fail"_nm = res.fail
  });
}
