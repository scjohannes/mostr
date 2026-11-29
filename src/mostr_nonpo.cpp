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
bool cholesky_lower(
    const double* A,
    double* L,
    const int n,
    double& logdet_out) {
  logdet_out = 0.0;
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < j; ++i) {
      L[static_cast<size_t>(j) * n + i] = 0.0;
    }
    double sum = A[static_cast<size_t>(j) * n + j];
    for (int k = 0; k < j; ++k) {
      const double ljk = L[static_cast<size_t>(k) * n + j];
      sum -= ljk * ljk;
    }
    if (!(sum > 0.0) || !std::isfinite(sum)) {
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

struct NonpoModel {
  int n = 0;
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
    NonpoModel& mod) {
  const int n = X_loc.nrow();
  const int p_loc = X_loc.ncol();
  const int q_tot = Z_npo.ncol();
  if (n < 1) cpp11::stop("X_loc must have at least 1 row.");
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
bool eval_penalty_logdet_and_traces(
    const NonpoModel& mod,
    const std::vector<double>& sp,
    double& logdet_P_out,
    std::vector<double>& tr_Pplus_S) {
  logdet_P_out = 0.0;
  tr_Pplus_S.assign(static_cast<size_t>(mod.n_sp), 0.0);

  for (const auto& comp : mod.components) {
    const int rk = comp.rank;
    if (rk == 0) continue;
    if (comp.sp_ids.size() == 1) {
      const int r = comp.sp_ids[0];
      const double lam = sp[static_cast<size_t>(r)];
      if (!(lam > 0.0)) return false;
      logdet_P_out += static_cast<double>(rk) * std::log(lam) + comp.single_logdet;
      tr_Pplus_S[static_cast<size_t>(r)] = static_cast<double>(rk) / lam;
      continue;
    }

    std::vector<double> P_proj(static_cast<size_t>(rk) * rk, 0.0);
    for (size_t k = 0; k < comp.sp_ids.size(); ++k) {
      const double lam = sp[static_cast<size_t>(comp.sp_ids[k])];
      if (!(lam > 0.0)) return false;
      const auto& ps = comp.proj_S[k];
      for (size_t idx = 0; idx < P_proj.size(); ++idx) {
        P_proj[idx] += lam * ps[idx];
      }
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

  double ll = 0.0;
  for (int ch = 0; ch < n_chunks; ++ch) {
    if (bad_chunks[static_cast<size_t>(ch)]) {
      ll_out = -std::numeric_limits<double>::infinity();
      return std::numeric_limits<double>::infinity();
    }
    ll += ll_chunks[static_cast<size_t>(ch)];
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
  double ll = 0.0;
  grad_nll.assign(static_cast<size_t>(P), 0.0);
  std::vector<double> guZ_tot(static_cast<size_t>(G) * q_tot, 0.0);
  std::vector<double> dsum_tot(need_hess ? static_cast<size_t>(G) : 0, 0.0);
  std::vector<double> dz_tot(need_hess ? static_cast<size_t>(G) * q_tot : 0, 0.0);
  std::vector<double> dQ_tot(need_hess ? static_cast<size_t>(G) * q2_sz : 0, 0.0);
  if (need_hess) H_nll.assign(static_cast<size_t>(P) * P, 0.0);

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

  ll_out = ll;
  return true;
}

// Compute patient-clustered score outer product J_cluster [P x P] (col-major),
// subtracting (P * theta) / n_active_clusters from each represented cluster's
// log-likelihood score so penalized cluster scores sum to 0 (matching robcov_orm).
void eval_J_cluster(
    const NonpoModel& mod,
    const double* w,
    const double* theta,
    const std::vector<double>& sp,
    const int n_threads,
    std::vector<double>& J_out) {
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

  // Count represented clusters (at least one positive-weight row).
  int n_active_pat = 0;
  std::vector<unsigned char> pat_active(static_cast<size_t>(n_pat), 0);
  for (int c = 0; c < n_pat; ++c) {
    const int p0 = mod.pat_ptr[static_cast<size_t>(c)];
    const int p1 = mod.pat_ptr[static_cast<size_t>(c + 1)];
    for (int k = p0; k < p1; ++k) {
      const int i = mod.pat_rows[static_cast<size_t>(k)];
      if (w == nullptr || w[i] != 0.0) {
        pat_active[static_cast<size_t>(c)] = 1;
        ++n_active_pat;
        break;
      }
    }
  }

  std::vector<double> pen_share(static_cast<size_t>(P), 0.0);
  if (n_active_pat > 0) {
    const double inv_nc = 1.0 / static_cast<double>(n_active_pat);
    for (int j = 0; j < P; ++j) pen_share[static_cast<size_t>(j)] = pen_grad[static_cast<size_t>(j)] * inv_nc;
  }

  const int n_chunks = (n_pat >= 256) ? 16 : 1;
  std::vector<std::vector<double>> J_ch(static_cast<size_t>(n_chunks));
  for (int ch = 0; ch < n_chunks; ++ch) {
    J_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(P) * P, 0.0);
  }

  auto run_chunk = [&](const int ch) {
    const int c0 = static_cast<int>((static_cast<long long>(ch) * n_pat) / n_chunks);
    const int c1 = static_cast<int>((static_cast<long long>(ch + 1) * n_pat) / n_chunks);
    double* Jloc = J_ch[static_cast<size_t>(ch)].data();
    std::vector<double> u_buf(static_cast<size_t>(std::max(G, 1)));
    std::vector<double> d_buf(static_cast<size_t>(std::max(G, 1)));
    std::vector<double> sc(static_cast<size_t>(P));
    std::vector<double> guZ(static_cast<size_t>(G) * q_tot);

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
      for (int j = 0; j < P; ++j) {
        sc[static_cast<size_t>(j)] += pen_share[static_cast<size_t>(j)];
      }

      for (int j = 0; j < P; ++j) {
        const double sj = sc[static_cast<size_t>(j)];
        if (sj == 0.0) continue;
        double* col_j = Jloc + static_cast<size_t>(j) * P;
        for (int i = j; i < P; ++i) {
          col_j[i] += sc[static_cast<size_t>(i)] * sj;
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
  for (int ch = 0; ch < n_chunks; ++ch) {
    const auto& Jc = J_ch[static_cast<size_t>(ch)];
    for (int j = 0; j < P; ++j) {
      for (int i = j; i < P; ++i) {
        J_out[static_cast<size_t>(j) * P + i] += Jc[static_cast<size_t>(j) * P + i];
      }
    }
  }
  for (int j = 0; j < P; ++j) {
    for (int i = j + 1; i < P; ++i) {
      J_out[static_cast<size_t>(i) * P + j] = J_out[static_cast<size_t>(j) * P + i];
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
      if (cholesky_lower(H_work.data(), res.L_pen.data(), P, ld)) {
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

    // Armijo backtracking line search.
    double alpha_ls = 1.0;
    double nll_try = std::numeric_limits<double>::infinity();
    double ll_try = -std::numeric_limits<double>::infinity();
    bool accepted = false;
    const double tol_flat = 1e-12 * (1.0 + std::fabs(res.nll_pen));
    for (int ls = 0; ls < 28; ++ls) {
      for (int j = 0; j < P; ++j) {
        theta_try[static_cast<size_t>(j)] = res.theta[static_cast<size_t>(j)] +
                                            alpha_ls * step[static_cast<size_t>(j)];
      }
      nll_try = eval_nll_only(mod, w, theta_try.data(), sp, n_threads, ll_try);
      if (std::isfinite(nll_try) &&
          (nll_try <= res.nll_pen + 1e-4 * alpha_ls * slope ||
           nll_try <= res.nll_pen + tol_flat)) {
        accepted = true;
        break;
      }
      alpha_ls *= 0.5;
    }

    if (!accepted) {
      if (ginf <= 100.0 * gtol) {
        res.converged = true;
      }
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
  res.H_pen_pd = cholesky_lower(res.H_pen.data(), res.L_pen.data(), P, res.logdet_H_pen);
  if (!res.H_pen_pd) {
    // Try tiny jitter so V_bayes / REML logdet remain finite if borderline singular.
    double max_diag = 1.0;
    for (int j = 0; j < P; ++j) {
      const double dj = std::fabs(res.H_pen[static_cast<size_t>(j) * P + j]);
      if (dj > max_diag) max_diag = dj;
    }
    double jitter = 1e-10 * max_diag;
    for (int t = 0; t < 12 && !res.H_pen_pd; ++t) {
      std::memcpy(H_work.data(), res.H_pen.data(), static_cast<size_t>(P) * P * sizeof(double));
      for (int j = 0; j < P; ++j) H_work[static_cast<size_t>(j) * P + j] += jitter;
      res.H_pen_pd = cholesky_lower(H_work.data(), res.L_pen.data(), P, res.logdet_H_pen);
      jitter *= 10.0;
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
      std::vector<double> sp_p(static_cast<size_t>(mod.n_sp));
      for (int r = 0; r < mod.n_sp; ++r) sp_p[static_cast<size_t>(r)] = std::exp(r_vec[static_cast<size_t>(r)]);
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

// Compute symmetric sandwich product V * M * V [P x P] col-major.
void compute_sandwich(
    const double* V,
    const double* M,
    const int P,
    std::vector<double>& out) {
  std::vector<double> VM(static_cast<size_t>(P) * P, 0.0);
  for (int j = 0; j < P; ++j) {
    const double* mj = M + static_cast<size_t>(j) * P;
    double* vmj = VM.data() + static_cast<size_t>(j) * P;
    for (int k = 0; k < P; ++k) {
      const double mkj = mj[k];
      if (mkj == 0.0) continue;
      const double* vk = V + static_cast<size_t>(k) * P;
      for (int i = 0; i < P; ++i) vmj[i] += vk[i] * mkj;
    }
  }
  out.assign(static_cast<size_t>(P) * P, 0.0);
  for (int j = 0; j < P; ++j) {
    const double* vj = V + static_cast<size_t>(j) * P;
    for (int i = j; i < P; ++i) {
      double s = 0.0;
      for (int k = 0; k < P; ++k) {
        s += VM[static_cast<size_t>(k) * P + i] * vj[k];
      }
      out[static_cast<size_t>(j) * P + i] = s;
      out[static_cast<size_t>(i) * P + j] = s;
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
    const int n_threads) {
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

    // Quasi-REML clustering protection when multiple rows share pat_id.
    if (use_quasi_reml && mod.has_pat && mod.n_pat < mod.n) {
      auto estimate_phi = [&](const RemlEval& ev_state, std::vector<double>& J_tmp) -> double {
        eval_J_cluster(mod, w, ev_state.inner.theta.data(), out.sp, n_threads, J_tmp);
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
    eval_J_cluster(mod, w, out.inner.theta.data(), out.sp, n_threads, out.J_cluster);
    compute_sandwich(out.V_bayes.data(), out.J_cluster.data(), P, out.V_rob);

    // V_hyb = V_bayes + V_bayes * (J_cluster - H_nll) * V_bayes
    //       = V_bayes * (J_cluster + P_mat) * V_bayes (exact & guaranteed PSD!).
    std::vector<double> P_mat;
    assemble_P_mat(mod, out.sp, P_mat);
    std::vector<double> JP(static_cast<size_t>(P) * P);
    for (size_t idx = 0; idx < JP.size(); ++idx) {
      JP[idx] = out.J_cluster[idx] + P_mat[idx];
    }
    compute_sandwich(out.V_bayes.data(), JP.data(), P, out.V_hyb);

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

[[cpp11::register]] list cpp_mostr_nonpo_bootstrap_batch(
    doubles_matrix<> X_loc,
    doubles_matrix<> Z_npo,
    integers y,
    int K,
    int kmid,
    doubles orig_weights,
    integers row_pat_idx,
    doubles_matrix<> pat_weights,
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
        false, false, 1);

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
