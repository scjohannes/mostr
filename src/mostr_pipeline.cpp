#include <cpp11.hpp>
#include <R_ext/Utils.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

using namespace cpp11;

namespace {

inline double plogis_lower(double x) {
  if (x >= 0.0) {
    return 1.0 / (1.0 + std::exp(-x));
  }
  const double e = std::exp(x);
  return e / (1.0 + e);
}

inline double plogis_upper(double x) {
  return plogis_lower(-x);
}

// In-place Cholesky factorization of symmetric positive-definite p x p matrix
// stored in column-major order (only lower triangle read/written).
// Returns true on success, false if non-positive pivot encountered.
bool cholesky_factor(std::vector<double>& L, int p) {
  for (int j = 0; j < p; ++j) {
    double sum = L[j + static_cast<size_t>(j) * p];
    for (int k = 0; k < j; ++k) {
      const double v = L[j + static_cast<size_t>(k) * p];
      sum -= v * v;
    }
    if (!(sum > 0.0) || !std::isfinite(sum)) {
      return false;
    }
    const double diag = std::sqrt(sum);
    L[j + static_cast<size_t>(j) * p] = diag;
    const double inv_diag = 1.0 / diag;
    for (int i = j + 1; i < p; ++i) {
      double s = L[i + static_cast<size_t>(j) * p];
      for (int k = 0; k < j; ++k) {
        s -= L[i + static_cast<size_t>(k) * p] * L[j + static_cast<size_t>(k) * p];
      }
      L[i + static_cast<size_t>(j) * p] = s * inv_diag;
    }
  }
  return true;
}

// Compute full symmetric inverse from lower-triangular Cholesky factor L (p x p).
void cholesky_invert(const std::vector<double>& L, int p, std::vector<double>& inv) {
  inv.assign(static_cast<size_t>(p) * p, 0.0);
  // First compute L^{-1} in lower triangle of inv
  for (int j = 0; j < p; ++j) {
    inv[j + static_cast<size_t>(j) * p] = 1.0 / L[j + static_cast<size_t>(j) * p];
    for (int i = j + 1; i < p; ++i) {
      double s = 0.0;
      for (int k = j; k < i; ++k) {
        s -= L[i + static_cast<size_t>(k) * p] * inv[k + static_cast<size_t>(j) * p];
      }
      inv[i + static_cast<size_t>(j) * p] = s / L[i + static_cast<size_t>(i) * p];
    }
  }
  // Then A^{-1} = L^{-T} L^{-1}
  std::vector<double> out(static_cast<size_t>(p) * p, 0.0);
  for (int j = 0; j < p; ++j) {
    for (int i = j; i < p; ++i) {
      double s = 0.0;
      for (int k = i; k < p; ++k) {
        s += inv[k + static_cast<size_t>(i) * p] * inv[k + static_cast<size_t>(j) * p];
      }
      out[i + static_cast<size_t>(j) * p] = s;
      out[j + static_cast<size_t>(i) * p] = s;
    }
  }
  inv.swap(out);
}

// Symmetric tridiagonal LDL^T factorization of k x k SPD matrix A with diagonal d0
// and sub/super-diagonal e0 (length k - 1).
bool tridiag_ldlt(
    const double* d0,
    const double* e0,
    int k,
    std::vector<double>& d,
    std::vector<double>& l) {
  d.resize(k);
  l.resize(k > 1 ? k - 1 : 0);
  if (k == 0) return true;
  if (!(d0[0] > 0.0) || !std::isfinite(d0[0])) return false;
  d[0] = d0[0];
  for (int i = 1; i < k; ++i) {
    const double li = e0[i - 1] / d[i - 1];
    l[i - 1] = li;
    const double di = d0[i] - li * li * d[i - 1];
    if (!(di > 0.0) || !std::isfinite(di)) return false;
    d[i] = di;
  }
  return true;
}

inline void tridiag_ldlt_solve_inplace(
    const std::vector<double>& d,
    const std::vector<double>& l,
    int k,
    double* x) {
  for (int i = 1; i < k; ++i) {
    x[i] -= l[i - 1] * x[i - 1];
  }
  for (int i = 0; i < k; ++i) {
    x[i] /= d[i];
  }
  for (int i = k - 2; i >= 0; --i) {
    x[i] -= l[i] * x[i + 1];
  }
}

inline uint64_t double_bits(double v) {
  if (v == 0.0) v = 0.0; // normalize -0.0 to +0.0
  uint64_t u = 0;
  std::memcpy(&u, &v, sizeof(double));
  return u;
}

inline uint64_t mix64(uint64_t h) {
  h ^= h >> 33;
  h *= 0xff51afd7ed558ccdULL;
  h ^= h >> 33;
  h *= 0xc4ceb9fe1a85ec53ULL;
  h ^= h >> 33;
  return h;
}

} // namespace

// Fused C++ proportional-odds score + cluster aggregation kernel.
// Never materializes n x M eta or d_eta matrices.
// Preserves exact log-space / algebraic stability for extreme outliers (issue #48).
// When n_clusters > 0: returns G x (M + p) cluster-summed score matrix (rows with
//   cluster_idx[i] == 0 or weight == 0 are skipped after checking cut-points).
// When n_clusters == 0: returns n x (M + p) row-level score matrix.
[[cpp11::register]]
list cpp_mostr_scores(
    doubles_matrix<> X,
    integers y_idx,
    doubles alpha,
    doubles beta,
    doubles weights,
    integers cluster_idx,
    int n_clusters) {
  const int n = X.nrow();
  const int p = X.ncol();
  const int M = static_cast<int>(alpha.size());
  const bool has_weights = weights.size() > 0;
  const bool clustered = n_clusters > 0;

  if (y_idx.size() != n) {
    cpp11::stop("y_idx length must match nrow(X).");
  }
  if (static_cast<int>(beta.size()) != p) {
    cpp11::stop("beta length must match ncol(X).");
  }
  if (has_weights && weights.size() != n) {
    cpp11::stop("weights length must match nrow(X).");
  }
  if (clustered && cluster_idx.size() != n) {
    cpp11::stop("cluster_idx length must match nrow(X).");
  }
  if (clustered) {
    // The slope pass below writes to row cluster_idx[i] - 1 of the
    // n_clusters-row output for every positive index, so an index above
    // n_clusters would write past the end of the score matrix.
    const int* ci_ptr = INTEGER(SEXP(cluster_idx));
    for (int i = 0; i < n; ++i) {
      const int ci = ci_ptr[i];
      if (ci != NA_INTEGER && ci > n_clusters) {
        cpp11::stop("cluster_idx values must not exceed n_clusters.");
      }
    }
  }

  const double* X_ptr = REAL(SEXP(X));
  const int* y_ptr = INTEGER(SEXP(y_idx));
  const double* a_ptr = REAL(SEXP(alpha));
  const double* b_ptr = REAL(SEXP(beta));
  const double* w_ptr = has_weights ? REAL(SEXP(weights)) : nullptr;
  const int* c_ptr = clustered ? INTEGER(SEXP(cluster_idx)) : nullptr;

  // Precompute r_gap[k] = exp(-gap) / (1 - exp(-gap)) for k = 1..M-1
  std::vector<double> r_gap(M, 0.0);
  std::vector<bool> gap_crossed(M, false);
  for (int k = 1; k < M; ++k) {
    const double gap = a_ptr[k - 1] - a_ptr[k];
    if (!std::isfinite(gap) || gap <= 0.0) {
      gap_crossed[k] = true;
    } else {
      const double omr = -std::expm1(-gap);
      r_gap[k] = std::exp(-gap) / omr;
    }
  }

  // Compute lp = X %*% beta (column-major sequential scan)
  std::vector<double> lp(n, 0.0);
  for (int j = 0; j < p; ++j) {
    const double bj = b_ptr[j];
    if (bj == 0.0) continue;
    const double* x_col = X_ptr + static_cast<R_xlen_t>(j) * n;
    for (int i = 0; i < n; ++i) {
      lp[i] += x_col[i] * bj;
    }
  }

  const int out_rows = clustered ? n_clusters : n;
  const int out_cols = M + p;
  writable::doubles_matrix<> scores(out_rows, out_cols);
  double* S_ptr = REAL(SEXP(scores));
  std::fill(S_ptr, S_ptr + static_cast<R_xlen_t>(out_rows) * out_cols, 0.0);

  std::vector<double> ws(n, 0.0);
  int n_crossed = 0;

  for (int i = 0; i < n; ++i) {
    const int yi = y_ptr[i];
    if (yi == NA_INTEGER || yi < 1 || yi > M + 1) {
      cpp11::stop("Invalid outcome index in cpp_mostr_scores().");
    }
    const int c = yi - 1; // 0..M

    if (c > 0 && c < M && gap_crossed[c]) {
      ++n_crossed;
      continue;
    }

    const double wi = has_weights ? w_ptr[i] : 1.0;
    if (wi == 0.0) {
      continue;
    }
    const int target_row = clustered ? (c_ptr[i] - 1) : i;
    if (clustered && (target_row < 0 || target_row >= n_clusters)) {
      continue;
    }

    const double lpi = lp[i];
    if (c == 0) {
      const double d_low = -plogis_lower(a_ptr[0] + lpi);
      const double wd = wi * d_low;
      S_ptr[target_row] += wd;
      ws[i] = wd;
    } else if (c == M) {
      const double d_up = plogis_upper(a_ptr[M - 1] + lpi);
      const double wd = wi * d_up;
      S_ptr[target_row + static_cast<R_xlen_t>(M - 1) * out_rows] += wd;
      ws[i] = wd;
    } else {
      const double a = a_ptr[c - 1] + lpi;
      const double b = a_ptr[c] + lpi;
      const double pu_a = plogis_upper(a);
      const double pl_b = plogis_lower(b);
      const double rg = r_gap[c];
      const double d_up = pu_a + rg;
      const double d_low = -(pl_b + rg);
      S_ptr[target_row + static_cast<R_xlen_t>(c - 1) * out_rows] += wi * d_up;
      S_ptr[target_row + static_cast<R_xlen_t>(c) * out_rows] += wi * d_low;
      ws[i] = wi * (pu_a - pl_b);
    }
  }

  if (n_crossed > 0) {
    // Use cpp11::as_sexp() for scalar outputs: single-element braced
    // writable::integers({x}) can resolve to r_vector(R_xlen_t) on Apple Clang
    // (libc++), allocating an uninitialized length-x vector.
    writable::list out(2);
    out[0] = scores;
    out[1] = cpp11::as_sexp(n_crossed);
    out.names() = {"scores", "crossed_count"};
    return out;
  }

  // Slope scores: sequential column-major pass over X.
  // Accumulate runs of identical cluster IDs in a register to avoid L1
  // store-to-load forwarding stalls on patient-sorted longitudinal data.
  if (clustered) {
    for (int j = 0; j < p; ++j) {
      const double* x_col = X_ptr + static_cast<R_xlen_t>(j) * n;
      double* s_col = S_ptr + static_cast<R_xlen_t>(M + j) * out_rows;
      int cur_c = 0;
      double acc = 0.0;
      for (int i = 0; i < n; ++i) {
        const int ci = c_ptr[i];
        if (ci <= 0) continue;
        const double prod = ws[i] * x_col[i];
        if (ci == cur_c) {
          acc += prod;
        } else {
          if (cur_c > 0) s_col[cur_c - 1] += acc;
          cur_c = ci;
          acc = prod;
        }
      }
      if (cur_c > 0) s_col[cur_c - 1] += acc;
    }
  } else {
    for (int j = 0; j < p; ++j) {
      const double* x_col = X_ptr + static_cast<R_xlen_t>(j) * n;
      double* s_col = S_ptr + static_cast<R_xlen_t>(M + j) * out_rows;
      for (int i = 0; i < n; ++i) {
        s_col[i] = ws[i] * x_col[i];
      }
    }
  }

  writable::list out(2);
  out[0] = scores;
  out[1] = cpp11::as_sexp(0);
  out.names() = {"scores", "crossed_count"};
  return out;
}

// Fast exact block-Schur inversion of tridiagonal-arrow proportional-odds information matrix.
// Returns symmetric (k + p) x (k + p) inverse matrix, optionally unscaled.
// Returns list(ok = logical, inv = matrix).
[[cpp11::register]]
list cpp_mostr_invert_info(
    doubles a_diag,
    doubles a_sub,
    doubles_matrix<> ab,
    doubles_matrix<> b,
    bool has_scale,
    doubles xbar,
    doubles xsd) {
  const int k = static_cast<int>(a_diag.size());
  const int p = b.nrow();
  const int nv = k + p;

  // Use cpp11::as_sexp() for scalar logicals: on Apple Clang (libc++),
  // writable::logicals({TRUE/FALSE}) resolves to r_vector(R_xlen_t) and
  // leaves the length-1 logical element uninitialized.
  writable::list fail_out(2);
  fail_out[0] = cpp11::as_sexp(false);
  fail_out[1] = R_NilValue;
  fail_out.names() = {"ok", "inv"};

  if (k < 1 || ab.nrow() != k || ab.ncol() != p || b.ncol() != p) {
    return fail_out;
  }
  if (k > 1 && static_cast<int>(a_sub.size()) != k - 1) {
    return fail_out;
  }

  std::vector<double> td, tl;
  if (!tridiag_ldlt(REAL(SEXP(a_diag)), k > 1 ? REAL(SEXP(a_sub)) : nullptr, k, td, tl)) {
    return fail_out;
  }

  // Solve A * U = B (k x p)
  const double* B_ptr = (p > 0) ? REAL(SEXP(ab)) : nullptr;
  const double* D_ptr = (p > 0) ? REAL(SEXP(b)) : nullptr;
  std::vector<double> U(static_cast<size_t>(k) * p);
  if (p > 0) {
    std::memcpy(U.data(), B_ptr, sizeof(double) * static_cast<size_t>(k) * p);
    for (int j = 0; j < p; ++j) {
      tridiag_ldlt_solve_inplace(td, tl, k, U.data() + static_cast<size_t>(j) * k);
    }
  }

  // Form and invert Schur complement S = D - B^T U (p x p)
  std::vector<double> S_inv;
  if (p > 0) {
    std::vector<double> S(static_cast<size_t>(p) * p, 0.0);
    for (int j = 0; j < p; ++j) {
      const double* uj = U.data() + static_cast<size_t>(j) * k;
      for (int i = j; i < p; ++i) {
        const double* bi = B_ptr + static_cast<size_t>(i) * k;
        double dot = 0.0;
        for (int r = 0; r < k; ++r) {
          dot += bi[r] * uj[r];
        }
        S[i + static_cast<size_t>(j) * p] = D_ptr[i + static_cast<size_t>(j) * p] - dot;
      }
    }
    if (!cholesky_factor(S, p)) {
      return fail_out;
    }
    cholesky_invert(S, p, S_inv);
  }

  // Allocate full (k+p) x (k+p) inverse
  writable::doubles_matrix<> inv_mat(nv, nv);
  double* V = REAL(SEXP(inv_mat));
  std::fill(V, V + static_cast<R_xlen_t>(nv) * nv, 0.0);

  // 1. V_bb = S_inv
  for (int j = 0; j < p; ++j) {
    for (int i = 0; i < p; ++i) {
      V[(k + i) + static_cast<R_xlen_t>(k + j) * nv] = S_inv[i + static_cast<size_t>(j) * p];
    }
  }

  // 2. V_ab = -U * S_inv (k x p) and V_ba = V_ab^T
  std::vector<double> V_ab(static_cast<size_t>(k) * p, 0.0);
  for (int j = 0; j < p; ++j) {
    double* vab_j = V_ab.data() + static_cast<size_t>(j) * k;
    for (int l = 0; l < p; ++l) {
      const double s_lj = -S_inv[l + static_cast<size_t>(j) * p];
      const double* ul = U.data() + static_cast<size_t>(l) * k;
      for (int r = 0; r < k; ++r) {
        vab_j[r] += ul[r] * s_lj;
      }
    }
    for (int r = 0; r < k; ++r) {
      const double val = vab_j[r];
      V[r + static_cast<R_xlen_t>(k + j) * nv] = val;
      V[(k + j) + static_cast<R_xlen_t>(r) * nv] = val;
    }
  }

  // 3. V_aa = A^{-1} + U * S_inv * U^T = A^{-1} - V_ab * U^T
  // First compute A^{-1} column-by-column via LDL^T solve (O(k^2) fast and exact)
  std::vector<double> e_col(k);
  for (int j = 0; j < k; ++j) {
    std::fill(e_col.begin(), e_col.end(), 0.0);
    e_col[j] = 1.0;
    tridiag_ldlt_solve_inplace(td, tl, k, e_col.data());
    for (int i = j; i < k; ++i) {
      double val = e_col[i];
      // Add (U * S_inv * U^T)[i, j] = -sum_l V_ab[i, l] * U[j, l]
      for (int l = 0; l < p; ++l) {
        val -= V_ab[i + static_cast<size_t>(l) * k] * U[j + static_cast<size_t>(l) * k];
      }
      V[i + static_cast<R_xlen_t>(j) * nv] = val;
      V[j + static_cast<R_xlen_t>(i) * nv] = val;
    }
  }

  // 4. Optional unscaling transform: V_orig = T^T V_scaled T
  // where T = [I_k, 0; -r * 1_k^T, diag(1/xsd)], r = xbar / xsd.
  if (has_scale && p > 0) {
    const double* xb_ptr = REAL(SEXP(xbar));
    const double* xs_ptr = REAL(SEXP(xsd));
    std::vector<double> r_vec(p), inv_sd(p);
    for (int j = 0; j < p; ++j) {
      inv_sd[j] = 1.0 / xs_ptr[j];
      r_vec[j] = xb_ptr[j] * inv_sd[j];
    }
    // u_b = V_bb * r (len p), s_bb = r^T u_b
    std::vector<double> u_b(p, 0.0);
    double s_bb = 0.0;
    for (int j = 0; j < p; ++j) {
      double s = 0.0;
      for (int l = 0; l < p; ++l) {
        s += S_inv[j + static_cast<size_t>(l) * p] * r_vec[l];
      }
      u_b[j] = s;
      s_bb += r_vec[j] * s;
    }
    // v_a = V_ab * r (len k)
    std::vector<double> v_a(k, 0.0);
    for (int m = 0; m < k; ++m) {
      double s = 0.0;
      for (int l = 0; l < p; ++l) {
        s += V_ab[m + static_cast<size_t>(l) * k] * r_vec[l];
      }
      v_a[m] = s;
    }
    // Update V_aa
    for (int m2 = 0; m2 < k; ++m2) {
      for (int m1 = m2; m1 < k; ++m1) {
        const double val = V[m1 + static_cast<R_xlen_t>(m2) * nv] - v_a[m1] - v_a[m2] + s_bb;
        V[m1 + static_cast<R_xlen_t>(m2) * nv] = val;
        V[m2 + static_cast<R_xlen_t>(m1) * nv] = val;
      }
    }
    // Update V_ab and V_ba
    for (int j = 0; j < p; ++j) {
      const double isd = inv_sd[j];
      const double ubj = u_b[j];
      for (int m = 0; m < k; ++m) {
        const double val = (V_ab[m + static_cast<size_t>(j) * k] - ubj) * isd;
        V[m + static_cast<R_xlen_t>(k + j) * nv] = val;
        V[(k + j) + static_cast<R_xlen_t>(m) * nv] = val;
      }
    }
    // Update V_bb
    for (int j = 0; j < p; ++j) {
      const double isdj = inv_sd[j];
      for (int i = j; i < p; ++i) {
        const double val = S_inv[i + static_cast<size_t>(j) * p] * inv_sd[i] * isdj;
        V[(k + i) + static_cast<R_xlen_t>(k + j) * nv] = val;
        V[(k + j) + static_cast<R_xlen_t>(k + i) * nv] = val;
      }
    }
  }

  writable::list out(2);
  out[0] = cpp11::as_sexp(true);
  out[1] = inv_mat;
  out.names() = {"ok", "inv"};
  return out;
}

// Fast hash-based sufficient-statistics compression of (X_i, y_i) rows with summed weights.
// Early-aborts if uniqueness ratio exceeds `max_ratio` on the first `probe_n` positive-weight rows
// so continuous-covariate datasets incur negligible overhead (< 0.2 ms).
[[cpp11::register]]
list cpp_mostr_compress_rows(
    doubles_matrix<> X,
    integers y_idx,
    doubles weights,
    double max_ratio,
    int probe_n) {
  const int n = X.nrow();
  const int p = X.ncol();
  const bool has_weights = weights.size() > 0;
  const double* X_ptr = REAL(SEXP(X));
  const int* y_ptr = INTEGER(SEXP(y_idx));
  const double* w_ptr = has_weights ? REAL(SEXP(weights)) : nullptr;

  writable::list not_compressed(1);
  not_compressed[0] = cpp11::as_sexp(false);
  not_compressed.names() = {"compressed"};

  if (n < 64) {
    return not_compressed;
  }

  // Open-addressing hash table mapping unique (x_i, y_i) -> index in rep_rows
  size_t cap = 1024;
  while (cap < static_cast<size_t>(n) * 2) cap <<= 1;
  // Cap initial table size at probe_n * 4 if n is huge; grow if needed
  size_t init_cap = 1024;
  while (init_cap < static_cast<size_t>(std::min(n, std::max(probe_n * 2, 2048))) * 2) {
    init_cap <<= 1;
  }
  cap = init_cap;
  std::vector<int> table(cap, -1);
  size_t mask = cap - 1;

  std::vector<int> rep_rows;
  std::vector<uint64_t> rep_hashes;
  std::vector<double> rep_weights;
  rep_rows.reserve(std::min(n, 4096));
  rep_hashes.reserve(std::min(n, 4096));
  rep_weights.reserve(std::min(n, 4096));

  auto rehash = [&](size_t new_cap) {
    table.assign(new_cap, -1);
    mask = new_cap - 1;
    for (int idx = 0; idx < static_cast<int>(rep_rows.size()); ++idx) {
      size_t slot = static_cast<size_t>(rep_hashes[idx]) & mask;
      while (table[slot] != -1) {
        slot = (slot + 1) & mask;
      }
      table[slot] = idx;
    }
    cap = new_cap;
  };

  // Probe first `probe_n` positive-weight rows before allocating O(n) row_bucket
  // so continuous-covariate datasets early-abort with zero O(n) allocation.
  std::vector<int> row_bucket;
  std::vector<std::pair<int, int>> probe_buckets;
  probe_buckets.reserve(static_cast<size_t>(std::min(n, std::max(probe_n, 1))));
  bool passed_probe = (n <= probe_n);
  if (passed_probe) {
    row_bucket.assign(n, 0);
  }
  int seen_pos = 0;
  for (int i = 0; i < n; ++i) {
    const double wi = has_weights ? w_ptr[i] : 1.0;
    if (wi == 0.0) continue;
    ++seen_pos;

    const int yi = y_ptr[i];
    uint64_t h = mix64(static_cast<uint64_t>(yi));
    for (int j = 0; j < p; ++j) {
      h = mix64(h ^ double_bits(X_ptr[i + static_cast<R_xlen_t>(j) * n]));
    }

    if (rep_rows.size() * 2 >= cap) {
      rehash(cap << 1);
    }

    size_t slot = static_cast<size_t>(h) & mask;
    int found = -1;
    while (table[slot] != -1) {
      const int idx = table[slot];
      if (rep_hashes[idx] == h) {
        const int r = rep_rows[idx];
        if (y_ptr[r] == yi) {
          bool eq = true;
          for (int j = 0; j < p; ++j) {
            if (double_bits(X_ptr[r + static_cast<R_xlen_t>(j) * n]) !=
                double_bits(X_ptr[i + static_cast<R_xlen_t>(j) * n])) {
              eq = false;
              break;
            }
          }
          if (eq) {
            found = idx;
            break;
          }
        }
      }
      slot = (slot + 1) & mask;
    }

    int assigned_bucket;
    if (found != -1) {
      rep_weights[found] += wi;
      assigned_bucket = found + 1;
    } else {
      const int new_idx = static_cast<int>(rep_rows.size());
      rep_rows.push_back(i);
      rep_hashes.push_back(h);
      rep_weights.push_back(wi);
      table[slot] = new_idx;
      assigned_bucket = new_idx + 1;
    }

    if (passed_probe) {
      row_bucket[i] = assigned_bucket;
    } else {
      probe_buckets.emplace_back(i, assigned_bucket);
      if (seen_pos == probe_n) {
        const double ratio = static_cast<double>(rep_rows.size()) / static_cast<double>(seen_pos);
        if (ratio > max_ratio) {
          return not_compressed;
        }
        row_bucket.assign(n, 0);
        for (const auto& kv : probe_buckets) {
          row_bucket[kv.first] = kv.second;
        }
        probe_buckets.clear();
        passed_probe = true;
      }
    }
  }
  if (!passed_probe) {
    row_bucket.assign(n, 0);
    for (const auto& kv : probe_buckets) {
      row_bucket[kv.first] = kv.second;
    }
  }

  const int n_u = static_cast<int>(rep_rows.size());
  if (seen_pos == 0 || static_cast<double>(n_u) / static_cast<double>(n) > max_ratio) {
    return not_compressed;
  }

  writable::doubles_matrix<> X_u(n_u, p);
  writable::integers y_u(n_u);
  writable::doubles w_u(n_u);
  writable::integers bucket_out(n);
  double* Xu_ptr = REAL(SEXP(X_u));
  int* yu_ptr = INTEGER(SEXP(y_u));
  double* wu_ptr = REAL(SEXP(w_u));
  std::memcpy(INTEGER(SEXP(bucket_out)), row_bucket.data(), sizeof(int) * n);

  for (int u = 0; u < n_u; ++u) {
    yu_ptr[u] = y_ptr[rep_rows[u]];
    wu_ptr[u] = rep_weights[u];
  }
  for (int j = 0; j < p; ++j) {
    const double* src = X_ptr + static_cast<R_xlen_t>(j) * n;
    double* dst = Xu_ptr + static_cast<R_xlen_t>(j) * n_u;
    for (int u = 0; u < n_u; ++u) {
      dst[u] = src[rep_rows[u]];
    }
  }

  // Use cpp11::as_sexp() for scalar outputs to avoid Apple Clang (libc++)
  // resolving single-element braced logicals/integers({x}) to r_vector(R_xlen_t).
  writable::list out(6);
  out[0] = cpp11::as_sexp(true);
  out[1] = X_u;
  out[2] = y_u;
  out[3] = w_u;
  out[4] = cpp11::as_sexp(n_u);
  out[5] = bucket_out;
  out.names() = {"compressed", "x", "y_idx", "weights", "n_unique", "row_bucket"};
  return out;
}

// Fast O(n) weight aggregation into precomputed sufficient-statistics buckets.
[[cpp11::register]]
doubles cpp_mostr_aggregate_weights(integers row_bucket, doubles weights, int n_buckets) {
  const int n = static_cast<int>(row_bucket.size());
  const int* b_ptr = INTEGER(SEXP(row_bucket));
  const double* w_ptr = REAL(SEXP(weights));
  writable::doubles out(n_buckets);
  double* o_ptr = REAL(SEXP(out));
  std::fill(o_ptr, o_ptr + n_buckets, 0.0);
  for (int i = 0; i < n; ++i) {
    const int b = b_ptr[i];
    if (b > 0 && b <= n_buckets) {
      o_ptr[b - 1] += w_ptr[i];
    }
  }
  return out;
}

// Fast O(n) duplicate check for numeric (id, time) pairs (replaces slow
// `anyDuplicated.data.frame()` string pasting in `warn_duplicate_markov_id_time`).
[[cpp11::register]]
bool cpp_any_dup_numeric_pair(doubles id, doubles time) {
  const int n = static_cast<int>(id.size());
  if (n <= 1 || static_cast<int>(time.size()) != n) {
    return false;
  }
  const double* id_ptr = REAL(SEXP(id));
  const double* t_ptr = REAL(SEXP(time));

  size_t cap = 64;
  while (cap < static_cast<size_t>(n) * 2) cap <<= 1;
  std::vector<int> table(cap, -1);
  const size_t mask = cap - 1;

  for (int i = 0; i < n; ++i) {
    const uint64_t b1 = ISNA(id_ptr[i]) ? 0x7ff8000000000001ULL : double_bits(id_ptr[i]);
    const uint64_t b2 = ISNA(t_ptr[i]) ? 0x7ff8000000000001ULL : double_bits(t_ptr[i]);
    const uint64_t h = mix64(b1 ^ mix64(b2));
    size_t slot = static_cast<size_t>(h) & mask;
    while (table[slot] != -1) {
      const int r = table[slot];
      const uint64_t r1 = ISNA(id_ptr[r]) ? 0x7ff8000000000001ULL : double_bits(id_ptr[r]);
      const uint64_t r2 = ISNA(t_ptr[r]) ? 0x7ff8000000000001ULL : double_bits(t_ptr[r]);
      if (r1 == b1 && r2 == b2) {
        return true;
      }
      slot = (slot + 1) & mask;
    }
    table[slot] = i;
  }
  return false;
}

