#ifndef USE_FC_LEN_T
#define USE_FC_LEN_T
#endif

#include <cpp11.hpp>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#include <R_ext/Utils.h>

#ifndef FCONE
#define FCONE
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <vector>

using namespace cpp11;

namespace {

constexpr double kLn2 = 0.693147180559945309417232121458;

// Stable log(1 + exp(z)) with zero overflow or cancellation.
inline double log1pexp(const double z) {
  if (z > 0.0) {
    return z + std::log1p(std::exp(-z));
  }
  return std::log1p(std::exp(z));
}

// Compute log(F(a)), F(-a), and F(a)*F(-a) using one exp() and one log1p().
inline void logistic_upper(
    const double a,
    double& logF_a,
    double& F_neg_a,
    double& pq_a) {
  if (a >= 0.0) {
    const double em = std::exp(-a);
    const double inv = 1.0 / (1.0 + em);
    logF_a = -std::log1p(em);
    F_neg_a = em * inv;
    pq_a = inv * F_neg_a;
  } else {
    const double ep = std::exp(a);
    const double inv = 1.0 / (1.0 + ep);
    logF_a = a - std::log1p(ep);
    F_neg_a = inv;
    pq_a = (ep * inv) * inv;
  }
}

// Compute log(F(-b)), F(b), and F(b)*F(-b) using one exp() and one log1p().
inline void logistic_lower(
    const double b,
    double& logF_neg_b,
    double& F_b,
    double& pq_b) {
  if (b >= 0.0) {
    const double em = std::exp(-b);
    const double inv = 1.0 / (1.0 + em);
    logF_neg_b = -b - std::log1p(em);
    F_b = inv;
    pq_b = inv * (em * inv);
  } else {
    const double ep = std::exp(b);
    const double inv = 1.0 / (1.0 + ep);
    logF_neg_b = -std::log1p(ep);
    F_b = ep * inv;
    pq_b = F_b * inv;
  }
}

// Exact log(1 - exp(-d)) for d > 0 without cancellation near d -> 0 or d -> inf.
inline double log1mexp_pos(const double d) {
  if (d <= kLn2) {
    return std::log(-std::expm1(-d));
  }
  if (d < 40.0) {
    return std::log1p(-std::exp(-d));
  }
  return (d < 710.0) ? -std::exp(-d) : 0.0;
}

// Exact phi(d) = log(1 - exp(-d)), phi'(d) = 1 / (exp(d) - 1),
// and q(d) = -phi''(d) = exp(-d) / (1 - exp(-d))^2 for d > 0.
inline void gap_terms(
    const double d,
    double& phi,
    double& dphi,
    double& q) {
  if (d <= kLn2) {
    const double em1 = std::expm1(d);
    const double neg_em1 = -std::expm1(-d);
    phi = std::log(neg_em1);
    dphi = 1.0 / em1;
    q = (1.0 + em1) / (em1 * em1);
  } else if (d < 40.0) {
    const double e = std::exp(-d);
    const double om = 1.0 - e;
    phi = std::log1p(-e);
    dphi = e / om;
    q = e / (om * om);
  } else {
    const double e = (d < 710.0) ? std::exp(-d) : 0.0;
    phi = -e;
    dphi = e;
    q = e;
  }
}

// Exact middle-state row kernel using 1 exp() + 1 log1p() when d = au - av < 30.
inline void middle_row_fast(
    const double a,
    const double b,
    const double ed_neg,
    double& ll_i,
    double& F_neg_a,
    double& F_b,
    double& pq_a,
    double& pq_b) {
  if (b >= 0.0) {
    const double eb = std::exp(-b);
    const double ea = eb * ed_neg;
    const double inv_a = 1.0 / (1.0 + ea);
    const double inv_b = 1.0 / (1.0 + eb);
    F_neg_a = ea * inv_a;
    pq_a = inv_a * F_neg_a;
    F_b = inv_b;
    pq_b = inv_b * (eb * inv_b);
    ll_i = -b - std::log1p(ea + eb + ea * eb);
  } else if (a <= 0.0) {
    const double ea = std::exp(a);
    const double eb = ea * ed_neg;
    const double inv_a = 1.0 / (1.0 + ea);
    const double inv_b = 1.0 / (1.0 + eb);
    F_neg_a = inv_a;
    pq_a = (ea * inv_a) * inv_a;
    F_b = eb * inv_b;
    pq_b = F_b * inv_b;
    ll_i = a - std::log1p(ea + eb + ea * eb);
  } else {
    const double ea = std::exp(-a);
    const double eb = ed_neg / ea;
    const double inv_a = 1.0 / (1.0 + ea);
    const double inv_b = 1.0 / (1.0 + eb);
    F_neg_a = ea * inv_a;
    pq_a = inv_a * F_neg_a;
    F_b = eb * inv_b;
    pq_b = F_b * inv_b;
    ll_i = -std::log1p(ea + eb + ea * eb);
  }
}

// Compute X_tile^T * WX_tile (lower triangle, column-major p x p) with 4x4
// register blocking and zero sqrt(d_eta), guaranteed thread-safe under OpenMP.
inline void syrk_weighted_tile_lower_add(
    const double* __restrict__ X,
    const double* __restrict__ WX,
    const int blen,
    const int p,
    double* __restrict__ H_out) {
  int j = 0;
  for (; j + 3 < p; j += 4) {
    const double* __restrict__ xj0 = X + static_cast<size_t>(j) * blen;
    const double* __restrict__ xj1 = X + static_cast<size_t>(j + 1) * blen;
    const double* __restrict__ xj2 = X + static_cast<size_t>(j + 2) * blen;
    const double* __restrict__ xj3 = X + static_cast<size_t>(j + 3) * blen;

    const double* __restrict__ wj0 = WX + static_cast<size_t>(j) * blen;
    const double* __restrict__ wj1 = WX + static_cast<size_t>(j + 1) * blen;
    const double* __restrict__ wj2 = WX + static_cast<size_t>(j + 2) * blen;
    const double* __restrict__ wj3 = WX + static_cast<size_t>(j + 3) * blen;

    {
      double s00 = 0.0, s10 = 0.0, s20 = 0.0, s30 = 0.0;
      double s11 = 0.0, s21 = 0.0, s31 = 0.0;
      double s22 = 0.0, s32 = 0.0, s33 = 0.0;
      for (int r = 0; r < blen; ++r) {
        const double a0 = xj0[r], a1 = xj1[r], a2 = xj2[r], a3 = xj3[r];
        const double b0 = wj0[r], b1 = wj1[r], b2 = wj2[r], b3 = wj3[r];
        s00 += a0 * b0; s10 += a1 * b0; s20 += a2 * b0; s30 += a3 * b0;
        s11 += a1 * b1; s21 += a2 * b1; s31 += a3 * b1;
        s22 += a2 * b2; s32 += a3 * b2; s33 += a3 * b3;
      }
      const size_t c0 = static_cast<size_t>(j) * p;
      const size_t c1 = static_cast<size_t>(j + 1) * p;
      const size_t c2 = static_cast<size_t>(j + 2) * p;
      const size_t c3 = static_cast<size_t>(j + 3) * p;
      H_out[c0 + j] += s00;     H_out[c0 + j + 1] += s10;
      H_out[c0 + j + 2] += s20; H_out[c0 + j + 3] += s30;
      H_out[c1 + j + 1] += s11; H_out[c1 + j + 2] += s21; H_out[c1 + j + 3] += s31;
      H_out[c2 + j + 2] += s22; H_out[c2 + j + 3] += s32;
      H_out[c3 + j + 3] += s33;
    }

    int i = j + 4;
    for (; i + 3 < p; i += 4) {
      const double* __restrict__ xi0 = X + static_cast<size_t>(i) * blen;
      const double* __restrict__ xi1 = X + static_cast<size_t>(i + 1) * blen;
      const double* __restrict__ xi2 = X + static_cast<size_t>(i + 2) * blen;
      const double* __restrict__ xi3 = X + static_cast<size_t>(i + 3) * blen;

      double s00 = 0.0, s10 = 0.0, s20 = 0.0, s30 = 0.0;
      double s01 = 0.0, s11 = 0.0, s21 = 0.0, s31 = 0.0;
      double s02 = 0.0, s12 = 0.0, s22 = 0.0, s32 = 0.0;
      double s03 = 0.0, s13 = 0.0, s23 = 0.0, s33 = 0.0;
      for (int r = 0; r < blen; ++r) {
        const double b0 = wj0[r], b1 = wj1[r], b2 = wj2[r], b3 = wj3[r];
        const double a0 = xi0[r], a1 = xi1[r], a2 = xi2[r], a3 = xi3[r];
        s00 += a0 * b0; s10 += a1 * b0; s20 += a2 * b0; s30 += a3 * b0;
        s01 += a0 * b1; s11 += a1 * b1; s21 += a2 * b1; s31 += a3 * b1;
        s02 += a0 * b2; s12 += a1 * b2; s22 += a2 * b2; s32 += a3 * b2;
        s03 += a0 * b3; s13 += a1 * b3; s23 += a2 * b3; s33 += a3 * b3;
      }
      const size_t c0 = static_cast<size_t>(j) * p + i;
      const size_t c1 = static_cast<size_t>(j + 1) * p + i;
      const size_t c2 = static_cast<size_t>(j + 2) * p + i;
      const size_t c3 = static_cast<size_t>(j + 3) * p + i;
      H_out[c0 + 0] += s00; H_out[c0 + 1] += s10; H_out[c0 + 2] += s20; H_out[c0 + 3] += s30;
      H_out[c1 + 0] += s01; H_out[c1 + 1] += s11; H_out[c1 + 2] += s21; H_out[c1 + 3] += s31;
      H_out[c2 + 0] += s02; H_out[c2 + 1] += s12; H_out[c2 + 2] += s22; H_out[c2 + 3] += s32;
      H_out[c3 + 0] += s03; H_out[c3 + 1] += s13; H_out[c3 + 2] += s23; H_out[c3 + 3] += s33;
    }
    for (; i < p; ++i) {
      const double* __restrict__ xi = X + static_cast<size_t>(i) * blen;
      double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
      for (int r = 0; r < blen; ++r) {
        const double a = xi[r];
        s0 += a * wj0[r]; s1 += a * wj1[r]; s2 += a * wj2[r]; s3 += a * wj3[r];
      }
      H_out[static_cast<size_t>(j) * p + i] += s0;
      H_out[static_cast<size_t>(j + 1) * p + i] += s1;
      H_out[static_cast<size_t>(j + 2) * p + i] += s2;
      H_out[static_cast<size_t>(j + 3) * p + i] += s3;
    }
  }
  for (; j < p; ++j) {
    const double* __restrict__ wj = WX + static_cast<size_t>(j) * blen;
    for (int i = j; i < p; ++i) {
      const double* __restrict__ xi = X + static_cast<size_t>(i) * blen;
      double s = 0.0;
      for (int r = 0; r < blen; ++r) {
        s += xi[r] * wj[r];
      }
      H_out[static_cast<size_t>(j) * p + i] += s;
    }
  }
}

// Compute eta = X * v + offset (if has_offset).
void compute_eta(
    const double* Xs,
    const int n,
    const int p,
    const double* v,
    const double* offs,
    const bool has_offset,
    double* eta,
    const int n_threads) {
  if (p == 0) {
    if (has_offset) {
      std::memcpy(eta, offs, static_cast<size_t>(n) * sizeof(double));
    } else {
      std::fill(eta, eta + n, 0.0);
    }
    return;
  }

  if (n_threads <= 1 || static_cast<size_t>(n) * p < 60000) {
    if (has_offset) {
      std::memcpy(eta, offs, static_cast<size_t>(n) * sizeof(double));
    }
    const char trans = 'N';
    const double one = 1.0;
    const double beta_gemv = has_offset ? 1.0 : 0.0;
    const int inc = 1;
    F77_CALL(dgemv)(&trans, &n, &p, &one, Xs, &n, v, &inc, &beta_gemv, eta, &inc FCONE);
    return;
  }

#ifdef _OPENMP
  constexpr int kChunk = 2048;
  const int n_chunks = (n + kChunk - 1) / kChunk;
  #pragma omp parallel for schedule(static) num_threads(n_threads)
  for (int c = 0; c < n_chunks; ++c) {
    const int r0 = c * kChunk;
    const int r1 = std::min(r0 + kChunk, n);
    const int len = r1 - r0;
    if (has_offset) {
      std::memcpy(eta + r0, offs + r0, static_cast<size_t>(len) * sizeof(double));
    } else {
      std::fill(eta + r0, eta + r1, 0.0);
    }
    for (int j = 0; j < p; ++j) {
      const double bj = v[j];
      if (bj == 0.0) continue;
      const double* __restrict__ xj = Xs + static_cast<size_t>(j) * n + r0;
      double* __restrict__ er = eta + r0;
      for (int i = 0; i < len; ++i) {
        er[i] += bj * xj[i];
      }
    }
  }
#else
  if (has_offset) {
    std::memcpy(eta, offs, static_cast<size_t>(n) * sizeof(double));
  }
  const char trans = 'N';
  const double one = 1.0;
  const double beta_gemv = has_offset ? 1.0 : 0.0;
  const int inc = 1;
  F77_CALL(dgemv)(&trans, &n, &p, &one, Xs, &n, v, &inc, &beta_gemv, eta, &inc FCONE);
#endif
}

// Compute out = Xs^T * w (length p), OpenMP-parallel across columns when n_threads > 1.
void compute_Xt_v(
    const double* Xs,
    const int n,
    const int p,
    const double* w,
    double* out,
    const int n_threads) {
  if (p == 0) return;
  const bool par = (n_threads > 1 && p >= 4 &&
                    static_cast<size_t>(n) * p >= 60000);
  if (!par) {
    for (int j = 0; j < p; ++j) {
      const double* __restrict__ xj = Xs + static_cast<size_t>(j) * n;
      double acc = 0.0;
      for (int i = 0; i < n; ++i) {
        acc += xj[i] * w[i];
      }
      out[j] = acc;
    }
    return;
  }
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(n_threads)
  for (int j = 0; j < p; ++j) {
    const double* __restrict__ xj = Xs + static_cast<size_t>(j) * n;
    double acc = 0.0;
    for (int i = 0; i < n; ++i) {
      acc += xj[i] * w[i];
    }
    out[j] = acc;
  }
#else
  for (int j = 0; j < p; ++j) {
    const double* __restrict__ xj = Xs + static_cast<size_t>(j) * n;
    double acc = 0.0;
    for (int i = 0; i < n; ++i) {
      acc += xj[i] * w[i];
    }
    out[j] = acc;
  }
#endif
}

// Fast deviance-only evaluation for fallback line search (ls >= 1).
double eval_deviance_only(
    const int K,
    const int M,
    const int p,
    const std::vector<int>& start,
    const std::vector<double>& W_state,
    const std::vector<double>& ws,
    const std::vector<double>& alpha,
    const std::vector<double>& beta,
    const std::vector<double>& eta,
    const std::vector<double>& P_work,
    const bool penalized,
    const int n_threads) {
  double ll = 0.0;
  std::vector<double> ed_neg(std::max(M, 1), 0.0);
  std::vector<char> use_fast(std::max(M, 1), 0);

  for (int m = 1; m < M; ++m) {
    const double d = alpha[m - 1] - alpha[m];
    if (!(d > 0.0) || !std::isfinite(d)) {
      return std::numeric_limits<double>::infinity();
    }
    ll += W_state[m] * log1mexp_pos(d);
    if (d < 30.0) {
      ed_neg[m] = std::exp(-d);
      use_fast[m] = 1;
    }
  }

  const int n_act = start[K];
  auto eval_range = [&](const int r0, const int r1) -> double {
    int m = static_cast<int>(
        std::upper_bound(start.begin() + 1, start.begin() + K + 1, r0) -
        (start.begin() + 1));
    int i = r0;
    double loc = 0.0;
    while (i < r1) {
      const int seg_end = std::min(r1, start[m + 1]);
      if (m == 0) {
        const double a0 = alpha[0];
        for (; i < seg_end; ++i) {
          loc -= ws[i] * log1pexp(a0 + eta[i]);
        }
      } else if (m == M) {
        const double aM = alpha[M - 1];
        for (; i < seg_end; ++i) {
          loc -= ws[i] * log1pexp(-(aM + eta[i]));
        }
      } else {
        const double au = alpha[m - 1];
        const double av = alpha[m];
        if (use_fast[m]) {
          const double edm = ed_neg[m];
          for (; i < seg_end; ++i) {
            const double ei = eta[i];
            const double a = au + ei;
            const double b = av + ei;
            double li;
            if (b >= 0.0) {
              const double eb = std::exp(-b);
              const double ea = eb * edm;
              li = -b - std::log1p(ea + eb + ea * eb);
            } else if (a <= 0.0) {
              const double ea = std::exp(a);
              const double eb = ea * edm;
              li = a - std::log1p(ea + eb + ea * eb);
            } else {
              const double ea = std::exp(-a);
              const double eb = edm / ea;
              li = -std::log1p(ea + eb + ea * eb);
            }
            loc += ws[i] * li;
          }
        } else {
          for (; i < seg_end; ++i) {
            const double ei = eta[i];
            loc -= ws[i] * (log1pexp(-(au + ei)) + log1pexp(av + ei));
          }
        }
      }
      ++m;
    }
    return loc;
  };

  if (n_threads <= 1 || n_act < 4096) {
    ll += eval_range(0, n_act);
  } else {
#ifdef _OPENMP
    double ll_rows = 0.0;
    constexpr int kChunk = 2048;
    const int n_chunks = (n_act + kChunk - 1) / kChunk;
    #pragma omp parallel for reduction(+:ll_rows) schedule(static) num_threads(n_threads)
    for (int c = 0; c < n_chunks; ++c) {
      const int r0 = c * kChunk;
      const int r1 = std::min(r0 + kChunk, n_act);
      ll_rows += eval_range(r0, r1);
    }
    ll += ll_rows;
#else
    ll += eval_range(0, n_act);
#endif
  }

  if (penalized && p > 0) {
    double quad = 0.0;
    for (int j = 0; j < p; ++j) {
      double s = 0.0;
      const double* Pj = P_work.data() + static_cast<size_t>(j) * p;
      for (int i = 0; i < p; ++i) {
        s += Pj[i] * beta[i];
      }
      quad += beta[j] * s;
    }
    ll -= 0.5 * quad;
  }

  return -2.0 * ll;
}

struct RowEvalState {
  double obj = std::numeric_limits<double>::infinity();
  double obj_unpen = std::numeric_limits<double>::infinity();
  std::vector<double> g_a;
  std::vector<double> H_aa_diag;
  std::vector<double> H_aa_off;
  std::vector<double> r_grad;
  std::vector<double> pa_buf;
  std::vector<double> pb_buf;
  std::vector<double> d_eta;

  void init(const int n_act, const int M) {
    g_a.assign(M, 0.0);
    H_aa_diag.assign(M, 0.0);
    H_aa_off.assign(std::max(M - 1, 0), 0.0);
    r_grad.resize(n_act);
    pa_buf.resize(n_act);
    pb_buf.resize(n_act);
    d_eta.resize(n_act);
  }
};

struct XEvalState {
  std::vector<double> g_b;
  std::vector<double> H_ab;
  std::vector<double> H_bb;

  void init(const int M, const int p) {
    g_b.assign(p, 0.0);
    H_ab.assign(static_cast<size_t>(M) * p, 0.0);
    H_bb.assign(static_cast<size_t>(p) * p, 0.0);
  }
};

// Phase A: evaluate deviance, g_a, H_aa, and per-row (r_grad, pa, pb, d_eta).
void eval_rows_phase(
    const int K,
    const int M,
    const int p,
    const int n_act,
    const std::vector<int>& start,
    const std::vector<double>& W_state,
    const std::vector<double>& ws,
    const std::vector<double>& alpha,
    const std::vector<double>& beta,
    const std::vector<double>& eta,
    const std::vector<double>& P_work,
    const bool penalized,
    const int n_threads,
    RowEvalState& rs) {
  std::fill(rs.g_a.begin(), rs.g_a.end(), 0.0);
  std::fill(rs.H_aa_diag.begin(), rs.H_aa_diag.end(), 0.0);
  std::fill(rs.H_aa_off.begin(), rs.H_aa_off.end(), 0.0);

  double ll = 0.0;
  std::vector<double> ed_neg(std::max(M, 1), 0.0);
  std::vector<char> use_fast(std::max(M, 1), 0);

  for (int m = 1; m < M; ++m) {
    const double d = alpha[m - 1] - alpha[m];
    if (!(d > 0.0) || !std::isfinite(d)) {
      rs.obj = std::numeric_limits<double>::infinity();
      rs.obj_unpen = rs.obj;
      return;
    }
    double phi = 0.0, dphi = 0.0, q = 0.0;
    gap_terms(d, phi, dphi, q);
    const double Wm = W_state[m];
    ll += Wm * phi;
    rs.g_a[m - 1] += Wm * dphi;
    rs.g_a[m] -= Wm * dphi;
    rs.H_aa_diag[m - 1] += Wm * q;
    rs.H_aa_diag[m] += Wm * q;
    rs.H_aa_off[m - 1] = -Wm * q;
    if (d < 30.0) {
      ed_neg[m] = std::exp(-d);
      use_fast[m] = 1;
    }
  }

  double* __restrict__ r_grad = rs.r_grad.data();
  double* __restrict__ pa_buf = rs.pa_buf.data();
  double* __restrict__ pb_buf = rs.pb_buf.data();
  double* __restrict__ d_eta = rs.d_eta.data();
  const double* __restrict__ wptr = ws.data();
  const double* __restrict__ eptr = eta.data();

  auto process_chunk = [&](const int r0, const int r1,
                           double* ga_loc, double* ha_loc) -> double {
    int m = static_cast<int>(
        std::upper_bound(start.begin() + 1, start.begin() + K + 1, r0) -
        (start.begin() + 1));
    int i = r0;
    double loc_ll = 0.0;
    while (i < r1) {
      const int seg_end = std::min(r1, start[m + 1]);
      if (m == 0) {
        const double a0 = alpha[0];
        double g0 = 0.0, h0 = 0.0;
        for (; i < seg_end; ++i) {
          double logF_neg_b, F_b, pq_b;
          logistic_lower(a0 + eptr[i], logF_neg_b, F_b, pq_b);
          const double wi = wptr[i];
          loc_ll += wi * logF_neg_b;
          const double gi = -wi * F_b;
          const double hi = wi * pq_b;
          g0 += gi;
          h0 += hi;
          r_grad[i] = gi;
          pa_buf[i] = hi;
          d_eta[i] = hi;
        }
        ga_loc[0] += g0;
        ha_loc[0] += h0;
      } else if (m == M) {
        const double aM = alpha[M - 1];
        double gM = 0.0, hM = 0.0;
        for (; i < seg_end; ++i) {
          double logF_a, F_neg_a, pq_a;
          logistic_upper(aM + eptr[i], logF_a, F_neg_a, pq_a);
          const double wi = wptr[i];
          loc_ll += wi * logF_a;
          const double gi = wi * F_neg_a;
          const double hi = wi * pq_a;
          gM += gi;
          hM += hi;
          r_grad[i] = gi;
          pa_buf[i] = hi;
          d_eta[i] = hi;
        }
        ga_loc[M - 1] += gM;
        ha_loc[M - 1] += hM;
      } else {
        const double au = alpha[m - 1];
        const double av = alpha[m];
        double gu = 0.0, gv = 0.0, hu = 0.0, hv = 0.0;
        if (use_fast[m]) {
          const double edm = ed_neg[m];
          for (; i < seg_end; ++i) {
            const double ei = eptr[i];
            double ll_i, F_neg_a, F_b, pq_a, pq_b;
            middle_row_fast(au + ei, av + ei, edm, ll_i, F_neg_a, F_b, pq_a, pq_b);
            const double wi = wptr[i];
            loc_ll += wi * ll_i;
            const double ga = wi * F_neg_a;
            const double gb = -wi * F_b;
            const double ha = wi * pq_a;
            const double hb = wi * pq_b;
            gu += ga; gv += gb; hu += ha; hv += hb;
            r_grad[i] = ga + gb;
            pa_buf[i] = ha;
            pb_buf[i] = hb;
            d_eta[i] = ha + hb;
          }
        } else {
          for (; i < seg_end; ++i) {
            const double ei = eptr[i];
            double logF_a, F_neg_a, pq_a;
            double logF_neg_b, F_b, pq_b;
            logistic_upper(au + ei, logF_a, F_neg_a, pq_a);
            logistic_lower(av + ei, logF_neg_b, F_b, pq_b);
            const double wi = wptr[i];
            loc_ll += wi * (logF_a + logF_neg_b);
            const double ga = wi * F_neg_a;
            const double gb = -wi * F_b;
            const double ha = wi * pq_a;
            const double hb = wi * pq_b;
            gu += ga; gv += gb; hu += ha; hv += hb;
            r_grad[i] = ga + gb;
            pa_buf[i] = ha;
            pb_buf[i] = hb;
            d_eta[i] = ha + hb;
          }
        }
        ga_loc[m - 1] += gu;
        ga_loc[m] += gv;
        ha_loc[m - 1] += hu;
        ha_loc[m] += hv;
      }
      ++m;
    }
    return loc_ll;
  };

  if (n_threads <= 1 || n_act < 4096) {
    ll += process_chunk(0, n_act, rs.g_a.data(), rs.H_aa_diag.data());
  } else {
#ifdef _OPENMP
    constexpr int kChunk = 2048;
    const int n_chunks = (n_act + kChunk - 1) / kChunk;
    double ll_rows = 0.0;
    std::vector<double> ga_all(static_cast<size_t>(n_threads) * M, 0.0);
    std::vector<double> ha_all(static_cast<size_t>(n_threads) * M, 0.0);

    #pragma omp parallel num_threads(n_threads) reduction(+:ll_rows)
    {
      const int tid = omp_get_thread_num();
      double* ga_loc = ga_all.data() + static_cast<size_t>(tid) * M;
      double* ha_loc = ha_all.data() + static_cast<size_t>(tid) * M;
      #pragma omp for schedule(static)
      for (int c = 0; c < n_chunks; ++c) {
        const int r0 = c * kChunk;
        const int r1 = std::min(r0 + kChunk, n_act);
        ll_rows += process_chunk(r0, r1, ga_loc, ha_loc);
      }
    }
    ll += ll_rows;
    for (int t = 0; t < n_threads; ++t) {
      const double* ga_loc = ga_all.data() + static_cast<size_t>(t) * M;
      const double* ha_loc = ha_all.data() + static_cast<size_t>(t) * M;
      for (int m = 0; m < M; ++m) {
        rs.g_a[m] += ga_loc[m];
        rs.H_aa_diag[m] += ha_loc[m];
      }
    }
#else
    ll += process_chunk(0, n_act, rs.g_a.data(), rs.H_aa_diag.data());
#endif
  }

  rs.obj_unpen = -2.0 * ll;
  if (penalized && p > 0) {
    double quad = 0.0;
    for (int j = 0; j < p; ++j) {
      const double* Pj = P_work.data() + static_cast<size_t>(j) * p;
      double s = 0.0;
      for (int i = 0; i < p; ++i) {
        s += Pj[i] * beta[i];
      }
      quad += beta[j] * s;
    }
    ll -= 0.5 * quad;
  }
  rs.obj = -2.0 * ll;
}

void eval_gb_only(
    const int n_act,
    const int p,
    const std::vector<double>& Xs,
    const std::vector<double>& r_grad,
    const std::vector<double>& beta,
    const std::vector<double>& P_work,
    const bool penalized,
    const int n_threads,
    std::vector<double>& g_b) {
  if (p == 0) return;
  compute_Xt_v(Xs.data(), n_act, p, r_grad.data(), g_b.data(), n_threads);
  if (penalized) {
    for (int j = 0; j < p; ++j) {
      const double* Pj = P_work.data() + static_cast<size_t>(j) * p;
      double pb_j = 0.0;
      for (int i = 0; i < p; ++i) {
        pb_j += Pj[i] * beta[i];
      }
      g_b[j] -= pb_j;
    }
  }
}

// Phase B (Fused single pass over Xs): simultaneously computes g_b, H_ab, H_bb.
void assemble_x_phase(
    const int K,
    const int M,
    const int p,
    const int n_act,
    const std::vector<int>& start,
    const std::vector<double>& Xs,
    const RowEvalState& rs,
    const std::vector<double>& beta,
    const std::vector<double>& P_work,
    const bool penalized,
    const int n_threads,
    XEvalState& xs) {
  if (p == 0) return;

  std::fill(xs.g_b.begin(), xs.g_b.end(), 0.0);
  std::fill(xs.H_ab.begin(), xs.H_ab.end(), 0.0);
  std::fill(xs.H_bb.begin(), xs.H_bb.end(), 0.0);

  const double* __restrict__ Xptr = Xs.data();
  const double* __restrict__ rptr = rs.r_grad.data();
  const double* __restrict__ paptr = rs.pa_buf.data();
  const double* __restrict__ pbptr = rs.pb_buf.data();
  const double* __restrict__ dptr = rs.d_eta.data();

  constexpr int kTile = 256;
  const int n_tiles = (n_act + kTile - 1) / kTile;
  const bool par_tiles = (n_threads > 1 && n_tiles >= 4 &&
                          static_cast<size_t>(n_act) * p >= 60000);

  auto process_tile = [&](const int t,
                          double* X_tile,
                          double* WX_tile,
                          double* gb_loc,
                          double* Hab_loc,
                          double* Hbb_loc) {
    const int r0 = t * kTile;
    const int r1 = std::min(r0 + kTile, n_act);
    const int blen = r1 - r0;

    int m_start = static_cast<int>(
        std::upper_bound(start.begin() + 1, start.begin() + K + 1, r0) -
        (start.begin() + 1));

    const double* __restrict__ dr = dptr + r0;
    const double* __restrict__ rr = rptr + r0;

    for (int j = 0; j < p; ++j) {
      const double* __restrict__ xj = Xptr + static_cast<size_t>(j) * n_act + r0;
      double* __restrict__ xt = X_tile + static_cast<size_t>(j) * blen;
      double* __restrict__ wxt = WX_tile + static_cast<size_t>(j) * blen;
      double gb_j = 0.0;
      for (int r = 0; r < blen; ++r) {
        const double v = xj[r];
        xt[r] = v;
        wxt[r] = dr[r] * v;
        gb_j += v * rr[r];
      }
      gb_loc[j] += gb_j;

      double* __restrict__ hab_j = Hab_loc + static_cast<size_t>(j) * M;
      int m = m_start;
      int i = r0;
      while (i < r1) {
        const int seg_end = std::min(r1, start[m + 1]);
        const int o0 = i - r0;
        const int o1 = seg_end - r0;
        if (m == 0) {
          double acc = 0.0;
          const double* __restrict__ pa_seg = paptr + r0;
          for (int r = o0; r < o1; ++r) acc += xt[r] * pa_seg[r];
          hab_j[0] += acc;
        } else if (m == M) {
          double acc = 0.0;
          const double* __restrict__ pa_seg = paptr + r0;
          for (int r = o0; r < o1; ++r) acc += xt[r] * pa_seg[r];
          hab_j[M - 1] += acc;
        } else {
          double acc_u = 0.0, acc_v = 0.0;
          const double* __restrict__ pa_seg = paptr + r0;
          const double* __restrict__ pb_seg = pbptr + r0;
          for (int r = o0; r < o1; ++r) {
            const double v = xt[r];
            acc_u += v * pa_seg[r];
            acc_v += v * pb_seg[r];
          }
          hab_j[m - 1] += acc_u;
          hab_j[m] += acc_v;
        }
        i = seg_end;
        ++m;
      }
    }

    syrk_weighted_tile_lower_add(X_tile, WX_tile, blen, p, Hbb_loc);
  };

  if (!par_tiles) {
    std::vector<double> X_tile(static_cast<size_t>(kTile) * p);
    std::vector<double> WX_tile(static_cast<size_t>(kTile) * p);
    for (int t = 0; t < n_tiles; ++t) {
      process_tile(t, X_tile.data(), WX_tile.data(),
                   xs.g_b.data(), xs.H_ab.data(), xs.H_bb.data());
    }
  } else {
#ifdef _OPENMP
    const size_t mp = static_cast<size_t>(M) * p;
    const size_t pp = static_cast<size_t>(p) * p;
    std::vector<double> gb_all(static_cast<size_t>(n_threads) * p, 0.0);
    std::vector<double> Hab_all(static_cast<size_t>(n_threads) * mp, 0.0);
    std::vector<double> Hbb_all(static_cast<size_t>(n_threads) * pp, 0.0);

    #pragma omp parallel num_threads(n_threads)
    {
      const int tid = omp_get_thread_num();
      double* gb_loc = gb_all.data() + static_cast<size_t>(tid) * p;
      double* Hab_loc = Hab_all.data() + static_cast<size_t>(tid) * mp;
      double* Hbb_loc = Hbb_all.data() + static_cast<size_t>(tid) * pp;
      std::vector<double> X_tile(static_cast<size_t>(kTile) * p);
      std::vector<double> WX_tile(static_cast<size_t>(kTile) * p);

      #pragma omp for schedule(static)
      for (int t = 0; t < n_tiles; ++t) {
        process_tile(t, X_tile.data(), WX_tile.data(), gb_loc, Hab_loc, Hbb_loc);
      }
    }

    for (int t = 0; t < n_threads; ++t) {
      const double* gb_loc = gb_all.data() + static_cast<size_t>(t) * p;
      const double* Hab_loc = Hab_all.data() + static_cast<size_t>(t) * mp;
      const double* Hbb_loc = Hbb_all.data() + static_cast<size_t>(t) * pp;
      for (int j = 0; j < p; ++j) xs.g_b[j] += gb_loc[j];
      for (size_t k = 0; k < mp; ++k) xs.H_ab[k] += Hab_loc[k];
      for (int j = 0; j < p; ++j) {
        for (int i = j; i < p; ++i) {
          xs.H_bb[static_cast<size_t>(j) * p + i] +=
              Hbb_loc[static_cast<size_t>(j) * p + i];
        }
      }
    }
#else
    std::vector<double> X_tile(static_cast<size_t>(kTile) * p);
    std::vector<double> WX_tile(static_cast<size_t>(kTile) * p);
    for (int t = 0; t < n_tiles; ++t) {
      process_tile(t, X_tile.data(), WX_tile.data(),
                   xs.g_b.data(), xs.H_ab.data(), xs.H_bb.data());
    }
#endif
  }

  if (penalized) {
    for (int j = 0; j < p; ++j) {
      const double* Pj = P_work.data() + static_cast<size_t>(j) * p;
      double pb_j = 0.0;
      for (int i = 0; i < p; ++i) {
        pb_j += Pj[i] * beta[i];
      }
      xs.g_b[j] -= pb_j;
      for (int i = j; i < p; ++i) {
        xs.H_bb[static_cast<size_t>(j) * p + i] += Pj[i];
      }
    }
  }
}

// Factorize symmetric tridiagonal H_aa + lambda * diag_scale into L * D * L^T.
bool factor_tridiag_ldlt(
    const int M,
    const double* diag,
    const double* off,
    const double lambda,
    std::vector<double>& D,
    std::vector<double>& L,
    std::vector<double>& inv_sqrt_D) {
  D.resize(M);
  L.resize(std::max(M - 1, 0));
  inv_sqrt_D.resize(M);

  const double d0 = diag[0] + lambda * std::max(diag[0], 1e-6);
  if (!(d0 > 1e-15 * std::max(1.0, std::abs(diag[0]))) || !std::isfinite(d0)) {
    return false;
  }
  D[0] = d0;
  inv_sqrt_D[0] = 1.0 / std::sqrt(d0);

  for (int m = 0; m < M - 1; ++m) {
    const double em = off[m];
    const double lm = em / D[m];
    L[m] = lm;
    const double am1 = diag[m + 1] + lambda * std::max(diag[m + 1], 1e-6);
    const double dm1 = am1 - lm * em;
    if (!(dm1 > 1e-15 * std::max(1.0, std::abs(am1))) || !std::isfinite(dm1)) {
      return false;
    }
    D[m + 1] = dm1;
    inv_sqrt_D[m + 1] = 1.0 / std::sqrt(dm1);
  }
  return true;
}

// In-place solve (L D L^T) x = b for tridiagonal LDL^T factors.
inline void tridiag_ldlt_solve(
    const int M,
    const double* D,
    const double* L,
    double* x) {
  for (int m = 1; m < M; ++m) {
    x[m] -= L[m - 1] * x[m - 1];
  }
  for (int m = 0; m < M; ++m) {
    x[m] /= D[m];
  }
  for (int m = M - 2; m >= 0; --m) {
    x[m] -= L[m] * x[m + 1];
  }
}

struct SchurFactors {
  std::vector<double> D;
  std::vector<double> L;
  std::vector<double> inv_sqrt_D;
  std::vector<double> yt_g;
  std::vector<double> Yt_ab;
  std::vector<double> S; // lower triangle Cholesky factor Ls
};

bool solve_schur_newton(
    const int M,
    const int p,
    const RowEvalState& rs,
    const XEvalState& xs,
    const double lambda,
    std::vector<double>& delta_a,
    std::vector<double>& delta_b,
    SchurFactors& fac) {
  if (!factor_tridiag_ldlt(
          M, rs.H_aa_diag.data(),
          M > 1 ? rs.H_aa_off.data() : nullptr,
          lambda, fac.D, fac.L, fac.inv_sqrt_D)) {
    return false;
  }

  fac.yt_g.resize(M);
  fac.yt_g[0] = rs.g_a[0];
  for (int m = 1; m < M; ++m) {
    fac.yt_g[m] = rs.g_a[m] - fac.L[m - 1] * fac.yt_g[m - 1];
  }
  for (int m = 0; m < M; ++m) {
    fac.yt_g[m] *= fac.inv_sqrt_D[m];
  }

  delta_a.resize(M);
  delta_b.resize(p);

  if (p == 0) {
    delta_a[M - 1] = fac.yt_g[M - 1] * fac.inv_sqrt_D[M - 1];
    for (int m = M - 2; m >= 0; --m) {
      delta_a[m] = fac.yt_g[m] * fac.inv_sqrt_D[m] - fac.L[m] * delta_a[m + 1];
    }
    return true;
  }

  fac.Yt_ab.resize(static_cast<size_t>(M) * p);
  for (int j = 0; j < p; ++j) {
    const double* hab_j = xs.H_ab.data() + static_cast<size_t>(j) * M;
    double* yj = fac.Yt_ab.data() + static_cast<size_t>(j) * M;
    yj[0] = hab_j[0];
    for (int m = 1; m < M; ++m) {
      yj[m] = hab_j[m] - fac.L[m - 1] * yj[m - 1];
    }
    for (int m = 0; m < M; ++m) {
      yj[m] *= fac.inv_sqrt_D[m];
    }
  }

  fac.S = xs.H_bb;
  if (lambda > 0.0) {
    for (int j = 0; j < p; ++j) {
      double& hjj = fac.S[static_cast<size_t>(j) * p + j];
      hjj += lambda * std::max(hjj, 1e-6);
    }
  }
  {
    const char uplo = 'L';
    const char trans = 'T';
    const double neg_one = -1.0;
    const double one = 1.0;
    F77_CALL(dsyrk)(
        &uplo, &trans, &p, &M, &neg_one, fac.Yt_ab.data(), &M,
        &one, fac.S.data(), &p FCONE FCONE);
  }

  for (int j = 0; j < p; ++j) {
    const double* yj = fac.Yt_ab.data() + static_cast<size_t>(j) * M;
    double dot = 0.0;
    for (int m = 0; m < M; ++m) {
      dot += yj[m] * fac.yt_g[m];
    }
    delta_b[j] = xs.g_b[j] - dot;
  }

  {
    const char uplo = 'L';
    int info = 0;
    F77_CALL(dpotrf)(&uplo, &p, fac.S.data(), &p, &info FCONE);
    if (info != 0) return false;
    const int nrhs = 1;
    F77_CALL(dpotrs)(
        &uplo, &p, &nrhs, fac.S.data(), &p, delta_b.data(), &p, &info FCONE);
    if (info != 0) return false;
  }

  std::vector<double> rhs_a = fac.yt_g;
  {
    const char trans = 'N';
    const double neg_one = -1.0;
    const double one = 1.0;
    const int inc = 1;
    F77_CALL(dgemv)(
        &trans, &M, &p, &neg_one, fac.Yt_ab.data(), &M,
        delta_b.data(), &inc, &one, rhs_a.data(), &inc FCONE);
  }
  delta_a[M - 1] = rhs_a[M - 1] * fac.inv_sqrt_D[M - 1];
  for (int m = M - 2; m >= 0; --m) {
    delta_a[m] = rhs_a[m] * fac.inv_sqrt_D[m] - fac.L[m] * delta_a[m + 1];
  }
  return true;
}

// Apply cached factored Schur inverse H_cache^{-1} * [ra; rb] -> [da; db]
// in O(M*p + p^2) using (D_aa, L_aa, Z = H_aa^{-1} H_ab, Ls = chol(S)).
bool apply_cached_schur_solve(
    const int M,
    const int p,
    const double* D_aa,
    const double* L_aa,
    const double* Z,
    const double* Ls,
    const double* ra,
    const double* rb,
    double* da,
    double* db) {
  std::memcpy(da, ra, static_cast<size_t>(M) * sizeof(double));
  tridiag_ldlt_solve(M, D_aa, L_aa, da); // da = H_aa^{-1} ra

  if (p == 0) return true;

  // rhs_b = rb - Z^T ra = rb - H_ab^T H_aa^{-1} ra
  for (int j = 0; j < p; ++j) {
    const double* zj = Z + static_cast<size_t>(j) * M;
    double dot = 0.0;
    for (int m = 0; m < M; ++m) dot += zj[m] * ra[m];
    db[j] = rb[j] - dot;
  }
  {
    const char uplo = 'L';
    const int nrhs = 1;
    int info = 0;
    F77_CALL(dpotrs)(
        &uplo, &p, &nrhs, const_cast<double*>(Ls), &p, db, &p, &info FCONE);
    if (info != 0) return false;
  }
  // da = H_aa^{-1} ra - Z * db
  {
    const char trans = 'N';
    const double neg_one = -1.0;
    const double one = 1.0;
    const int inc = 1;
    F77_CALL(dgemv)(
        &trans, &M, &p, &neg_one, const_cast<double*>(Z), &M,
        db, &inc, &one, da, &inc FCONE);
  }
  return true;
}

// Compute exact full inverse observed information matrix V = H^{-1}
// in original coordinates using Schur factors (at lambda = 0).
bool compute_exact_vcov_orig(
    const int M,
    const int p,
    const RowEvalState& rs,
    const XEvalState& xs,
    const bool scaled,
    const std::vector<double>& mu,
    const std::vector<double>& inv_sd,
    std::vector<double>& V_orig) {
  const int nv = M + p;
  V_orig.assign(static_cast<size_t>(nv) * nv, 0.0);

  SchurFactors fac;
  std::vector<double> dummy_a, dummy_b;
  if (!solve_schur_newton(M, p, rs, xs, 0.0, dummy_a, dummy_b, fac)) {
    return false;
  }

  // Exact O(M^2) Takahashi tridiagonal inverse recurrence for H_aa^{-1}
  std::vector<double> V_aa(static_cast<size_t>(M) * M, 0.0);
  V_aa[static_cast<size_t>(M - 1) * M + (M - 1)] = 1.0 / fac.D[M - 1];
  for (int i = M - 2; i >= 0; --i) {
    const double li = fac.L[i];
    const double next_diag = V_aa[static_cast<size_t>(i + 1) * M + (i + 1)];
    V_aa[static_cast<size_t>(i) * M + i] = 1.0 / fac.D[i] + li * li * next_diag;
    for (int j = i + 1; j < M; ++j) {
      const double val = -li * V_aa[static_cast<size_t>(j) * M + (i + 1)];
      V_aa[static_cast<size_t>(j) * M + i] = val;
      V_aa[static_cast<size_t>(i) * M + j] = val;
    }
  }

  if (p == 0) {
    V_orig = std::move(V_aa);
    return true;
  }

  std::vector<double> Z_ab(static_cast<size_t>(M) * p);
  for (int j = 0; j < p; ++j) {
    const double* yt_j = fac.Yt_ab.data() + static_cast<size_t>(j) * M;
    double* zj = Z_ab.data() + static_cast<size_t>(j) * M;
    zj[M - 1] = yt_j[M - 1] * fac.inv_sqrt_D[M - 1];
    for (int m = M - 2; m >= 0; --m) {
      zj[m] = yt_j[m] * fac.inv_sqrt_D[m] - fac.L[m] * zj[m + 1];
    }
  }

  std::vector<double> W = Z_ab;
  {
    const char side = 'R';
    const char uplo = 'L';
    const char transa = 'T';
    const char diag = 'N';
    const double one = 1.0;
    F77_CALL(dtrsm)(
        &side, &uplo, &transa, &diag, &M, &p, &one,
        fac.S.data(), &p, W.data(), &M FCONE FCONE FCONE FCONE);
  }
  {
    const char uplo = 'L';
    const char trans = 'N';
    const double one = 1.0;
    F77_CALL(dsyrk)(
        &uplo, &trans, &M, &p, &one, W.data(), &M,
        &one, V_aa.data(), &M FCONE FCONE);
    for (int j = 0; j < M; ++j) {
      for (int i = j + 1; i < M; ++i) {
        V_aa[static_cast<size_t>(i) * M + j] =
            V_aa[static_cast<size_t>(j) * M + i];
      }
    }
  }

  std::vector<double> V_bb = fac.S;
  {
    const char uplo = 'L';
    int info = 0;
    F77_CALL(dpotri)(&uplo, &p, V_bb.data(), &p, &info FCONE);
    if (info != 0) return false;
    for (int j = 0; j < p; ++j) {
      for (int i = j + 1; i < p; ++i) {
        V_bb[static_cast<size_t>(i) * p + j] =
            V_bb[static_cast<size_t>(j) * p + i];
      }
    }
  }

  std::vector<double> V_ab(static_cast<size_t>(M) * p, 0.0);
  {
    const char side = 'R';
    const char uplo = 'L';
    const double neg_one = -1.0;
    const double zero = 0.0;
    F77_CALL(dsymm)(
        &side, &uplo, &M, &p, &neg_one, V_bb.data(), &p,
        Z_ab.data(), &M, &zero, V_ab.data(), &M FCONE FCONE);
  }

  if (!scaled) {
    for (int j = 0; j < M; ++j) {
      for (int i = 0; i < M; ++i) {
        V_orig[static_cast<size_t>(j) * nv + i] = V_aa[static_cast<size_t>(j) * M + i];
      }
    }
    for (int j = 0; j < p; ++j) {
      for (int i = 0; i < M; ++i) {
        const double val = V_ab[static_cast<size_t>(j) * M + i];
        V_orig[static_cast<size_t>(M + j) * nv + i] = val;
        V_orig[static_cast<size_t>(i) * nv + (M + j)] = val;
      }
      for (int i = 0; i < p; ++i) {
        V_orig[static_cast<size_t>(M + j) * nv + (M + i)] = V_bb[static_cast<size_t>(j) * p + i];
      }
    }
  } else {
    std::vector<double> c(p);
    for (int j = 0; j < p; ++j) c[j] = mu[j] * inv_sd[j];

    std::vector<double> v1(p, 0.0);
    for (int j = 0; j < p; ++j) {
      const double cj = c[j];
      const double* vb_j = V_bb.data() + static_cast<size_t>(j) * p;
      for (int i = 0; i < p; ++i) v1[i] += vb_j[i] * cj;
    }
    double s0 = 0.0;
    for (int j = 0; j < p; ++j) s0 += c[j] * v1[j];

    std::vector<double> v2(M, 0.0);
    for (int j = 0; j < p; ++j) {
      const double cj = c[j];
      const double* vab_j = V_ab.data() + static_cast<size_t>(j) * M;
      for (int i = 0; i < M; ++i) v2[i] += vab_j[i] * cj;
    }

    for (int j = 0; j < M; ++j) {
      for (int i = 0; i < M; ++i) {
        V_orig[static_cast<size_t>(j) * nv + i] =
            V_aa[static_cast<size_t>(j) * M + i] - v2[i] - v2[j] + s0;
      }
    }
    for (int j = 0; j < p; ++j) {
      const double isj = inv_sd[j];
      const double v1j = v1[j];
      for (int i = 0; i < M; ++i) {
        const double val = (V_ab[static_cast<size_t>(j) * M + i] - v1j) * isj;
        V_orig[static_cast<size_t>(M + j) * nv + i] = val;
        V_orig[static_cast<size_t>(i) * nv + (M + j)] = val;
      }
    }
    for (int j = 0; j < p; ++j) {
      const double isj = inv_sd[j];
      for (int i = 0; i < p; ++i) {
        V_orig[static_cast<size_t>(M + j) * nv + (M + i)] =
            V_bb[static_cast<size_t>(j) * p + i] * inv_sd[i] * isj;
      }
    }
  }

  for (int j = 0; j < nv; ++j) {
    for (int i = j + 1; i < nv; ++i) {
      const double avg = 0.5 * (
          V_orig[static_cast<size_t>(j) * nv + i] +
          V_orig[static_cast<size_t>(i) * nv + j]);
      V_orig[static_cast<size_t>(j) * nv + i] = avg;
      V_orig[static_cast<size_t>(i) * nv + j] = avg;
    }
  }
  return true;
}

} // namespace

// Factorize an original-scale proportional-odds info.matrix (a_diag, a_sub, ab, b) into
// reusable Schur factors (D_aa, L_aa, Z = H_aa^{-1} H_ab, Ls = chol(S)) for
// 0-dsyrk warm-started bootstrap / FWB refits.
[[cpp11::register]]
list cpp_mostr_factor_schur_cache(
    doubles a_diag,
    doubles a_sub,
    doubles_matrix<> ab,
    doubles_matrix<> b) {
  const int M = static_cast<int>(a_diag.size());
  const int p = b.nrow();

  // Use cpp11::as_sexp() for scalar logicals: on Apple Clang (libc++),
  // writable::logicals({TRUE/FALSE}) resolves to r_vector(R_xlen_t) and
  // leaves the length-1 logical element uninitialized.
  writable::list fail_out(1);
  fail_out[0] = cpp11::as_sexp(false);
  fail_out.names() = {"ok"};

  if (M < 1 || p < 1 || ab.nrow() != M || ab.ncol() != p || b.ncol() != p) {
    return fail_out;
  }
  if (M > 1 && static_cast<int>(a_sub.size()) != M - 1) {
    return fail_out;
  }

  std::vector<double> D, L, inv_sqrt_D;
  if (!factor_tridiag_ldlt(
          M, REAL(SEXP(a_diag)), M > 1 ? REAL(SEXP(a_sub)) : nullptr,
          0.0, D, L, inv_sqrt_D)) {
    return fail_out;
  }

  const double* ab_ptr = REAL(SEXP(ab));
  const double* b_ptr = REAL(SEXP(b));

  // Yt_ab = D^{-1/2} L^{-1} H_ab and Z = H_aa^{-1} H_ab
  std::vector<double> Yt_ab(static_cast<size_t>(M) * p);
  std::vector<double> Z(static_cast<size_t>(M) * p);
  for (int j = 0; j < p; ++j) {
    const double* hab_j = ab_ptr + static_cast<size_t>(j) * M;
    double* yj = Yt_ab.data() + static_cast<size_t>(j) * M;
    yj[0] = hab_j[0];
    for (int m = 1; m < M; ++m) yj[m] = hab_j[m] - L[m - 1] * yj[m - 1];
    for (int m = 0; m < M; ++m) yj[m] *= inv_sqrt_D[m];

    double* zj = Z.data() + static_cast<size_t>(j) * M;
    zj[M - 1] = yj[M - 1] * inv_sqrt_D[M - 1];
    for (int m = M - 2; m >= 0; --m) {
      zj[m] = yj[m] * inv_sqrt_D[m] - L[m] * zj[m + 1];
    }
  }

  // S = b - Yt_ab^T Yt_ab (lower triangle), then Cholesky Ls
  std::vector<double> Ls(static_cast<size_t>(p) * p, 0.0);
  for (int j = 0; j < p; ++j) {
    for (int i = j; i < p; ++i) {
      Ls[static_cast<size_t>(j) * p + i] = b_ptr[static_cast<size_t>(j) * p + i];
    }
  }
  {
    const char uplo = 'L';
    const char trans = 'T';
    const double neg_one = -1.0;
    const double one = 1.0;
    F77_CALL(dsyrk)(
        &uplo, &trans, &p, &M, &neg_one, Yt_ab.data(), &M,
        &one, Ls.data(), &p FCONE FCONE);
    int info = 0;
    F77_CALL(dpotrf)(&uplo, &p, Ls.data(), &p, &info FCONE);
    if (info != 0) return fail_out;
  }

  writable::doubles D_out(M);
  writable::doubles L_out(std::max(M - 1, 0));
  writable::doubles_matrix<> Z_out(M, p);
  writable::doubles_matrix<> Ls_out(p, p);
  std::memcpy(REAL(SEXP(D_out)), D.data(), sizeof(double) * M);
  if (M > 1) std::memcpy(REAL(SEXP(L_out)), L.data(), sizeof(double) * (M - 1));
  std::memcpy(REAL(SEXP(Z_out)), Z.data(), sizeof(double) * static_cast<size_t>(M) * p);
  std::memcpy(REAL(SEXP(Ls_out)), Ls.data(), sizeof(double) * static_cast<size_t>(p) * p);

  writable::list out(5);
  out[0] = cpp11::as_sexp(true);
  out[1] = D_out;
  out[2] = L_out;
  out[3] = Z_out;
  out[4] = Ls_out;
  out.names() = {"ok", "D_aa", "L_aa", "Z", "Ls"};
  return out;
}

// Unified compiled C++ mostr proportional-odds solver:
//   solver_mode:
//     0 = auto:
//         - warm start with Schur cache & !need_final_hess:
//             p >= 30 -> lbfgs_schur_h0 (0 dsyrk, 0 HVPs)
//             p <  30 -> shamanskii (0 dsyrk cached-Schur reuse)
//         - cold start with p >= 100 & n_act >= 2000 -> ncg_froz (1 H_bb + Schur-HVPs)
//         - otherwise -> exact Schur-Newton
//     1 = exact Schur-Newton
//     2 = ncg_froz (frozen-Cholesky Schur Newton-CG)
//     3 = shamanskii (cached-Schur reuse)
//     4 = lbfgs_schur_h0 (cached-Schur preconditioned L-BFGS)
// Every accelerated mode falls back cleanly to exact Schur-Newton on stall/failure.
[[cpp11::register]]
list cpp_mostr_fit(
    doubles_matrix<> x,
    integers y,
    int K,
    doubles weights,
    doubles offset,
    doubles_matrix<> penalty_matrix,
    doubles initial,
    int maxit,
    double objtol,
    double gradtol,
    double paramtol,
    double maxetastep,
    bool compute_vcov,
    bool return_info,
    bool compute_lp,
    int kmid,
    bool scale_grad,
    int n_grad_scale,
    int solver_mode,
    doubles cache_Daa,
    doubles cache_Laa,
    doubles_matrix<> cache_Z,
    doubles_matrix<> cache_Ls,
    int n_threads) {
  const int n = static_cast<int>(y.size());
  const int p = x.ncol();
  if (K < 2) {
    cpp11::stop("The mostr proportional-odds solver requires at least 2 distinct outcome levels.");
  }
  if (p > 0 && x.nrow() != n) {
    cpp11::stop("`x` and `y` must have the same number of rows.");
  }
  const int M = K - 1;
  const int nv = M + p;

  const bool has_weights = weights.size() > 0;
  if (has_weights && static_cast<int>(weights.size()) != n) {
    cpp11::stop("`weights` length must match `y`.");
  }
  const bool has_offset = offset.size() > 0;
  if (has_offset && static_cast<int>(offset.size()) != n) {
    cpp11::stop("`offset` length must match `y`.");
  }
  const bool penalized = (p > 0 && penalty_matrix.nrow() > 0);
  if (penalized && (penalty_matrix.nrow() != p || penalty_matrix.ncol() != p)) {
    cpp11::stop("`penalty_matrix` must be p x p.");
  }
  const bool has_initial = initial.size() > 0;
  if (has_initial && static_cast<int>(initial.size()) != nv) {
    cpp11::stop("`initial` must have length (K - 1) + p.");
  }
  const bool has_cache = (p > 0 &&
      static_cast<int>(cache_Daa.size()) == M &&
      (M == 1 || static_cast<int>(cache_Laa.size()) == M - 1) &&
      cache_Z.nrow() == M && cache_Z.ncol() == p &&
      cache_Ls.nrow() == p && cache_Ls.ncol() == p);
  const bool need_final_hess = compute_vcov || return_info;

  auto make_fail = [&](const char* reason, const int iter_done) {
    // Use cpp11::as_sexp() for scalar outputs to avoid Apple Clang (libc++)
    // resolving single-element braced logicals/integers({x}) to r_vector(R_xlen_t).
    writable::list out(3);
    out[0] = cpp11::as_sexp(true);
    out[1] = cpp11::as_sexp(reason);
    out[2] = cpp11::as_sexp(iter_done);
    out.names() = {"fail", "message", "iter"};
    return out;
  };

  if (maxit <= 0) {
    return make_fail("reached maxit iterations without convergence", 0);
  }

  // Strict zero-oversubscription threading: run single-threaded unless
  // explicitly requested with `n_threads > 1`, respecting OMP_NUM_THREADS and
  // OMP_THREAD_LIMIT without ever mutating global OpenMP state.
  int threads = 1;
#ifdef _OPENMP
  if (n_threads > 1) {
    const int cap = std::min(omp_get_max_threads(), omp_get_thread_limit());
    threads = std::max(1, std::min(n_threads, cap));
  }
#endif

  // 1. Count active (w > 0) observations per state y in 0..K-1
  std::vector<int> counts(K, 0);
  std::vector<double> W_state(K, 0.0);
  int n_act = 0;
  double sumwt = 0.0;
  const int* y_ptr = INTEGER(SEXP(y));
  const double* w_raw = has_weights ? REAL(SEXP(weights)) : nullptr;
  const double* off_raw = has_offset ? REAL(SEXP(offset)) : nullptr;

  for (int i = 0; i < n; ++i) {
    const int yi = y_ptr[i];
    if (yi == NA_INTEGER || yi < 0 || yi >= K) {
      cpp11::stop("`y` must contain 0-based integers in 0..(K-1).");
    }
    const double wi = has_weights ? w_raw[i] : 1.0;
    if (!std::isfinite(wi) || wi < 0.0) {
      cpp11::stop("`weights` must be finite and non-negative.");
    }
    if (wi > 0.0) {
      ++counts[yi];
      W_state[yi] += wi;
      ++n_act;
      sumwt += wi;
    }
  }

  if (n_act < 2 || !(sumwt > 0.0)) {
    return make_fail("insufficient positive-weight observations", 0);
  }
  for (int m = 0; m < K; ++m) {
    if (!(W_state[m] > 0.0)) {
      return make_fail("one or more outcome levels have zero total weight", 0);
    }
  }

  double null_deviance = 0.0;
  for (int m = 0; m < K; ++m) {
    null_deviance -= 2.0 * W_state[m] * std::log(W_state[m] / sumwt);
  }

  // 2. Build state-grouped index mapping
  std::vector<int> start(K + 1, 0);
  for (int m = 0; m < K; ++m) start[m + 1] = start[m] + counts[m];
  std::vector<int> cursor = start;
  std::vector<int> src_idx(n_act);
  std::vector<double> ws(n_act);
  std::vector<double> offs(has_offset ? n_act : 0);
  double mean_offset = 0.0;

  for (int i = 0; i < n; ++i) {
    const double wi = has_weights ? w_raw[i] : 1.0;
    if (wi > 0.0) {
      const int pos = cursor[y_ptr[i]]++;
      src_idx[pos] = i;
      ws[pos] = wi;
      if (has_offset) {
        const double oi = off_raw[i];
        offs[pos] = oi;
        mean_offset += wi * oi;
      }
    }
  }
  if (has_offset) mean_offset /= sumwt;

  const double* x_raw = (p > 0) ? REAL(SEXP(x)) : nullptr;
  const double* P_raw = penalized ? REAL(SEXP(penalty_matrix)) : nullptr;

  // Choose solver mode:
  // Measured on R 4.6.2 / Ryzen AI 9 HX 370 (12C/24T) with OpenMP L2-tiled
  // 4x4 H_bb: exact Schur-Newton beats frozen-Cholesky NCG at p=60 (151ms vs
  // 223ms E2E) and matches rms::orm() to 1e-14 in the exact same iterations,
  // while ncg_froz pulls ahead at very wide p >= 100 (37.7ms vs 43.0ms at p=120).
  int active_mode = solver_mode;
  if (active_mode == 0) {
    if (has_initial && has_cache && !need_final_hess && maxit > 1) {
      active_mode = (p >= 30) ? 4 : 3;
    } else if (!has_initial && p >= 100 && n_act >= 2000 && maxit > 1) {
      active_mode = 2;
    } else {
      active_mode = 1;
    }
  }
  // Cached modes require valid cache & initial; otherwise use Schur-Newton
  if ((active_mode == 3 || active_mode == 4) && !(has_cache && has_initial && p > 0)) {
    active_mode = 1;
  }
  if (active_mode == 2 && p == 0) {
    active_mode = 1;
  }

  // Note: cached-Schur warm-start modes (3, 4) operate directly in the original
  // coordinates of the cached Schur factors (zero centering/scaling overhead!).
  // If they fail to converge, we fall back to centered/scaled exact Schur-Newton.
  std::vector<double> mu(p, 0.0), sd(p, 1.0), inv_sd(p, 1.0);
  std::vector<double> Xs(static_cast<size_t>(n_act) * p);
  std::vector<double> P_work;
  bool is_scaled = false;

  auto prepare_work_matrix = [&](const bool do_scale) {
    is_scaled = do_scale;
    if (p == 0) return;
    const bool par_prep = (threads > 1 && p >= 4 &&
                           static_cast<size_t>(n_act) * p >= 60000);
    if (!do_scale) {
      std::fill(mu.begin(), mu.end(), 0.0);
      std::fill(sd.begin(), sd.end(), 1.0);
      std::fill(inv_sd.begin(), inv_sd.end(), 1.0);
      auto copy_col = [&](const int j) {
        const double* xj_raw = x_raw + static_cast<size_t>(j) * n;
        double* xj_out = Xs.data() + static_cast<size_t>(j) * n_act;
        for (int r = 0; r < n_act; ++r) {
          xj_out[r] = xj_raw[src_idx[r]];
        }
      };
      if (par_prep) {
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(threads)
        for (int j = 0; j < p; ++j) copy_col(j);
#else
        for (int j = 0; j < p; ++j) copy_col(j);
#endif
      } else {
        for (int j = 0; j < p; ++j) copy_col(j);
      }
      if (penalized) {
        P_work.assign(P_raw, P_raw + static_cast<size_t>(p) * p);
      }
    } else {
      auto scale_col = [&](const int j) {
        const double* xj_raw = x_raw + static_cast<size_t>(j) * n;
        double* xj_out = Xs.data() + static_cast<size_t>(j) * n_act;
        double s1 = 0.0;
        for (int r = 0; r < n_act; ++r) {
          const double v = xj_raw[src_idx[r]];
          xj_out[r] = v;
          s1 += ws[r] * v;
        }
        const double mj = s1 / sumwt;
        mu[j] = mj;
        double s2 = 0.0;
        for (int r = 0; r < n_act; ++r) {
          const double d = xj_out[r] - mj;
          xj_out[r] = d;
          s2 += ws[r] * d * d;
        }
        const double sj = std::sqrt(s2 / sumwt);
        if (sj > 1e-12 * std::max(1.0, std::abs(mj))) {
          sd[j] = sj;
          const double isj = 1.0 / sj;
          inv_sd[j] = isj;
          for (int r = 0; r < n_act; ++r) {
            xj_out[r] *= isj;
          }
        } else {
          sd[j] = 0.0;
          inv_sd[j] = 1.0;
        }
      };
      if (par_prep) {
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(threads)
        for (int j = 0; j < p; ++j) scale_col(j);
#else
        for (int j = 0; j < p; ++j) scale_col(j);
#endif
      } else {
        for (int j = 0; j < p; ++j) scale_col(j);
      }
      if (penalized) {
        P_work.resize(static_cast<size_t>(p) * p);
        for (int j = 0; j < p; ++j) {
          for (int i = 0; i < p; ++i) {
            P_work[static_cast<size_t>(j) * p + i] =
                P_raw[static_cast<size_t>(j) * p + i] * inv_sd[i] * inv_sd[j];
          }
        }
      }
    }
  };

  const bool start_unscaled = (active_mode == 3 || active_mode == 4);
  prepare_work_matrix(!start_unscaled);
  if (!penalized && p > 0) {
    // Reject constant / zero-variance columns (e.g. a dropped factor level in
    // a bootstrap resample) so the fit reports a singular-matrix failure
    // instead of leaving a stale warm-start coefficient via ridge damping.
    // The warm-started cached-Schur modes (3, 4) work on unscaled columns,
    // where sd is not computed, so measure the weighted spread here with the
    // same threshold scale_col() uses; without it those modes converged and
    // returned the warm-start value of the unidentified coefficient.
    for (int j = 0; j < p; ++j) {
      bool constant = false;
      if (start_unscaled) {
        const double* xj = Xs.data() + static_cast<size_t>(j) * n_act;
        double s1 = 0.0;
        for (int r = 0; r < n_act; ++r) s1 += ws[r] * xj[r];
        const double mj = s1 / sumwt;
        double s2 = 0.0;
        for (int r = 0; r < n_act; ++r) {
          const double d = xj[r] - mj;
          s2 += ws[r] * d * d;
        }
        constant = !(std::sqrt(s2 / sumwt) > 1e-12 * std::max(1.0, std::abs(mj)));
      } else {
        constant = (sd[j] == 0.0);
      }
      if (constant) {
        return make_fail("design matrix has a constant or zero-variance column", 0);
      }
    }
  }
  for (int j = 0; j < p; ++j) {
    if (sd[j] == 0.0) sd[j] = 1.0;
  }

  std::vector<double> alpha(M, 0.0), beta(p, 0.0);
  auto set_initial_params = [&]() {
    if (!has_initial) {
      double cum_upper = 0.0;
      for (int m = M - 1; m >= 0; --m) {
        cum_upper += W_state[m + 1];
        const double prob = cum_upper / sumwt;
        alpha[m] = std::log(prob / (1.0 - prob)) - mean_offset;
      }
      std::fill(beta.begin(), beta.end(), 0.0);
    } else {
      const double* init_ptr = REAL(SEXP(initial));
      double shift = 0.0;
      for (int j = 0; j < p; ++j) {
        const double bj_orig = init_ptr[M + j];
        beta[j] = bj_orig * sd[j];
        shift += mu[j] * bj_orig;
      }
      for (int m = 0; m < M; ++m) {
        alpha[m] = init_ptr[m] + shift;
      }
      for (int m = 1; m < M; ++m) {
        if (!(alpha[m - 1] > alpha[m])) {
          cpp11::stop("Initial intercepts must be in strictly descending order.");
        }
      }
    }
  };
  set_initial_params();

  std::vector<double> eta(n_act, 0.0);
  compute_eta(
      Xs.data(), n_act, p, beta.data(), offs.data(), has_offset,
      eta.data(), threads);

  RowEvalState rs, rs_try;
  rs.init(n_act, M);
  rs_try.init(n_act, M);
  XEvalState xs;
  xs.init(M, p);

  eval_rows_phase(
      K, M, p, n_act, start, W_state, ws, alpha, beta, eta,
      P_work, penalized, threads, rs);

  bool x_hess_valid = false;
  double score_test = NA_REAL;
  int iter_done = 0;
  bool converged = false;

  const double n_for_grad = (n_grad_scale > 0) ? static_cast<double>(n_grad_scale) : static_cast<double>(n);
  const double base_eff_gradtol = gradtol * (n_for_grad / 1000.0);
  // Warm-started refits start near the MLE where `rms`'s loose pre-step
  // gradtol (~1e-3) can stop one quadratic Newton step early; cap warm-start
  // pre-step gradtol at 1e-5 so the final Newton step reaches < 1e-11.
  const double eff_gradtol = has_initial ? std::min(base_eff_gradtol, 1e-5) : base_eff_gradtol;
  const double tiny_grad = 1e-13 * std::max(1.0, n_for_grad / 1000.0);

  auto max_conv_grad = [&]() -> double {
    double gm = 0.0;
    if (scale_grad || !is_scaled) {
      for (int m = 0; m < M; ++m) gm = std::max(gm, std::abs(rs.g_a[m]));
      for (int j = 0; j < p; ++j) gm = std::max(gm, std::abs(xs.g_b[j]));
      return gm;
    }
    double sum_ga = 0.0;
    for (int m = 0; m < M; ++m) {
      const double v = rs.g_a[m];
      sum_ga += v;
      gm = std::max(gm, std::abs(v));
    }
    for (int j = 0; j < p; ++j) {
      gm = std::max(gm, std::abs(mu[j] * sum_ga + sd[j] * xs.g_b[j]));
    }
    return gm;
  };

  auto compute_orig_delta_max = [&](const std::vector<double>& da,
                                    const std::vector<double>& db) -> double {
    double shift_d = 0.0;
    double mx = 0.0;
    for (int j = 0; j < p; ++j) {
      const double db_o = db[j] * inv_sd[j];
      mx = std::max(mx, std::abs(db_o));
      shift_d += mu[j] * db_o;
    }
    for (int m = 0; m < M; ++m) {
      mx = std::max(mx, std::abs(da[m] - shift_d));
    }
    return mx;
  };

  std::vector<double> xdelta(n_act, 0.0);
  std::vector<double> alpha_try(M), beta_try(p), eta_try(n_act);

  auto compute_first_feasible_step = [&](const std::vector<double>& da,
                                         const std::vector<double>& db) -> double {
    double max_da = 0.0;
    double max_xd = 0.0;
    if (scale_grad || !is_scaled) {
      for (int m = 0; m < M; ++m) max_da = std::max(max_da, std::abs(da[m]));
      for (int i = 0; i < n_act; ++i) max_xd = std::max(max_xd, std::abs(xdelta[i]));
    } else {
      double shift_d = 0.0;
      for (int j = 0; j < p; ++j) shift_d += mu[j] * (db[j] * inv_sd[j]);
      for (int m = 0; m < M; ++m) max_da = std::max(max_da, std::abs(da[m] - shift_d));
      for (int i = 0; i < n_act; ++i) max_xd = std::max(max_xd, std::abs(xdelta[i] + shift_d));
    }
    const double eta_shift = max_da + max_xd;
    double step = 1.0;
    for (int h = 0; h < 35; ++h) {
      bool ok = (step * eta_shift <= maxetastep);
      if (ok) {
        for (int m = 1; m < M; ++m) {
          if (!((alpha[m - 1] + step * da[m - 1]) >
                (alpha[m] + step * da[m]))) {
            ok = false;
            break;
          }
        }
      }
      if (ok) return step;
      step *= 0.5;
    }
    return step;
  };

  auto accept_line_search = [&](const std::vector<double>& da,
                                const std::vector<double>& db,
                                double& accepted_step,
                                bool& rows_evaluated) -> bool {
    if (p > 0) {
      compute_eta(
          Xs.data(), n_act, p, db.data(), nullptr, false,
          xdelta.data(), threads);
    } else {
      std::fill(xdelta.begin(), xdelta.end(), 0.0);
    }
    double step = compute_first_feasible_step(da, db);
    const double old_obj = rs.obj;
    const double round_floor = 1e-11 * std::max(1.0, std::abs(old_obj));
    const double obj_slack = std::max(
        std::min(objtol / 10.0, 1e-6 * std::max(1.0, std::abs(old_obj))),
        round_floor);

    for (int ls = 0; ls < 25; ++ls) {
      for (int m = 0; m < M; ++m) alpha_try[m] = alpha[m] + step * da[m];
      for (int j = 0; j < p; ++j) beta_try[j] = beta[j] + step * db[j];
      bool ordered_ok = true;
      for (int m = 1; m < M; ++m) {
        if (!(alpha_try[m - 1] > alpha_try[m])) {
          ordered_ok = false;
          break;
        }
      }
      if (ordered_ok) {
        for (int i = 0; i < n_act; ++i) eta_try[i] = eta[i] + step * xdelta[i];
        double new_obj;
        if (ls == 0) {
          eval_rows_phase(
              K, M, p, n_act, start, W_state, ws, alpha_try, beta_try,
              eta_try, P_work, penalized, threads, rs_try);
          new_obj = rs_try.obj;
        } else {
          new_obj = eval_deviance_only(
              K, M, p, start, W_state, ws, alpha_try, beta_try, eta_try,
              P_work, penalized, threads);
        }
        if (std::isfinite(new_obj) && new_obj <= old_obj + obj_slack) {
          accepted_step = step;
          rows_evaluated = (ls == 0);
          return true;
        }
      }
      step *= 0.5;
      if (step < 1e-12) break;
    }
    return false;
  };

  // Helper: Exact Schur-Newton loop (used directly for mode 1 and as fallback)
  auto run_exact_schur_newton = [&](const int start_iter, const int max_iters) -> bool {
    SchurFactors fac;
    std::vector<double> delta_a(M), delta_b(p);
    double lambda = 0.0;

    for (int iter = start_iter; iter <= max_iters; ++iter) {
      cpp11::check_user_interrupt();
      iter_done = iter;

      if (!x_hess_valid) {
        assemble_x_phase(
            K, M, p, n_act, start, Xs, rs, beta, P_work, penalized, threads, xs);
        x_hess_valid = true;
      }

      const double g_max_before = max_conv_grad();
      if (g_max_before <= tiny_grad) {
        converged = true;
        iter_done = iter - 1;
        return true;
      }

      bool solved = false;
      bool used_damping = false;
      double try_lambda = lambda;
      double g_dot_d = 0.0;

      for (int damp_try = 0; damp_try < 25; ++damp_try) {
        if (solve_schur_newton(M, p, rs, xs, try_lambda, delta_a, delta_b, fac)) {
          g_dot_d = 0.0;
          for (int m = 0; m < M; ++m) g_dot_d += rs.g_a[m] * delta_a[m];
          for (int j = 0; j < p; ++j) g_dot_d += xs.g_b[j] * delta_b[j];
          if (std::isfinite(g_dot_d) && g_dot_d > 0.0) {
            solved = true;
            used_damping = (try_lambda > 0.0);
            break;
          }
        }
        try_lambda = (try_lambda == 0.0) ? 1e-6 : try_lambda * 10.0;
        if (try_lambda > 1e12) break;
      }
      if (!solved) return false;

      if (iter == 1 && !has_initial && !used_damping && p > 0) {
        score_test = g_dot_d;
      }

      const double old_obj = rs.obj;
      bool step_accepted = false;
      bool rows_evaluated = false;
      double accepted_step = 0.0;

      for (int lm_retry = 0; lm_retry < 12 && !step_accepted; ++lm_retry) {
        if (lm_retry > 0) {
          try_lambda = (try_lambda == 0.0) ? 1e-4 : try_lambda * 10.0;
          if (try_lambda > 1e12) break;
          if (!solve_schur_newton(M, p, rs, xs, try_lambda, delta_a, delta_b, fac)) {
            continue;
          }
          g_dot_d = 0.0;
          for (int m = 0; m < M; ++m) g_dot_d += rs.g_a[m] * delta_a[m];
          for (int j = 0; j < p; ++j) g_dot_d += xs.g_b[j] * delta_b[j];
          if (!(g_dot_d > 0.0) || !std::isfinite(g_dot_d)) continue;
          used_damping = true;
        }
        if (accept_line_search(delta_a, delta_b, accepted_step, rows_evaluated)) {
          step_accepted = true;
        }
      }
      if (!step_accepted) return false;

      alpha.swap(alpha_try);
      beta.swap(beta_try);
      eta.swap(eta_try);
      if (rows_evaluated) {
        std::swap(rs, rs_try);
      } else {
        eval_rows_phase(
            K, M, p, n_act, start, W_state, ws, alpha, beta, eta,
            P_work, penalized, threads, rs);
      }
      x_hess_valid = false;

      if (used_damping) {
        lambda = (accepted_step >= 0.5) ? (try_lambda * 0.1) : try_lambda;
        if (lambda < 1e-8) lambda = 0.0;
      } else {
        lambda = 0.0;
      }

      double max_scaled = 0.0;
      for (int m = 0; m < M; ++m) max_scaled = std::max(max_scaled, std::abs(alpha[m]));
      for (int j = 0; j < p; ++j) max_scaled = std::max(max_scaled, std::abs(beta[j]));
      if (!std::isfinite(max_scaled) || max_scaled > 500.0) return false;

      const double dobj = old_obj - rs.obj;
      const double max_delta_orig = compute_orig_delta_max(delta_a, delta_b);
      const double conv_slack = std::max(
          objtol / 10.0, 1e-11 * std::max(1.0, std::abs(old_obj)));
      const bool rms_conv =
          (rs.obj <= old_obj + conv_slack) &&
          (dobj < std::max(objtol, conv_slack)) &&
          (g_max_before < eff_gradtol) &&
          (max_delta_orig < paramtol);

      if (rms_conv) {
        if (!penalized && used_damping && !need_final_hess) {
          // Verify final Hessian is non-singular without ridge damping (e.g.,
          // linearly dependent columns on a bootstrap resample).
          assemble_x_phase(
              K, M, p, n_act, start, Xs, rs, beta, P_work, penalized, threads, xs);
          x_hess_valid = true;
          if (!solve_schur_newton(M, p, rs, xs, 0.0, delta_a, delta_b, fac)) {
            return false;
          }
        } else if (!need_final_hess) {
          eval_gb_only(n_act, p, Xs, rs.r_grad, beta, P_work, penalized, threads, xs.g_b);
        } else {
          assemble_x_phase(
              K, M, p, n_act, start, Xs, rs, beta, P_work, penalized, threads, xs);
          x_hess_valid = true;
        }
        converged = true;
        return true;
      }
    }
    return false;
  };

  // Mode 2: Preconditioned Frozen-Cholesky Schur Newton-CG for cold wide p >= 100
  auto run_ncg_froz = [&]() -> bool {
    SchurFactors fac0;
    std::vector<double> delta_a(M), delta_b(p);

    // Step 1: exact Schur-Newton step using initial H_bb & Cholesky L0 of S_0!
    assemble_x_phase(
        K, M, p, n_act, start, Xs, rs, beta, P_work, penalized, threads, xs);
    x_hess_valid = true;
    const double g_max_0 = max_conv_grad();
    if (g_max_0 <= tiny_grad) {
      converged = true;
      iter_done = 0;
      return true;
    }

    if (!solve_schur_newton(M, p, rs, xs, 0.0, delta_a, delta_b, fac0)) {
      return false; // fallback to damped exact Schur-Newton
    }
    std::vector<double> L0 = fac0.S; // frozen lower-triangular Cholesky of S_0

    double g_dot_d0 = 0.0;
    for (int m = 0; m < M; ++m) g_dot_d0 += rs.g_a[m] * delta_a[m];
    for (int j = 0; j < p; ++j) g_dot_d0 += xs.g_b[j] * delta_b[j];
    if (!(g_dot_d0 > 0.0) || !std::isfinite(g_dot_d0)) return false;
    if (!has_initial && p > 0) score_test = g_dot_d0;

    {
      const double old_obj = rs.obj;
      double accepted_step = 0.0;
      bool rows_evaluated = false;
      if (!accept_line_search(delta_a, delta_b, accepted_step, rows_evaluated)) {
        return false;
      }
      alpha.swap(alpha_try);
      beta.swap(beta_try);
      eta.swap(eta_try);
      if (rows_evaluated) std::swap(rs, rs_try);
      else eval_rows_phase(K, M, p, n_act, start, W_state, ws, alpha, beta, eta,
                           P_work, penalized, threads, rs);
      x_hess_valid = false;
      iter_done = 1;

      const double dobj = old_obj - rs.obj;
      const double conv_slack = std::max(
          objtol / 10.0, 1e-11 * std::max(1.0, std::abs(old_obj)));
      if ((rs.obj <= old_obj + conv_slack) &&
          (dobj < std::max(objtol, conv_slack)) &&
          (g_max_0 < eff_gradtol) &&
          (compute_orig_delta_max(delta_a, delta_b) < paramtol)) {
        converged = true;
        return true;
      }
    }

    // Subsequent iterations: matrix-free Schur-HVP CG preconditioned by L0
    std::vector<double> D_cur, L_cur, inv_sq_cur;
    std::vector<double> a_inv_ga(M), tmp_n(n_act), tmp_n2(n_act), tmp_M(M);
    std::vector<double> rhs_b(p), x_cg(p), r_cg(p), z_cg(p), p_cg(p), Ap_cg(p);
    double g0_norm = -1.0;

    // Helper: accumulate q_m = (H_ab * u)_m across state slices
    auto accum_Hab_u = [&](const std::vector<double>& u, std::vector<double>& out_M) {
      std::fill(out_M.begin(), out_M.end(), 0.0);
      const double* paptr = rs.pa_buf.data();
      const double* pbptr = rs.pb_buf.data();
      {
        double acc = 0.0;
        const int e = start[1];
        for (int i = 0; i < e; ++i) acc += paptr[i] * u[i];
        out_M[0] += acc;
      }
      for (int m = 1; m < M; ++m) {
        const int s = start[m], e = start[m + 1];
        double au = 0.0, av = 0.0;
        for (int i = s; i < e; ++i) {
          au += paptr[i] * u[i];
          av += pbptr[i] * u[i];
        }
        out_M[m - 1] += au;
        out_M[m] += av;
      }
      {
        double acc = 0.0;
        const int s = start[M], e = start[K];
        for (int i = s; i < e; ++i) acc += paptr[i] * u[i];
        out_M[M - 1] += acc;
      }
    };

    // Helper: compute tmp_n[i] = pa[i] * v_M[u_i] + pb[i] * v_M[v_i]
    auto scatter_Hab_t = [&](const std::vector<double>& v_M, std::vector<double>& out_n) {
      const double* paptr = rs.pa_buf.data();
      const double* pbptr = rs.pb_buf.data();
      {
        const double v0 = v_M[0];
        const int e = start[1];
        for (int i = 0; i < e; ++i) out_n[i] = paptr[i] * v0;
      }
      for (int m = 1; m < M; ++m) {
        const double vu = v_M[m - 1], vv = v_M[m];
        const int s = start[m], e = start[m + 1];
        for (int i = s; i < e; ++i) out_n[i] = paptr[i] * vu + pbptr[i] * vv;
      }
      {
        const double vM = v_M[M - 1];
        const int s = start[M], e = start[K];
        for (int i = s; i < e; ++i) out_n[i] = paptr[i] * vM;
      }
    };

    auto apply_schur_hvp = [&](const std::vector<double>& v, std::vector<double>& Av) {
      // u = Xs * v
      compute_eta(Xs.data(), n_act, p, v.data(), nullptr, false, tmp_n.data(), threads);
      // tmp_M = H_aa^{-1} (H_ab * u)
      accum_Hab_u(tmp_n, tmp_M);
      tridiag_ldlt_solve(M, D_cur.data(), M > 1 ? L_cur.data() : nullptr, tmp_M.data());
      // w_i = d_eta[i] * u[i] - (pa[i] * tmp_M[u_i] + pb[i] * tmp_M[v_i])
      scatter_Hab_t(tmp_M, tmp_n2);
      const double* dptr = rs.d_eta.data();
      for (int i = 0; i < n_act; ++i) {
        tmp_n2[i] = dptr[i] * tmp_n[i] - tmp_n2[i];
      }
      compute_Xt_v(Xs.data(), n_act, p, tmp_n2.data(), Av.data(), threads);
      if (penalized) {
        for (int j = 0; j < p; ++j) {
          const double* Pj = P_work.data() + static_cast<size_t>(j) * p;
          double s = 0.0;
          for (int i = 0; i < p; ++i) s += Pj[i] * v[i];
          Av[j] += s;
        }
      }
    };

    auto apply_precond = [&](const std::vector<double>& in, std::vector<double>& out) {
      out = in;
      const char uplo = 'L';
      const int nrhs = 1;
      int info = 0;
      F77_CALL(dpotrs)(&uplo, &p, &nrhs, L0.data(), &p, out.data(), &p, &info FCONE);
    };

    for (int iter = 2; iter <= maxit; ++iter) {
      cpp11::check_user_interrupt();
      iter_done = iter;

      // Compute g_b only (O(np), no H_bb!)
      eval_gb_only(n_act, p, Xs, rs.r_grad, beta, P_work, penalized, threads, xs.g_b);
      const double g_max_before = max_conv_grad();
      if (g_max_before <= tiny_grad) {
        converged = true;
        iter_done = iter - 1;
        return true;
      }

      if (!factor_tridiag_ldlt(
              M, rs.H_aa_diag.data(), M > 1 ? rs.H_aa_off.data() : nullptr,
              0.0, D_cur, L_cur, inv_sq_cur)) {
        return false;
      }

      // rhs_b = g_b - H_ab^T H_aa^{-1} g_a
      a_inv_ga = rs.g_a;
      tridiag_ldlt_solve(M, D_cur.data(), M > 1 ? L_cur.data() : nullptr, a_inv_ga.data());
      scatter_Hab_t(a_inv_ga, tmp_n);
      compute_Xt_v(Xs.data(), n_act, p, tmp_n.data(), rhs_b.data(), threads);
      double rhs_sq = 0.0;
      for (int j = 0; j < p; ++j) {
        rhs_b[j] = xs.g_b[j] - rhs_b[j];
        rhs_sq += rhs_b[j] * rhs_b[j];
      }
      const double rhs_norm = std::sqrt(rhs_sq);
      if (g0_norm < 0.0) g0_norm = std::max(1e-15, rhs_norm);

      // Tighten CG on the final step (g_max_before < eff_gradtol) so the final
      // Newton step matches exact Schur-Newton to ~1e-13!
      const double eta_ew = (g_max_before < eff_gradtol * 10.0)
          ? 1e-10
          : std::min(0.05, std::sqrt(rhs_norm / g0_norm));
      const double cg_tol = std::max(1e-13, std::min(eta_ew, 0.25) * rhs_norm);
      const int max_cg = std::min(p + 5, 80);

      std::fill(x_cg.begin(), x_cg.end(), 0.0);
      r_cg = rhs_b;
      apply_precond(r_cg, z_cg);
      p_cg = z_cg;
      double rz_old = 0.0;
      for (int j = 0; j < p; ++j) rz_old += r_cg[j] * z_cg[j];

      if (rhs_norm > 1e-15) {
        for (int cg = 0; cg < max_cg; ++cg) {
          apply_schur_hvp(p_cg, Ap_cg);
          double pAp = 0.0;
          for (int j = 0; j < p; ++j) pAp += p_cg[j] * Ap_cg[j];
          if (!(pAp > 1e-30)) {
            if (cg == 0) x_cg = z_cg;
            break;
          }
          const double alpha_cg = rz_old / pAp;
          double r_sq = 0.0;
          for (int j = 0; j < p; ++j) {
            x_cg[j] += alpha_cg * p_cg[j];
            r_cg[j] -= alpha_cg * Ap_cg[j];
            r_sq += r_cg[j] * r_cg[j];
          }
          if (std::sqrt(r_sq) <= cg_tol) break;
          apply_precond(r_cg, z_cg);
          double rz_new = 0.0;
          for (int j = 0; j < p; ++j) rz_new += r_cg[j] * z_cg[j];
          if (!(rz_new > 0.0) || !(rz_old > 0.0)) break;
          const double beta_cg = rz_new / rz_old;
          for (int j = 0; j < p; ++j) p_cg[j] = z_cg[j] + beta_cg * p_cg[j];
          rz_old = rz_new;
        }
      }

      // Recover delta_a = H_aa^{-1} (g_a - H_ab * x_cg)
      delta_b = x_cg;
      compute_eta(Xs.data(), n_act, p, delta_b.data(), nullptr, false, tmp_n.data(), threads);
      accum_Hab_u(tmp_n, tmp_M);
      tridiag_ldlt_solve(M, D_cur.data(), M > 1 ? L_cur.data() : nullptr, tmp_M.data());
      for (int m = 0; m < M; ++m) delta_a[m] = a_inv_ga[m] - tmp_M[m];

      double g_dot_d = 0.0;
      for (int m = 0; m < M; ++m) g_dot_d += rs.g_a[m] * delta_a[m];
      for (int j = 0; j < p; ++j) g_dot_d += xs.g_b[j] * delta_b[j];
      if (!(g_dot_d > 0.0) || !std::isfinite(g_dot_d)) return false;

      const double old_obj = rs.obj;
      double accepted_step = 0.0;
      bool rows_evaluated = false;
      if (!accept_line_search(delta_a, delta_b, accepted_step, rows_evaluated)) {
        return false;
      }

      alpha.swap(alpha_try);
      beta.swap(beta_try);
      eta.swap(eta_try);
      if (rows_evaluated) std::swap(rs, rs_try);
      else eval_rows_phase(K, M, p, n_act, start, W_state, ws, alpha, beta, eta,
                           P_work, penalized, threads, rs);
      x_hess_valid = false;

      double max_scaled = 0.0;
      for (int m = 0; m < M; ++m) max_scaled = std::max(max_scaled, std::abs(alpha[m]));
      for (int j = 0; j < p; ++j) max_scaled = std::max(max_scaled, std::abs(beta[j]));
      if (!std::isfinite(max_scaled) || max_scaled > 500.0) return false;

      const double dobj = old_obj - rs.obj;
      const double max_delta_orig = compute_orig_delta_max(delta_a, delta_b);
      const double conv_slack = std::max(
          objtol / 10.0, 1e-11 * std::max(1.0, std::abs(old_obj)));
      const bool rms_conv =
          (rs.obj <= old_obj + conv_slack) &&
          (dobj < std::max(objtol, conv_slack)) &&
          (g_max_before < eff_gradtol) &&
          (max_delta_orig < paramtol);

      if (rms_conv) {
        if (!need_final_hess) {
          eval_gb_only(n_act, p, Xs, rs.r_grad, beta, P_work, penalized, threads, xs.g_b);
        }
        converged = true;
        return true;
      }
    }
    return false;
  };

  // Mode 3: 0-dsyrk Cached-Schur Shamanskii (warm-start bootstrap/FWB for p < 30)
  auto run_cached_shamanskii = [&]() -> bool {
    const double* D_ptr = REAL(SEXP(cache_Daa));
    const double* L_ptr = (M > 1) ? REAL(SEXP(cache_Laa)) : nullptr;
    const double* Z_ptr = REAL(SEXP(cache_Z));
    const double* Ls_ptr = REAL(SEXP(cache_Ls));

    std::vector<double> delta_a(M), delta_b(p);
    eval_gb_only(n_act, p, Xs, rs.r_grad, beta, P_work, penalized, threads, xs.g_b);
    double prev_g = std::numeric_limits<double>::infinity();

    for (int iter = 1; iter <= maxit; ++iter) {
      cpp11::check_user_interrupt();
      iter_done = iter;
      const double g_max_before = max_conv_grad();
      if (g_max_before <= tiny_grad) {
        converged = true;
        iter_done = iter - 1;
        return true;
      }
      // If cached chord stalls (slow reduction after 2+ steps), fall back to exact Newton
      if (iter >= 3 && g_max_before > 0.6 * prev_g) {
        return false;
      }
      if (!apply_cached_schur_solve(
              M, p, D_ptr, L_ptr, Z_ptr, Ls_ptr,
              rs.g_a.data(), xs.g_b.data(), delta_a.data(), delta_b.data())) {
        return false;
      }
      double g_dot_d = 0.0;
      for (int m = 0; m < M; ++m) g_dot_d += rs.g_a[m] * delta_a[m];
      for (int j = 0; j < p; ++j) g_dot_d += xs.g_b[j] * delta_b[j];
      if (!(g_dot_d > 0.0) || !std::isfinite(g_dot_d)) return false;

      const double old_obj = rs.obj;
      double accepted_step = 0.0;
      bool rows_evaluated = false;
      if (!accept_line_search(delta_a, delta_b, accepted_step, rows_evaluated)) {
        return false;
      }
      alpha.swap(alpha_try);
      beta.swap(beta_try);
      eta.swap(eta_try);
      if (rows_evaluated) std::swap(rs, rs_try);
      else eval_rows_phase(K, M, p, n_act, start, W_state, ws, alpha, beta, eta,
                           P_work, penalized, threads, rs);
      x_hess_valid = false;
      eval_gb_only(n_act, p, Xs, rs.r_grad, beta, P_work, penalized, threads, xs.g_b);

      const double dobj = old_obj - rs.obj;
      const double conv_slack = std::max(
          objtol / 10.0, 1e-11 * std::max(1.0, std::abs(old_obj)));
      const double g_max_after = max_conv_grad();
      // Cached-Schur steps converge linearly rather than quadratically, so
      // require a tighter post-step gradient than rms's pre-step eff_gradtol
      // (which gets one extra quadratic Newton polish step).
      const double cached_gtol = std::min(eff_gradtol, 1e-11);
      if ((rs.obj <= old_obj + conv_slack) &&
          (dobj < std::max(objtol, conv_slack)) &&
          (g_max_after < cached_gtol) &&
          (compute_orig_delta_max(delta_a, delta_b) < paramtol)) {
        converged = true;
        return true;
      }
      if (accepted_step < 1.0) return false;
      prev_g = g_max_before;
    }
    return false;
  };

  // Mode 4: 0-dsyrk Cached-Schur Preconditioned L-BFGS (warm-start for p >= 30)
  auto run_cached_lbfgs_h0 = [&]() -> bool {
    const double* D_ptr = REAL(SEXP(cache_Daa));
    const double* L_ptr = (M > 1) ? REAL(SEXP(cache_Laa)) : nullptr;
    const double* Z_ptr = REAL(SEXP(cache_Z));
    const double* Ls_ptr = REAL(SEXP(cache_Ls));

    constexpr int m_hist = 10;
    std::vector<std::vector<double>> s_hist(m_hist, std::vector<double>(nv));
    std::vector<std::vector<double>> y_hist(m_hist, std::vector<double>(nv));
    std::vector<double> rho_hist(m_hist, 0.0), alpha_lb(m_hist, 0.0);
    int hist_len = 0, hist_head = 0;

    std::vector<double> q(nv), r_vec(nv), delta_a(M), delta_b(p);
    std::vector<double> theta_prev(nv), g_prev(nv); // descent gradient = -ascent

    eval_gb_only(n_act, p, Xs, rs.r_grad, beta, P_work, penalized, threads, xs.g_b);

    auto pack_theta = [&](std::vector<double>& out) {
      for (int m = 0; m < M; ++m) out[m] = alpha[m];
      for (int j = 0; j < p; ++j) out[M + j] = beta[j];
    };
    auto pack_neg_grad = [&](std::vector<double>& out) {
      for (int m = 0; m < M; ++m) out[m] = -rs.g_a[m];
      for (int j = 0; j < p; ++j) out[M + j] = -xs.g_b[j];
    };

    for (int iter = 1; iter <= maxit; ++iter) {
      cpp11::check_user_interrupt();
      iter_done = iter;
      const double g_max_before = max_conv_grad();
      if (g_max_before <= tiny_grad) {
        converged = true;
        iter_done = iter - 1;
        return true;
      }

      // Two-loop L-BFGS on descent gradient q = -g_ascent with H_0^{-1} = cache
      pack_neg_grad(q);
      for (int i = hist_len - 1; i >= 0; --i) {
        const int idx = (hist_head - hist_len + i + m_hist) % m_hist;
        double dot = 0.0;
        for (int k = 0; k < nv; ++k) dot += s_hist[idx][k] * q[k];
        const double a = rho_hist[idx] * dot;
        alpha_lb[i] = a;
        for (int k = 0; k < nv; ++k) q[k] -= a * y_hist[idx][k];
      }
      if (!apply_cached_schur_solve(
              M, p, D_ptr, L_ptr, Z_ptr, Ls_ptr,
              q.data(), q.data() + M, r_vec.data(), r_vec.data() + M)) {
        return false;
      }
      for (int i = 0; i < hist_len; ++i) {
        const int idx = (hist_head - hist_len + i + m_hist) % m_hist;
        double dot = 0.0;
        for (int k = 0; k < nv; ++k) dot += y_hist[idx][k] * r_vec[k];
        const double coeff = alpha_lb[i] - rho_hist[idx] * dot;
        for (int k = 0; k < nv; ++k) r_vec[k] += coeff * s_hist[idx][k];
      }
      // Ascent direction delta = -r_vec
      for (int m = 0; m < M; ++m) delta_a[m] = -r_vec[m];
      for (int j = 0; j < p; ++j) delta_b[j] = -r_vec[M + j];

      double g_dot_d = 0.0;
      for (int m = 0; m < M; ++m) g_dot_d += rs.g_a[m] * delta_a[m];
      for (int j = 0; j < p; ++j) g_dot_d += xs.g_b[j] * delta_b[j];
      if (!(g_dot_d > 0.0) || !std::isfinite(g_dot_d)) {
        hist_len = 0;
        if (!apply_cached_schur_solve(
                M, p, D_ptr, L_ptr, Z_ptr, Ls_ptr,
                rs.g_a.data(), xs.g_b.data(), delta_a.data(), delta_b.data())) {
          return false;
        }
        g_dot_d = 0.0;
        for (int m = 0; m < M; ++m) g_dot_d += rs.g_a[m] * delta_a[m];
        for (int j = 0; j < p; ++j) g_dot_d += xs.g_b[j] * delta_b[j];
        if (!(g_dot_d > 0.0) || !std::isfinite(g_dot_d)) return false;
      }

      pack_theta(theta_prev);
      pack_neg_grad(g_prev);
      const double old_obj = rs.obj;
      double accepted_step = 0.0;
      bool rows_evaluated = false;
      if (!accept_line_search(delta_a, delta_b, accepted_step, rows_evaluated)) {
        return false;
      }

      alpha.swap(alpha_try);
      beta.swap(beta_try);
      eta.swap(eta_try);
      if (rows_evaluated) std::swap(rs, rs_try);
      else eval_rows_phase(K, M, p, n_act, start, W_state, ws, alpha, beta, eta,
                           P_work, penalized, threads, rs);
      x_hess_valid = false;
      eval_gb_only(n_act, p, Xs, rs.r_grad, beta, P_work, penalized, threads, xs.g_b);

      const double dobj = old_obj - rs.obj;
      const double conv_slack = std::max(
          objtol / 10.0, 1e-11 * std::max(1.0, std::abs(old_obj)));
      const double g_max_after = max_conv_grad();
      // Cached-Schur steps converge linearly rather than quadratically, so
      // require a tighter post-step gradient than rms's pre-step eff_gradtol
      // (which gets one extra quadratic Newton polish step).
      const double cached_gtol = std::min(eff_gradtol, 1e-11);
      if ((rs.obj <= old_obj + conv_slack) &&
          (dobj < std::max(objtol, conv_slack)) &&
          (g_max_after < cached_gtol) &&
          (compute_orig_delta_max(delta_a, delta_b) < paramtol)) {
        converged = true;
        return true;
      }

      // Update L-BFGS curvature pair (s, y) where y = (-g_new) - (-g_prev)
      double sy = 0.0;
      for (int m = 0; m < M; ++m) {
        const double sm = alpha[m] - theta_prev[m];
        const double ym = (-rs.g_a[m]) - g_prev[m];
        s_hist[hist_head][m] = sm;
        y_hist[hist_head][m] = ym;
        sy += sm * ym;
      }
      for (int j = 0; j < p; ++j) {
        const double sj = beta[j] - theta_prev[M + j];
        const double yj = (-xs.g_b[j]) - g_prev[M + j];
        s_hist[hist_head][M + j] = sj;
        y_hist[hist_head][M + j] = yj;
        sy += sj * yj;
      }
      if (sy > 1e-20) {
        rho_hist[hist_head] = 1.0 / sy;
        hist_head = (hist_head + 1) % m_hist;
        if (hist_len < m_hist) ++hist_len;
      }
    }
    return false;
  };

  // 5. Execute chosen solver mode with automatic fallback to exact Schur-Newton
  if (maxit == 1) {
    assemble_x_phase(
        K, M, p, n_act, start, Xs, rs, beta, P_work, penalized, threads, xs);
    x_hess_valid = true;
    iter_done = 1;
    converged = true;
  } else if (p == 0 && !has_offset && !has_initial) {
    x_hess_valid = true;
    iter_done = 0;
    converged = true;
  } else {
    if (has_initial) {
      eval_gb_only(n_act, p, Xs, rs.r_grad, beta, P_work, penalized, threads, xs.g_b);
      if (max_conv_grad() <= tiny_grad) {
        converged = true;
        iter_done = 0;
      }
    }

    if (!converged) {
      if (active_mode == 1) {
        run_exact_schur_newton(1, maxit);
      } else if (active_mode == 2) {
        if (!run_ncg_froz()) {
          // Resume cleanly with exact Schur-Newton from current iterate
          const int next_it = std::max(1, iter_done + 1);
          run_exact_schur_newton(next_it, maxit + 10);
        }
      } else if (active_mode == 3 || active_mode == 4) {
        const bool ok = (active_mode == 3)
            ? run_cached_shamanskii()
            : run_cached_lbfgs_h0();
        if (!ok) {
          // Fall back to centered/scaled exact Schur-Newton from current iterate!
          std::vector<double> cur_orig(nv);
          for (int m = 0; m < M; ++m) cur_orig[m] = alpha[m];
          for (int j = 0; j < p; ++j) cur_orig[M + j] = beta[j];
          prepare_work_matrix(true);
          if (!penalized && p > 0) {
            for (int j = 0; j < p; ++j) {
              if (sd[j] == 0.0) {
                return make_fail("design matrix has a constant or zero-variance column", iter_done);
              }
            }
          }
          for (int j = 0; j < p; ++j) {
            if (sd[j] == 0.0) sd[j] = 1.0;
          }
          double shift = 0.0;
          for (int j = 0; j < p; ++j) {
            beta[j] = cur_orig[M + j] * sd[j];
            shift += mu[j] * cur_orig[M + j];
          }
          for (int m = 0; m < M; ++m) alpha[m] = cur_orig[m] + shift;
          compute_eta(
              Xs.data(), n_act, p, beta.data(), offs.data(), has_offset,
              eta.data(), threads);
          eval_rows_phase(
              K, M, p, n_act, start, W_state, ws, alpha, beta, eta,
              P_work, penalized, threads, rs);
          x_hess_valid = false;
          run_exact_schur_newton(1, maxit);
        }
      }
    }
  }

  if (!converged) {
    return make_fail("reached maxit iterations without convergence", iter_done);
  }

  if (need_final_hess && !x_hess_valid) {
    assemble_x_phase(
        K, M, p, n_act, start, Xs, rs, beta, P_work, penalized, threads, xs);
    x_hess_valid = true;
  }

  // 6. Unscale coefficients back to original coordinates
  writable::doubles coef_out(nv);
  double shift_orig = 0.0;
  for (int j = 0; j < p; ++j) {
    const double bj = beta[j] * inv_sd[j];
    coef_out[M + j] = bj;
    shift_orig += mu[j] * bj;
  }
  for (int m = 0; m < M; ++m) {
    coef_out[m] = alpha[m] - shift_orig;
  }

  // Unscale gradient u
  writable::doubles u_out(nv);
  double sum_ga = 0.0;
  for (int m = 0; m < M; ++m) {
    u_out[m] = rs.g_a[m];
    sum_ga += rs.g_a[m];
  }
  for (int j = 0; j < p; ++j) {
    u_out[M + j] = is_scaled ? (mu[j] * sum_ga + sd[j] * xs.g_b[j]) : xs.g_b[j];
  }
  double dmax_orig = 0.0;
  for (int i = 0; i < nv; ++i) dmax_orig = std::max(dmax_orig, std::abs(u_out[i]));

  // Allocate the return list before constructing optional output matrices so
  // every R object is rooted in `out` immediately while its cpp11 wrapper is
  // alive (avoids dangling raw SEXPs if R's GC fires between allocations).
  // Use cpp11::as_sexp() for scalar outputs to avoid Apple Clang (libc++)
  // resolving single-element braced logicals/integers/doubles({x}) to
  // r_vector(R_xlen_t), which leaves the element uninitialized.
  writable::list out(13);
  out[0] = cpp11::as_sexp(false);
  out[1] = coef_out;
  if (p > 0) {
    out[2] = writable::doubles({null_deviance, rs.obj});
  } else {
    out[2] = cpp11::as_sexp(rs.obj);
  }
  out[3] = cpp11::as_sexp(rs.obj_unpen);
  out[4] = u_out;
  out[5] = cpp11::as_sexp(dmax_orig);
  out[6] = cpp11::as_sexp(score_test);
  out[7] = cpp11::as_sexp(iter_done);
  out[8] = R_NilValue;
  out[9] = R_NilValue;
  out[10] = R_NilValue;
  out[11] = R_NilValue;
  out[12] = R_NilValue;

  // 7. Optional original-scale info.matrix blocks
  if (return_info) {
    writable::doubles_matrix<> info_a(M, 2);
    std::vector<double> r_a(M, 0.0);
    double s_a = 0.0;
    for (int m = 0; m < M; ++m) {
      const double dm = rs.H_aa_diag[m];
      const double off_next = (m < M - 1) ? rs.H_aa_off[m] : 0.0;
      const double off_prev = (m > 0) ? rs.H_aa_off[m - 1] : 0.0;
      info_a(m, 0) = dm;
      info_a(m, 1) = off_next;
      r_a[m] = dm + off_next + off_prev;
      s_a += r_a[m];
    }
    writable::doubles_matrix<> info_ab(M, p);
    writable::doubles_matrix<> info_b(p, p);
    if (p > 0) {
      if (!is_scaled) {
        std::memcpy(REAL(SEXP(info_ab)), xs.H_ab.data(),
                    sizeof(double) * static_cast<size_t>(M) * p);
        for (int j = 0; j < p; ++j) {
          for (int i = j; i < p; ++i) {
            const double val = xs.H_bb[static_cast<size_t>(j) * p + i];
            info_b(i, j) = val;
            info_b(j, i) = val;
          }
        }
      } else {
        std::vector<double> sc_b(p, 0.0);
        for (int j = 0; j < p; ++j) {
          const double sdj = sd[j];
          const double muj = mu[j];
          const double* hab_j = xs.H_ab.data() + static_cast<size_t>(j) * M;
          double cb_j = 0.0;
          for (int m = 0; m < M; ++m) {
            const double hm = hab_j[m];
            cb_j += hm;
            info_ab(m, j) = r_a[m] * muj + hm * sdj;
          }
          sc_b[j] = sdj * cb_j;
        }
        for (int j = 0; j < p; ++j) {
          const double muj = mu[j];
          const double sdj = sd[j];
          const double scj = sc_b[j];
          for (int i = j; i < p; ++i) {
            const double val = s_a * mu[i] * muj + mu[i] * scj + sc_b[i] * muj +
                sd[i] * xs.H_bb[static_cast<size_t>(j) * p + i] * sdj;
            info_b(i, j) = val;
            info_b(j, i) = val;
          }
        }
      }
    }
    out[8] = info_a;
    out[9] = info_ab;
    out[10] = info_b;
  }

  // 8. Optional exact inverse observed information matrix V = H^{-1}
  if (compute_vcov) {
    std::vector<double> V_orig;
    if (!compute_exact_vcov_orig(M, p, rs, xs, is_scaled, mu, inv_sd, V_orig)) {
      if (maxit > 1) {
        return make_fail("observed information matrix is not positive definite", iter_done);
      }
    } else {
      writable::doubles_matrix<> vmat(nv, nv);
      std::memcpy(REAL(SEXP(vmat)), V_orig.data(),
                  static_cast<size_t>(nv) * nv * sizeof(double));
      out[11] = vmat;
    }
  }

  // 9. Optional linear predictors lp[i] = alpha[kmid-1] + x_i^T beta + offset_i
  if (compute_lp) {
    const int km = std::max(0, std::min(kmid - 1, M - 1));
    writable::doubles lp_out(n);
    double* lp_ptr = REAL(SEXP(lp_out));
    const double a_work_k = alpha[km];
    if (n_act == n) {
      for (int r = 0; r < n_act; ++r) {
        lp_ptr[src_idx[r]] = a_work_k + eta[r];
      }
    } else {
      std::vector<char> filled(n, 0);
      for (int r = 0; r < n_act; ++r) {
        const int oi = src_idx[r];
        lp_ptr[oi] = a_work_k + eta[r];
        filled[oi] = 1;
      }
      const double a_orig_k = coef_out[km];
      for (int i = 0; i < n; ++i) {
        if (!filled[i]) {
          double v = a_orig_k + (has_offset ? off_raw[i] : 0.0);
          for (int j = 0; j < p; ++j) {
            v += x_raw[static_cast<size_t>(j) * n + i] * coef_out[M + j];
          }
          lp_ptr[i] = v;
        }
      }
    }
    out[12] = lp_out;
  }

  out.names() = {
      "fail", "coefficients", "deviance", "deviance_unpen", "u", "dmax",
      "score", "iter", "info_a", "info_ab", "info_b", "vcov", "lp"};
  return out;
}
