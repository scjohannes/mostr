#include <cpp11.hpp>
#include <R_ext/Utils.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

using namespace cpp11;

namespace {

constexpr double kLn2 = 0.693147180559945309417232121458;

inline double log1pexp(const double z) {
  if (z > 0.0) {
    return z + std::log1p(std::exp(-z));
  }
  return std::log1p(std::exp(z));
}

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

inline void logistic_upper_nolog(
    const double a,
    double& F_neg_a,
    double& pq_a) {
  if (a >= 0.0) {
    const double em = std::exp(-a);
    const double inv = 1.0 / (1.0 + em);
    F_neg_a = em * inv;
    pq_a = inv * F_neg_a;
  } else {
    const double ep = std::exp(a);
    const double inv = 1.0 / (1.0 + ep);
    F_neg_a = inv;
    pq_a = (ep * inv) * inv;
  }
}

inline double logistic_upper_prob_only(const double a) {
  if (a >= 0.0) {
    const double em = std::exp(-a);
    return em / (1.0 + em);
  }
  return 1.0 / (1.0 + std::exp(a));
}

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

inline void logistic_lower_nolog(
    const double b,
    double& F_b,
    double& pq_b) {
  if (b >= 0.0) {
    const double em = std::exp(-b);
    const double inv = 1.0 / (1.0 + em);
    F_b = inv;
    pq_b = inv * (em * inv);
  } else {
    const double ep = std::exp(b);
    const double inv = 1.0 / (1.0 + ep);
    F_b = ep * inv;
    pq_b = F_b * inv;
  }
}

inline double logistic_lower_prob_only(const double b) {
  if (b >= 0.0) {
    return 1.0 / (1.0 + std::exp(-b));
  }
  const double ep = std::exp(b);
  return ep / (1.0 + ep);
}

inline double log1mexp_pos(const double d) {
  if (d <= kLn2) {
    return std::log(-std::expm1(-d));
  }
  if (d < 40.0) {
    return std::log1p(-std::exp(-d));
  }
  return (d < 710.0) ? -std::exp(-d) : 0.0;
}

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

inline double gap_dphi_only(const double d) {
  if (d <= kLn2) {
    return 1.0 / std::expm1(d);
  } else if (d < 40.0) {
    const double e = std::exp(-d);
    return e / (1.0 - e);
  }
  return (d < 710.0) ? std::exp(-d) : 0.0;
}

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

// Lazy-log1p middle-row kernel: 1 exp(), 1 division (Montgomery trick), 0 log1p()!
inline void middle_row_nolog(
    const double a,
    const double b,
    const double ed_neg,
    double& F_neg_a,
    double& F_b,
    double& pq_a,
    double& pq_b) {
  if (b >= 0.0) {
    const double eb = std::exp(-b);
    const double ea = eb * ed_neg;
    const double da = 1.0 + ea;
    const double db = 1.0 + eb;
    const double inv_prod = 1.0 / (da * db);
    const double inv_a = db * inv_prod;
    const double inv_b = da * inv_prod;
    F_neg_a = ea * inv_a;
    pq_a = inv_a * F_neg_a;
    F_b = inv_b;
    pq_b = inv_b * (eb * inv_b);
  } else if (a <= 0.0) {
    const double ea = std::exp(a);
    const double eb = ea * ed_neg;
    const double da = 1.0 + ea;
    const double db = 1.0 + eb;
    const double inv_prod = 1.0 / (da * db);
    const double inv_a = db * inv_prod;
    const double inv_b = da * inv_prod;
    F_neg_a = inv_a;
    pq_a = (ea * inv_a) * inv_a;
    F_b = eb * inv_b;
    pq_b = F_b * inv_b;
  } else {
    // 0 < a < d < 30 => ea = exp(-a) in (e^-30, 1), eb = ed_neg / ea in (0, 1).
    // 1 + eb = (ea + ed_neg) / ea => 1 division instead of 3!
    const double ea = std::exp(-a);
    const double da = 1.0 + ea;
    const double nb = ea + ed_neg;
    const double inv_prod = 1.0 / (da * nb);
    const double inv_a = nb * inv_prod;
    const double inv_nb = da * inv_prod;
    F_neg_a = ea * inv_a;
    pq_a = inv_a * F_neg_a;
    F_b = ed_neg * inv_nb;
    const double inv_b = ea * inv_nb;
    pq_b = F_b * inv_b;
  }
}

// Gradient-only middle-row kernel: 1 exp(), 1 division, 0 log1p(), 0 pq!
inline void middle_row_grad_only(
    const double a,
    const double b,
    const double ed_neg,
    double& F_neg_a,
    double& F_b) {
  if (b >= 0.0) {
    const double eb = std::exp(-b);
    const double ea = eb * ed_neg;
    const double da = 1.0 + ea;
    const double db = 1.0 + eb;
    const double inv_prod = 1.0 / (da * db);
    F_neg_a = ea * (db * inv_prod);
    F_b = da * inv_prod;
  } else if (a <= 0.0) {
    const double ea = std::exp(a);
    const double eb = ea * ed_neg;
    const double da = 1.0 + ea;
    const double db = 1.0 + eb;
    const double inv_prod = 1.0 / (da * db);
    F_neg_a = db * inv_prod;
    F_b = eb * (da * inv_prod);
  } else {
    const double ea = std::exp(-a);
    const double da = 1.0 + ea;
    const double nb = ea + ed_neg;
    const double inv_prod = 1.0 / (da * nb);
    F_neg_a = ea * (nb * inv_prod);
    F_b = ed_neg * (da * inv_prod);
  }
}

// Lightweight view into a column-major design matrix (either contiguous or
// zero-copy row-indexed via strictly increasing `act_idx[0..n_act-1]`), with
// optional exact mutually-exclusive 0/1 one-hot indicator group compression.
struct XView {
  const double* X = nullptr;
  int ld = 0;
  int n_act = 0;
  const int* act_idx = nullptr;      // nullptr => contiguous rows 0..n_act-1
  const int16_t* oh_id = nullptr;    // per-row one-hot id in {-1, 0..G-1}
  const int* oh_cols = nullptr;      // original col index for each c in 0..G-1
  const int* dense_cols = nullptr;   // original col indices for dense cols
  int G = 0;
  int p_dense = 0;
};

inline void matvec_X_v(
    const XView& xv,
    const int p,
    const double* __restrict__ v,
    double* __restrict__ eta) {
  const int n = xv.n_act;
  if (xv.G >= 2 && xv.oh_id != nullptr) {
    // Branchless one-hot initialization: slot G holds 0.0 so -1 maps cleanly to G!
    double v_oh_stack[65];
    std::vector<double> v_oh_vec;
    double* v_oh = v_oh_stack;
    if (xv.G >= 64) {
      v_oh_vec.resize(xv.G + 1);
      v_oh = v_oh_vec.data();
    }
    for (int c = 0; c < xv.G; ++c) v_oh[c] = v[xv.oh_cols[c]];
    v_oh[xv.G] = 0.0;
    const int16_t* __restrict__ oh = xv.oh_id;
    if (xv.act_idx == nullptr) {
      for (int i = 0; i < n; ++i) eta[i] = v_oh[oh[i]];
      for (int d = 0; d < xv.p_dense; ++d) {
        const int j = xv.dense_cols[d];
        const double bj = v[j];
        if (bj == 0.0) continue;
        const double* __restrict__ xj = xv.X + static_cast<size_t>(j) * xv.ld;
        for (int i = 0; i < n; ++i) eta[i] += bj * xj[i];
      }
    } else {
      const int* __restrict__ idx = xv.act_idx;
      for (int i = 0; i < n; ++i) eta[i] = v_oh[oh[idx[i]]];
      for (int d = 0; d < xv.p_dense; ++d) {
        const int j = xv.dense_cols[d];
        const double bj = v[j];
        if (bj == 0.0) continue;
        const double* __restrict__ xj = xv.X + static_cast<size_t>(j) * xv.ld;
        for (int i = 0; i < n; ++i) eta[i] += bj * xj[idx[i]];
      }
    }
    return;
  }

  std::fill(eta, eta + n, 0.0);
  if (xv.act_idx == nullptr) {
    for (int j = 0; j < p; ++j) {
      const double bj = v[j];
      if (bj == 0.0) continue;
      const double* __restrict__ xj = xv.X + static_cast<size_t>(j) * xv.ld;
      for (int i = 0; i < n; ++i) eta[i] += bj * xj[i];
    }
  } else {
    const int* __restrict__ idx = xv.act_idx;
    for (int j = 0; j < p; ++j) {
      const double bj = v[j];
      if (bj == 0.0) continue;
      const double* __restrict__ xj = xv.X + static_cast<size_t>(j) * xv.ld;
      for (int i = 0; i < n; ++i) eta[i] += bj * xj[idx[i]];
    }
  }
}

inline void matvec_Xt_w(
    const XView& xv,
    const int p,
    const double* __restrict__ w,
    double* __restrict__ out) {
  const int n = xv.n_act;
  if (xv.G >= 2 && xv.oh_id != nullptr) {
    double g_oh_stack[65];
    std::vector<double> g_oh_vec;
    double* g_oh = g_oh_stack;
    if (xv.G >= 64) {
      g_oh_vec.assign(xv.G + 1, 0.0);
      g_oh = g_oh_vec.data();
    } else {
      std::fill(g_oh, g_oh + xv.G + 1, 0.0);
    }
    const int16_t* __restrict__ oh = xv.oh_id;
    if (xv.act_idx == nullptr) {
      for (int i = 0; i < n; ++i) g_oh[oh[i]] += w[i];
      for (int d = 0; d < xv.p_dense; ++d) {
        const int j = xv.dense_cols[d];
        const double* __restrict__ xj = xv.X + static_cast<size_t>(j) * xv.ld;
        double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
        int i = 0;
        for (; i + 3 < n; i += 4) {
          a0 += xj[i] * w[i];
          a1 += xj[i + 1] * w[i + 1];
          a2 += xj[i + 2] * w[i + 2];
          a3 += xj[i + 3] * w[i + 3];
        }
        double acc = (a0 + a1) + (a2 + a3);
        for (; i < n; ++i) acc += xj[i] * w[i];
        out[j] = acc;
      }
    } else {
      const int* __restrict__ idx = xv.act_idx;
      for (int i = 0; i < n; ++i) g_oh[oh[idx[i]]] += w[i];
      for (int d = 0; d < xv.p_dense; ++d) {
        const int j = xv.dense_cols[d];
        const double* __restrict__ xj = xv.X + static_cast<size_t>(j) * xv.ld;
        double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
        int i = 0;
        for (; i + 3 < n; i += 4) {
          a0 += xj[idx[i]] * w[i];
          a1 += xj[idx[i + 1]] * w[i + 1];
          a2 += xj[idx[i + 2]] * w[i + 2];
          a3 += xj[idx[i + 3]] * w[i + 3];
        }
        double acc = (a0 + a1) + (a2 + a3);
        for (; i < n; ++i) acc += xj[idx[i]] * w[i];
        out[j] = acc;
      }
    }
    for (int c = 0; c < xv.G; ++c) out[xv.oh_cols[c]] = g_oh[c];
    return;
  }

  if (xv.act_idx == nullptr) {
    for (int j = 0; j < p; ++j) {
      const double* __restrict__ xj = xv.X + static_cast<size_t>(j) * xv.ld;
      double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
      int i = 0;
      for (; i + 3 < n; i += 4) {
        a0 += xj[i] * w[i];
        a1 += xj[i + 1] * w[i + 1];
        a2 += xj[i + 2] * w[i + 2];
        a3 += xj[i + 3] * w[i + 3];
      }
      double acc = (a0 + a1) + (a2 + a3);
      for (; i < n; ++i) acc += xj[i] * w[i];
      out[j] = acc;
    }
  } else {
    const int* __restrict__ idx = xv.act_idx;
    for (int j = 0; j < p; ++j) {
      const double* __restrict__ xj = xv.X + static_cast<size_t>(j) * xv.ld;
      double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
      int i = 0;
      for (; i + 3 < n; i += 4) {
        a0 += xj[idx[i]] * w[i];
        a1 += xj[idx[i + 1]] * w[i + 1];
        a2 += xj[idx[i + 2]] * w[i + 2];
        a3 += xj[idx[i + 3]] * w[i + 3];
      }
      double acc = (a0 + a1) + (a2 + a3);
      for (; i < n; ++i) acc += xj[idx[i]] * w[i];
      out[j] = acc;
    }
  }
}

inline void syrk_tile_lower_add(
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
      for (int r = 0; r < blen; ++r) s += xi[r] * wj[r];
      H_out[static_cast<size_t>(j) * p + i] += s;
    }
  }
}

inline bool cholesky_lower_factor(double* L, const int p) {
  for (int j = 0; j < p; ++j) {
    double sum = L[static_cast<size_t>(j) * p + j];
    for (int k = 0; k < j; ++k) {
      const double v = L[static_cast<size_t>(k) * p + j];
      sum -= v * v;
    }
    if (!(sum > 0.0) || !std::isfinite(sum)) return false;
    const double diag = std::sqrt(sum);
    L[static_cast<size_t>(j) * p + j] = diag;
    const double inv_diag = 1.0 / diag;
    for (int i = j + 1; i < p; ++i) {
      double s = L[static_cast<size_t>(j) * p + i];
      for (int k = 0; k < j; ++k) {
        s -= L[static_cast<size_t>(k) * p + i] * L[static_cast<size_t>(k) * p + j];
      }
      L[static_cast<size_t>(j) * p + i] = s * inv_diag;
    }
  }
  return true;
}

inline void cholesky_lower_solve(const double* L, const int p, double* x) {
  for (int i = 0; i < p; ++i) {
    double s = x[i];
    for (int k = 0; k < i; ++k) {
      s -= L[static_cast<size_t>(k) * p + i] * x[k];
    }
    x[i] = s / L[static_cast<size_t>(i) * p + i];
  }
  for (int i = p - 1; i >= 0; --i) {
    double s = x[i];
    const double* Li = L + static_cast<size_t>(i) * p;
    for (int k = i + 1; k < p; ++k) {
      s -= Li[k] * x[k];
    }
    x[i] = s / Li[i];
  }
}

inline bool factor_tridiag_ldlt(
    const int M,
    const double* diag,
    const double* off,
    const double lambda,
    double* D,
    double* L,
    double* inv_sqrt_D) {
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

inline void tridiag_ldlt_solve(
    const int M,
    const double* D,
    const double* L,
    double* x) {
  for (int m = 1; m < M; ++m) x[m] -= L[m - 1] * x[m - 1];
  for (int m = 0; m < M; ++m) x[m] /= D[m];
  for (int m = M - 2; m >= 0; --m) x[m] -= L[m] * x[m + 1];
}

inline void apply_cached_schur_pure(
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
  tridiag_ldlt_solve(M, D_aa, L_aa, da);
  if (p == 0) return;

  for (int j = 0; j < p; ++j) {
    const double* zj = Z + static_cast<size_t>(j) * M;
    double dot = 0.0;
    for (int m = 0; m < M; ++m) dot += zj[m] * ra[m];
    db[j] = rb[j] - dot;
  }
  cholesky_lower_solve(Ls, p, db);
  for (int j = 0; j < p; ++j) {
    const double dbj = db[j];
    const double* zj = Z + static_cast<size_t>(j) * M;
    for (int m = 0; m < M; ++m) da[m] -= zj[m] * dbj;
  }
}

bool compute_rcs_knots_from_counts(
    const double* u,
    const int U,
    const int64_t* cnt,
    const int nk,
    const double fractied,
    std::vector<double>& val_act,
    std::vector<int64_t>& cum_act,
    double* knots_out) {
  if (nk < 3 || U < nk + 3) return false;

  int64_t n_tot = 0;
  int nxu = 0;
  int i_first = -1, i_second = -1, i_prev_last = -1, i_last = -1;
  for (int i = 0; i < U; ++i) {
    const int64_t c = cnt[i];
    if (c > 0) {
      n_tot += c;
      if (nxu == 0) i_first = i;
      else if (nxu == 1) i_second = i;
      i_prev_last = i_last;
      i_last = i;
      ++nxu;
    }
  }
  if (n_tot < 6 || (nxu - 2) <= nk) return false;

  const double outer = (nk > 6) ? 0.025 : ((nk > 3) ? 0.05 : 0.1);
  int nke = nk;
  bool overrideFirst = false;
  bool overrideLast = false;
  double firstknot = 0.0;
  double lastknot = 0.0;
  int lo_idx = i_first;
  int hi_idx = i_last;

  if (fractied > 0.0 && fractied < 1.0) {
    const double inv_n = 1.0 / static_cast<double>(n_tot);
    double max_interior_f = 0.0;
    for (int i = i_first + 1; i < i_last; ++i) {
      if (cnt[i] > 0) {
        const double fi = static_cast<double>(cnt[i]) * inv_n;
        if (fi > max_interior_f) max_interior_f = fi;
      }
    }
    if (max_interior_f < fractied) {
      if (static_cast<double>(cnt[i_first]) * inv_n >= fractied) {
        firstknot = u[i_second];
        lo_idx = i_second + 1;
        --nke;
        overrideFirst = true;
      }
      if (static_cast<double>(cnt[i_last]) * inv_n >= fractied) {
        lastknot = u[i_prev_last];
        hi_idx = i_prev_last - 1;
        --nke;
        overrideLast = true;
      }
    }
  }

  if (nke < 1 || lo_idx > hi_idx) return false;

  val_act.clear();
  cum_act.clear();
  int64_t running = 0;
  for (int i = lo_idx; i <= hi_idx; ++i) {
    if (cnt[i] > 0) {
      running += cnt[i];
      val_act.push_back(u[i]);
      cum_act.push_back(running);
    }
  }
  const int64_t n_trim = running;
  if (n_trim < 1) return false;

  auto order_stat = [&](const int64_t r) -> double {
    const int64_t rc = std::max<int64_t>(1, std::min<int64_t>(n_trim, r));
    const auto it = std::lower_bound(cum_act.begin(), cum_act.end(), rc);
    return val_act[static_cast<size_t>(it - cum_act.begin())];
  };

  auto type7_q = [&](const double p) -> double {
    const double idx = 1.0 + static_cast<double>(n_trim - 1) * p;
    const int64_t lo = static_cast<int64_t>(std::floor(idx));
    const int64_t hi = static_cast<int64_t>(std::ceil(idx));
    const double h = idx - static_cast<double>(lo);
    const double vlo = order_stat(lo);
    if (h <= 0.0 || hi == lo) return vlo;
    const double vhi = order_stat(hi);
    return (1.0 - h) * vlo + h * vhi;
  };

  double inner[64];
  if (nke > 64) return false;

  if (nke == 1) {
    inner[0] = type7_q(0.5);
  } else {
    if (nke == 2) {
      inner[0] = type7_q(0.5);
      inner[1] = type7_q(1.0 - outer);
    } else {
      const double step = (1.0 - 2.0 * outer) / static_cast<double>(nke - 1);
      for (int j = 0; j < nke; ++j) {
        const double pj = (j == nke - 1) ? (1.0 - outer) : (outer + step * j);
        inner[j] = type7_q(pj);
      }
    }
    int n_uniq = 1;
    for (int j = 1; j < nke; ++j) {
      if (inner[j] != inner[j - 1]) ++n_uniq;
    }
    if (n_uniq < std::min(nke, 3)) return false;

    if (n_trim < 100) {
      if (n_trim < 5) return false;
      if (!overrideFirst) inner[0] = order_stat(5);
      if (!overrideLast) inner[nke - 1] = order_stat(n_trim - 4);
    }
  }

  int pos = 0;
  if (overrideFirst) knots_out[pos++] = firstknot;
  for (int j = 0; j < nke; ++j) knots_out[pos++] = inner[j];
  if (overrideLast) knots_out[pos++] = lastknot;

  std::sort(knots_out, knots_out + pos);
  int uniq_n = 0;
  for (int j = 0; j < pos; ++j) {
    if (uniq_n == 0 || knots_out[j] != knots_out[uniq_n - 1]) {
      knots_out[uniq_n++] = knots_out[j];
    }
  }
  if (uniq_n != nk) return false;
  if (!(knots_out[nk - 1] > knots_out[0]) ||
      !(knots_out[nk - 1] > knots_out[nk - 2])) {
    return false;
  }
  return true;
}

void update_rcs_basis_cols(
    const double* __restrict__ x_act,
    const int n_act,
    const double* knots,
    const int nk,
    const int* nonlin_cols,
    double* __restrict__ X_work) {
  const int n_nl = nk - 2;
  const double knot1 = knots[0];
  const double knotnk = knots[nk - 1];
  const double knotnk1 = knots[nk - 2];
  const double kd = std::pow(knotnk - knot1, 2.0 / 3.0);
  const double inv_kd = 1.0 / kd;
  const double inv_gap = 1.0 / (knotnk - knotnk1);

  double w_nk[64], w_nk1[64], t_k[64];
  double* col_ptrs[64];
  for (int j = 0; j < n_nl; ++j) {
    t_k[j] = knots[j];
    w_nk[j] = (knotnk1 - knots[j]) * inv_gap;
    w_nk1[j] = (knotnk - knots[j]) * inv_gap;
    col_ptrs[j] = X_work + static_cast<size_t>(nonlin_cols[j]) * n_act;
  }

  for (int r = 0; r < n_act; ++r) {
    const double xr = x_act[r];
    const double u_nk = (xr - knotnk) * inv_kd;
    const double c_nk = (u_nk > 0.0) ? (u_nk * u_nk * u_nk) : 0.0;
    const double u_nk1 = (xr - knotnk1) * inv_kd;
    const double c_nk1 = (u_nk1 > 0.0) ? (u_nk1 * u_nk1 * u_nk1) : 0.0;
    for (int j = 0; j < n_nl; ++j) {
      const double u_j = (xr - t_k[j]) * inv_kd;
      const double c_j = (u_j > 0.0) ? (u_j * u_j * u_j) : 0.0;
      col_ptrs[j][r] = c_j + w_nk[j] * c_nk - w_nk1[j] * c_nk1;
    }
  }
}

// Exact base R `splines::ns(x, df, intercept = FALSE)` basis context.
// Precomputes the 2 LINPACK `dqrdc2` Householder reflectors of the boundary
// 2nd-derivative constraint matrix and the projected boundary values/slopes
// once per draw so per-observation evaluation uses ~37 flops and zero heap
// allocations.
struct NsBasisCtx {
  static constexpr int kMaxDf = 62;
  static constexpr int kMaxMc = kMaxDf + 2;
  static constexpr int kMaxAknots = kMaxDf + 7;

  int df = 0;
  int Mc = 0;
  double b0 = 0.0;
  double b1 = 0.0;
  double knots[kMaxDf + 1];
  double aknots[kMaxAknots];

  // Reflector 0 has nonzero entries only at indices 0 and 1.
  double u0_0 = 1.0;
  double u0_1 = 0.0;
  double inv_u0 = 1.0;

  // Reflector 1 has nonzero entries only at {1} union {max(2, df-1) .. df+1}.
  double u1[kMaxMc];
  double inv_u1 = 1.0;

  double val_b0[kMaxDf];
  double slope_b0[kMaxDf];
  double val_b1[kMaxDf];
  double slope_b1[kMaxDf];

  void apply_qt_dense(const double* v_in, double* out) const {
    double v[kMaxMc];
    for (int k = 0; k < Mc; ++k) v[k] = v_in[k];
    const double t0 = -(u0_0 * v[0] + u0_1 * v[1]) * inv_u0;
    v[1] += t0 * u0_1;
    const int k_start = (df >= 3) ? (df - 1) : 2;
    double dot1 = u1[1] * v[1];
    for (int k = k_start; k < Mc; ++k) dot1 += u1[k] * v[k];
    const double t1 = -dot1 * inv_u1;
    for (int k = k_start; k < Mc; ++k) v[k] += t1 * u1[k];
    for (int j = 0; j < df; ++j) out[j] = v[j + 2];
  }

  bool init(const double* knots_in, const int nk_in) {
    if (nk_in < 2 || nk_in > kMaxDf + 1) return false;
    for (int j = 0; j < nk_in; ++j) {
      if (!std::isfinite(knots_in[j])) return false;
      if (j > 0 && !(knots_in[j] > knots_in[j - 1])) return false;
      knots[j] = knots_in[j];
    }
    df = nk_in - 1;
    Mc = df + 2;
    b0 = knots[0];
    b1 = knots[df];

    // Extended knot vector Aknots: 4 copies of b0, interior knots, 4 copies of b1.
    for (int j = 0; j < 4; ++j) aknots[j] = b0;
    for (int j = 1; j < df; ++j) aknots[3 + j] = knots[j];
    for (int j = 0; j < 4; ++j) aknots[df + 3 + j] = b1;

    const double h0 = aknots[4] - b0;
    const double h1 = aknots[5] - b0;
    const double g0 = b1 - aknots[df + 2];
    const double g1 = b1 - aknots[df + 1];
    if (!(h0 > 0.0) || !(h1 > 0.0) || !(g0 > 0.0) || !(g1 > 0.0)) return false;

    // 2nd derivatives of the Mc = df + 2 non-intercept cubic B-splines at b0 and b1.
    const double c0_0 = -6.0 / (h0 * h0) - 6.0 / (h0 * h1);
    const double c0_1 = 6.0 / (h0 * h1);

    double c1[kMaxMc];
    for (int k = 0; k < Mc; ++k) c1[k] = 0.0;
    c1[df - 1] = 6.0 / (g0 * g1);
    c1[df] = -6.0 / (g0 * g1) - 6.0 / (g0 * g0);
    c1[df + 1] = 6.0 / (g0 * g0);
    const double orig_nrm1 = std::sqrt(
        c1[df - 1] * c1[df - 1] + c1[df] * c1[df] + c1[df + 1] * c1[df + 1]);

    // Reflector 0 matching LINPACK dqrdc2: nrm = copysign(norm, x[0]) if x[0] != 0.
    double nrm0 = std::hypot(c0_0, c0_1);
    if (!(nrm0 > 0.0) || !std::isfinite(nrm0)) return false;
    if (c0_0 < 0.0) nrm0 = -nrm0;
    u0_0 = (c0_0 / nrm0) + 1.0;
    u0_1 = c0_1 / nrm0;
    inv_u0 = 1.0 / u0_0;

    // Apply reflector 0 to column 1 of t(const).
    const double t0 = -(u0_0 * c1[0] + u0_1 * c1[1]) * inv_u0;
    c1[0] += t0 * u0_0;
    c1[1] += t0 * u0_1;

    // Reflector 1 on c1[1..Mc-1] matching LINPACK dqrdc2 sign convention.
    double ss1 = 0.0;
    for (int k = 1; k < Mc; ++k) ss1 += c1[k] * c1[k];
    double nrm1 = std::sqrt(ss1);
    if (!(nrm1 > 1e-7 * orig_nrm1) || !std::isfinite(nrm1)) return false;
    if (c1[1] < 0.0) nrm1 = -nrm1;
    u1[0] = 0.0;
    for (int k = 1; k < Mc; ++k) u1[k] = c1[k] / nrm1;
    u1[1] += 1.0;
    inv_u1 = 1.0 / u1[1];

    // Precompute projected boundary values and 1st-derivative slopes for linear
    // extrapolation outside [b0, b1]. At b0, B_1..B_{df+2}(b0) == 0 identically.
    for (int j = 0; j < df; ++j) val_b0[j] = 0.0;

    double tmp[kMaxMc];
    for (int k = 0; k < Mc; ++k) tmp[k] = 0.0;
    tmp[0] = 3.0 / h0;
    apply_qt_dense(tmp, slope_b0);

    tmp[0] = 0.0;
    tmp[Mc - 1] = 1.0;
    apply_qt_dense(tmp, val_b1);

    tmp[Mc - 2] = -3.0 / g0;
    tmp[Mc - 1] = 3.0 / g0;
    apply_qt_dense(tmp, slope_b1);
    return true;
  }

  inline void eval(const double x, double* out) const {
    if (std::isnan(x)) {
      for (int j = 0; j < df; ++j) out[j] = NA_REAL;
      return;
    }
    if (x < b0) {
      const double dx = x - b0;
      for (int j = 0; j < df; ++j) out[j] = val_b0[j] + slope_b0[j] * dx;
      return;
    }
    if (x > b1) {
      const double dx = x - b1;
      for (int j = 0; j < df; ++j) out[j] = val_b1[j] + slope_b1[j] * dx;
      return;
    }

    int s = 0;
    if (x >= b1) {
      s = df - 1;
    } else if (df <= 8) {
      while (s + 1 < df && x >= knots[s + 1]) ++s;
    } else {
      const double* it = std::upper_bound(knots + 1, knots + df, x);
      s = static_cast<int>(it - knots) - 1;
    }

    // Order-4 De Boor recursion matching R's splines.c `basis_funcs`.
    const int curs = 4 + s;
    const double ldel0 = x - aknots[curs - 1];
    const double ldel1 = x - aknots[curs - 2];
    const double ldel2 = x - aknots[curs - 3];
    const double rdel0 = aknots[curs] - x;
    const double rdel1 = aknots[curs + 1] - x;
    const double rdel2 = aknots[curs + 2] - x;

    double b0_v = 1.0, b1_v = 0.0, b2_v = 0.0, b3_v = 0.0;
    // j = 1
    {
      const double term = b0_v / (rdel0 + ldel0);
      b0_v = rdel0 * term;
      b1_v = ldel0 * term;
    }
    // j = 2
    {
      double saved = 0.0;
      double term = b0_v / (rdel0 + ldel1);
      b0_v = saved + rdel0 * term;
      saved = ldel1 * term;
      term = b1_v / (rdel1 + ldel0);
      b1_v = saved + rdel1 * term;
      b2_v = ldel0 * term;
    }
    // j = 3
    {
      double saved = 0.0;
      double term = b0_v / (rdel0 + ldel2);
      b0_v = saved + rdel0 * term;
      saved = ldel2 * term;
      term = b1_v / (rdel1 + ldel1);
      b1_v = saved + rdel1 * term;
      saved = ldel1 * term;
      term = b2_v / (rdel2 + ldel0);
      b2_v = saved + rdel2 * term;
      b3_v = ldel0 * term;
    }

    double v[kMaxMc];
    for (int k = 0; k < Mc; ++k) v[k] = 0.0;
    if (s > 0) v[s - 1] = b0_v;
    v[s] = b1_v;
    v[s + 1] = b2_v;
    v[s + 2] = b3_v;

    // Apply reflector 0 (touches only v[0..1]; v[0] is discarded afterward).
    const double t0 = -(u0_0 * v[0] + u0_1 * v[1]) * inv_u0;
    v[1] += t0 * u0_1;

    // Apply reflector 1 (nonzero only on {1} union {k_start..Mc-1}).
    const int k_start = (df >= 3) ? (df - 1) : 2;
    double dot1 = u1[1] * v[1];
    for (int k = k_start; k < Mc; ++k) dot1 += u1[k] * v[k];
    const double t1 = -dot1 * inv_u1;
    for (int k = k_start; k < Mc; ++k) v[k] += t1 * u1[k];

    for (int j = 0; j < df; ++j) out[j] = v[j + 2];
  }
};

bool compute_ns_knots_from_counts(
    const double* u,
    const int U,
    const int64_t* cnt,
    const int nk,
    std::vector<double>& val_act,
    std::vector<int64_t>& cum_act,
    double* knots_out) {
  const int df = nk - 1;
  if (nk < 2 || nk > NsBasisCtx::kMaxDf + 1 || U < 2) return false;

  val_act.clear();
  cum_act.clear();
  int64_t n_tot = 0;
  for (int i = 0; i < U; ++i) {
    const int64_t c = cnt[i];
    if (c > 0) {
      n_tot += c;
      val_act.push_back(u[i]);
      cum_act.push_back(n_tot);
    }
  }
  if (n_tot < 2 || val_act.size() < 2) return false;

  knots_out[0] = val_act.front();
  knots_out[df] = val_act.back();

  if (df >= 2) {
    auto order_stat = [&](const int64_t r) -> double {
      const int64_t rc = std::max<int64_t>(1, std::min<int64_t>(n_tot, r));
      const auto it = std::lower_bound(cum_act.begin(), cum_act.end(), rc);
      return val_act[static_cast<size_t>(it - cum_act.begin())];
    };
    auto type7_q = [&](const double p) -> double {
      const double idx = 1.0 + static_cast<double>(n_tot - 1) * p;
      const int64_t lo = static_cast<int64_t>(std::floor(idx));
      const int64_t hi = static_cast<int64_t>(std::ceil(idx));
      const double h = idx - static_cast<double>(lo);
      const double vlo = order_stat(lo);
      if (h <= 0.0 || hi == lo) return vlo;
      const double vhi = order_stat(hi);
      if (vhi == vlo) return vlo;
      return (1.0 - h) * vlo + h * vhi;
    };

    // Match R's seq.int(0, 1, length.out = df + 1)[-c(1, df + 1)] bit-for-bit:
    // R computes del = 1 / df and then j * del rather than j / df, avoiding
    // 1-ULP quantile boundary flips when (n_tot - 1) * p is an integer.
    const double del = 1.0 / static_cast<double>(df);
    for (int j = 1; j < df; ++j) {
      knots_out[j] = type7_q(static_cast<double>(j) * del);
    }
  }

  // Require strictly increasing finite knots so draws with tied interior knots
  // or boundary collisions (where splines::ns shoves knots with a warning)
  // cleanly fall back to R.
  for (int j = 0; j < nk; ++j) {
    if (!std::isfinite(knots_out[j])) return false;
    if (j > 0 && !(knots_out[j] > knots_out[j - 1])) return false;
  }
  return true;
}

bool update_ns_basis_cols(
    const double* __restrict__ x_act,
    const int n_act,
    const double* knots,
    const int nk,
    const int* basis_cols,
    double* __restrict__ X_work) {
  NsBasisCtx ctx;
  if (!ctx.init(knots, nk)) return false;
  const int df = ctx.df;
  double* col_ptrs[NsBasisCtx::kMaxDf];
  for (int j = 0; j < df; ++j) {
    col_ptrs[j] = X_work + static_cast<size_t>(basis_cols[j]) * n_act;
  }
  double row_out[NsBasisCtx::kMaxDf];
  for (int r = 0; r < n_act; ++r) {
    ctx.eval(x_act[r], row_out);
    for (int j = 0; j < df; ++j) {
      col_ptrs[j][r] = row_out[j];
    }
  }
  return true;
}

struct RcsSpec {
  int basis_type = 0;  // 0 = rms::rcs, 1 = splines::ns
  int nk = 0;
  int U = 0;
  bool updatable = false;
  double fractied = 0.05;
  const double* u_vals = nullptr;
  const int* pat_ptr = nullptr;
  const int* pat_u_idx = nullptr;
  const int* pat_u_cnt = nullptr;
  const double* orig_knots = nullptr;
  std::vector<int> nonlin_cols;
  std::vector<double> x_grouped;
};

struct IaRule {
  int target = -1;
  int p1 = -1;
  int p2 = -1;
  int p3 = -1;
};

struct DrawRowState {
  double obj = std::numeric_limits<double>::infinity();
  bool obj_valid = false;
  std::vector<double> g_a;
  std::vector<double> H_aa_diag;
  std::vector<double> H_aa_off;
  std::vector<double> r_grad;
  std::vector<double> pa_buf;
  std::vector<double> pb_buf;
  std::vector<double> d_eta;

  void reserve(const int n_max, const int M) {
    g_a.resize(M);
    H_aa_diag.resize(M);
    H_aa_off.resize(std::max(M - 1, 1));
    r_grad.resize(n_max);
    pa_buf.resize(n_max);
    pb_buf.resize(n_max);
    d_eta.resize(n_max);
  }
};

struct ThreadWorkspace {
  std::vector<double> ws_base;
  std::vector<double> ws_act;
  std::vector<int> act_src;
  std::vector<double> X_work;
  std::vector<double> X_sc;
  std::vector<double> x_rcs_act;
  std::vector<double> P_work;
  std::vector<double> mu, sd, inv_sd;

  std::vector<double> alpha, beta, alpha_try, beta_try;
  std::vector<double> eta, eta_try, xdelta;
  std::vector<double> delta_a, delta_b, g_b;
  std::vector<double> H_ab, H_bb;
  std::vector<double> D_tr, L_tr, inv_sq_tr, yt_g, Yt_ab, S_mat, rhs_a;
  std::vector<double> X_tile, WX_tile;
  std::vector<int16_t> oh_id_act, oh_tile;
  std::vector<double> H_dd, H_oh_diag, H_oh_d, H_ab_oh, g_oh;
  std::vector<double> ed_neg;
  std::vector<char> use_fast;

  // Score-jump & Anderson(3) / L-BFGS scratch
  static constexpr int kLbfgsM = 10;
  static constexpr int kAaM = 3;
  std::vector<double> g0_jump, theta_start;
  std::vector<double> s_hist, y_hist;
  double rho_hist[kLbfgsM];
  double alpha_lb[kLbfgsM];
  std::vector<double> q_lb, r_lb, theta_prev, g_prev, cur_orig;
  // Anderson(3) history: dx_aa, dr_aa (kAaM * nv), r_aa_cur, r_aa_prev, x_best
  std::vector<double> dx_aa, dr_aa, r_aa_cur, r_aa_prev, x_best;

  // Knot & factor check scratch
  std::vector<int64_t> u_cnt;
  std::vector<double> val_act;
  std::vector<int64_t> cum_act;
  std::vector<char> fac_seen;

  DrawRowState rs, rs_try;

  void init(
      const int n_base,
      const int M,
      const int p,
      const int max_U,
      const int n_fac_lvls,
      const bool need_X_work) {
    const int nv = M + p;
    ws_base.resize(n_base);
    ws_act.resize(n_base);
    act_src.resize(n_base);
    if (need_X_work) {
      X_work.resize(static_cast<size_t>(n_base) * std::max(p, 1));
    }
    x_rcs_act.resize(n_base);
    P_work.resize(static_cast<size_t>(p) * p);
    mu.resize(p);
    sd.resize(p);
    inv_sd.resize(p);

    alpha.resize(M);
    beta.resize(p);
    alpha_try.resize(M);
    beta_try.resize(p);
    eta.resize(n_base);
    eta_try.resize(n_base);
    xdelta.resize(n_base);
    delta_a.resize(M);
    delta_b.resize(p);
    g_b.resize(p);
    H_ab.resize(static_cast<size_t>(M) * p);
    H_bb.resize(static_cast<size_t>(p) * p);
    D_tr.resize(M);
    L_tr.resize(std::max(M - 1, 1));
    inv_sq_tr.resize(M);
    yt_g.resize(M);
    Yt_ab.resize(static_cast<size_t>(M) * p);
    S_mat.resize(static_cast<size_t>(p) * p);
    rhs_a.resize(M);
    X_tile.resize(static_cast<size_t>(256) * std::max(p, 1));
    WX_tile.resize(static_cast<size_t>(256) * std::max(p, 1));
    oh_id_act.resize(n_base);
    oh_tile.resize(256);
    H_dd.resize(static_cast<size_t>(p) * p);
    H_oh_diag.resize(static_cast<size_t>(p) + 1);
    H_oh_d.resize(static_cast<size_t>(p + 1) * std::max(p, 1));
    H_ab_oh.resize(static_cast<size_t>(M) * (p + 1));
    g_oh.resize(static_cast<size_t>(p) + 1);
    ed_neg.resize(std::max(M, 1));
    use_fast.resize(std::max(M, 1));

    g0_jump.resize(nv);
    theta_start.resize(nv);
    s_hist.resize(static_cast<size_t>(kLbfgsM) * nv);
    y_hist.resize(static_cast<size_t>(kLbfgsM) * nv);
    q_lb.resize(nv);
    r_lb.resize(nv);
    theta_prev.resize(nv);
    g_prev.resize(nv);
    cur_orig.resize(nv);

    dx_aa.resize(static_cast<size_t>(kAaM) * nv);
    dr_aa.resize(static_cast<size_t>(kAaM) * nv);
    r_aa_cur.resize(nv);
    r_aa_prev.resize(nv);
    x_best.resize(nv);

    u_cnt.resize(std::max(max_U, 1));
    val_act.reserve(std::max(max_U, 1));
    cum_act.reserve(std::max(max_U, 1));
    fac_seen.resize(std::max(n_fac_lvls, 1));

    rs.reserve(n_base, M);
    rs_try.reserve(n_base, M);
  }
};

// Exact deviance-only evaluation (only called on rare backtracking!).
double eval_dev_only_st(
    const int K,
    const int M,
    const int p,
    const int* start,
    const double* W_state,
    const double* ws,
    const double* alpha,
    const double* beta,
    const double* eta,
    const double* P_work,
    const bool penalized,
    double* ed_neg,
    char* use_fast) {
  double ll = 0.0;
  for (int m = 1; m < M; ++m) {
    const double d = alpha[m - 1] - alpha[m];
    if (!(d > 0.0) || !std::isfinite(d)) {
      return std::numeric_limits<double>::infinity();
    }
    ll += W_state[m] * log1mexp_pos(d);
    if (d < 30.0) {
      ed_neg[m] = std::exp(-d);
      use_fast[m] = 1;
    } else {
      use_fast[m] = 0;
    }
  }

  for (int m = 0; m < K; ++m) {
    const int s = start[m];
    const int e = start[m + 1];
    if (m == 0) {
      const double a0 = alpha[0];
      for (int i = s; i < e; ++i) {
        const double wi = ws[i];
        if (wi > 0.0) ll -= wi * log1pexp(a0 + eta[i]);
      }
    } else if (m == M) {
      const double aM = alpha[M - 1];
      for (int i = s; i < e; ++i) {
        const double wi = ws[i];
        if (wi > 0.0) ll -= wi * log1pexp(-(aM + eta[i]));
      }
    } else {
      const double au = alpha[m - 1];
      const double av = alpha[m];
      if (use_fast[m]) {
        const double edm = ed_neg[m];
        for (int i = s; i < e; ++i) {
          const double wi = ws[i];
          if (wi == 0.0) continue;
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
          ll += wi * li;
        }
      } else {
        for (int i = s; i < e; ++i) {
          const double wi = ws[i];
          if (wi == 0.0) continue;
          const double ei = eta[i];
          ll -= wi * (log1pexp(-(au + ei)) + log1pexp(av + ei));
        }
      }
    }
  }

  if (penalized && p > 0) {
    double quad = 0.0;
    for (int j = 0; j < p; ++j) {
      const double* Pj = P_work + static_cast<size_t>(j) * p;
      double s = 0.0;
      for (int i = 0; i < p; ++i) s += Pj[i] * beta[i];
      quad += beta[j] * s;
    }
    ll -= 0.5 * quad;
  }
  return -2.0 * ll;
}

// Ultra-lightweight gradient-only row sweep: 1 exp(), 0 log1p(), 1 write (r_grad)!
// Returns false if thresholds are not strictly descending.
template <bool AllPos>
bool eval_grad_only_st_impl(
    const int K,
    const int M,
    const int* start,
    const double* W_state,
    const double* ws,
    const double* alpha,
    const double* eta,
    double* ed_neg,
    char* use_fast,
    double* g_a,
    double* __restrict__ r_grad) {
  std::fill(g_a, g_a + M, 0.0);
  for (int m = 1; m < M; ++m) {
    const double d = alpha[m - 1] - alpha[m];
    if (!(d > 0.0) || !std::isfinite(d)) return false;
    const double dphi = gap_dphi_only(d);
    const double Wm = W_state[m];
    g_a[m - 1] += Wm * dphi;
    g_a[m] -= Wm * dphi;
    if (d < 30.0) {
      ed_neg[m] = std::exp(-d);
      use_fast[m] = 1;
    } else {
      use_fast[m] = 0;
    }
  }

  for (int m = 0; m < K; ++m) {
    const int s = start[m];
    const int e = start[m + 1];
    if (m == 0) {
      const double a0 = alpha[0];
      double g0 = 0.0;
      for (int i = s; i < e; ++i) {
        const double wi = ws[i];
        if constexpr (!AllPos) {
          if (wi == 0.0) { r_grad[i] = 0.0; continue; }
        }
        const double gi = -wi * logistic_lower_prob_only(a0 + eta[i]);
        g0 += gi;
        r_grad[i] = gi;
      }
      g_a[0] += g0;
    } else if (m == M) {
      const double aM = alpha[M - 1];
      double gM = 0.0;
      for (int i = s; i < e; ++i) {
        const double wi = ws[i];
        if constexpr (!AllPos) {
          if (wi == 0.0) { r_grad[i] = 0.0; continue; }
        }
        const double gi = wi * logistic_upper_prob_only(aM + eta[i]);
        gM += gi;
        r_grad[i] = gi;
      }
      g_a[M - 1] += gM;
    } else {
      const double au = alpha[m - 1];
      const double av = alpha[m];
      double gu = 0.0, gv = 0.0;
      if (use_fast[m]) {
        const double edm = ed_neg[m];
        for (int i = s; i < e; ++i) {
          const double wi = ws[i];
          if constexpr (!AllPos) {
            if (wi == 0.0) { r_grad[i] = 0.0; continue; }
          }
          const double ei = eta[i];
          double F_neg_a, F_b;
          middle_row_grad_only(au + ei, av + ei, edm, F_neg_a, F_b);
          const double ga = wi * F_neg_a;
          const double gb = -wi * F_b;
          gu += ga; gv += gb;
          r_grad[i] = ga + gb;
        }
      } else {
        for (int i = s; i < e; ++i) {
          const double wi = ws[i];
          if constexpr (!AllPos) {
            if (wi == 0.0) { r_grad[i] = 0.0; continue; }
          }
          const double ei = eta[i];
          const double ga = wi * logistic_upper_prob_only(au + ei);
          const double gb = -wi * logistic_lower_prob_only(av + ei);
          gu += ga; gv += gb;
          r_grad[i] = ga + gb;
        }
      }
      g_a[m - 1] += gu;
      g_a[m] += gv;
    }
  }
  return true;
}

inline bool eval_grad_only_st(
    const int K,
    const int M,
    const int* start,
    const double* W_state,
    const double* ws,
    const bool all_pos,
    const double* alpha,
    const double* eta,
    double* ed_neg,
    char* use_fast,
    double* g_a,
    double* r_grad) {
  if (all_pos) {
    return eval_grad_only_st_impl<true>(K, M, start, W_state, ws, alpha, eta, ed_neg, use_fast, g_a, r_grad);
  }
  return eval_grad_only_st_impl<false>(K, M, start, W_state, ws, alpha, eta, ed_neg, use_fast, g_a, r_grad);
}

// Phase A: g_a, H_aa, r_grad, pa, pb, d_eta, with optional lazy log1p (`NeedObj`).
template <bool AllPos, bool NeedObj>
void eval_rows_st_impl(
    const int K,
    const int M,
    const int p,
    const int* start,
    const double* W_state,
    const double* ws,
    const double* alpha,
    const double* beta,
    const double* eta,
    const double* P_work,
    const bool penalized,
    double* ed_neg,
    char* use_fast,
    DrawRowState& rs) {
  std::fill(rs.g_a.begin(), rs.g_a.begin() + M, 0.0);
  std::fill(rs.H_aa_diag.begin(), rs.H_aa_diag.begin() + M, 0.0);
  if (M > 1) std::fill(rs.H_aa_off.begin(), rs.H_aa_off.begin() + (M - 1), 0.0);

  double ll = 0.0;
  for (int m = 1; m < M; ++m) {
    const double d = alpha[m - 1] - alpha[m];
    if (!(d > 0.0) || !std::isfinite(d)) {
      rs.obj = std::numeric_limits<double>::infinity();
      rs.obj_valid = true;
      return;
    }
    double phi = 0.0, dphi = 0.0, q = 0.0;
    gap_terms(d, phi, dphi, q);
    const double Wm = W_state[m];
    if constexpr (NeedObj) ll += Wm * phi;
    rs.g_a[m - 1] += Wm * dphi;
    rs.g_a[m] -= Wm * dphi;
    rs.H_aa_diag[m - 1] += Wm * q;
    rs.H_aa_diag[m] += Wm * q;
    rs.H_aa_off[m - 1] = -Wm * q;
    if (d < 30.0) {
      ed_neg[m] = std::exp(-d);
      use_fast[m] = 1;
    } else {
      use_fast[m] = 0;
    }
  }

  double* __restrict__ r_grad = rs.r_grad.data();
  double* __restrict__ pa_buf = rs.pa_buf.data();
  double* __restrict__ pb_buf = rs.pb_buf.data();
  double* __restrict__ d_eta = rs.d_eta.data();

  for (int m = 0; m < K; ++m) {
    const int s = start[m];
    const int e = start[m + 1];
    if (m == 0) {
      const double a0 = alpha[0];
      double g0 = 0.0, h0 = 0.0;
      for (int i = s; i < e; ++i) {
        const double wi = ws[i];
        if constexpr (!AllPos) {
          if (wi == 0.0) {
            r_grad[i] = 0.0; pa_buf[i] = 0.0; d_eta[i] = 0.0;
            continue;
          }
        }
        double F_b, pq_b;
        if constexpr (NeedObj) {
          double logF_neg_b;
          logistic_lower(a0 + eta[i], logF_neg_b, F_b, pq_b);
          ll += wi * logF_neg_b;
        } else {
          logistic_lower_nolog(a0 + eta[i], F_b, pq_b);
        }
        const double gi = -wi * F_b;
        const double hi = wi * pq_b;
        g0 += gi; h0 += hi;
        r_grad[i] = gi; pa_buf[i] = hi; d_eta[i] = hi;
      }
      rs.g_a[0] += g0;
      rs.H_aa_diag[0] += h0;
    } else if (m == M) {
      const double aM = alpha[M - 1];
      double gM = 0.0, hM = 0.0;
      for (int i = s; i < e; ++i) {
        const double wi = ws[i];
        if constexpr (!AllPos) {
          if (wi == 0.0) {
            r_grad[i] = 0.0; pa_buf[i] = 0.0; d_eta[i] = 0.0;
            continue;
          }
        }
        double F_neg_a, pq_a;
        if constexpr (NeedObj) {
          double logF_a;
          logistic_upper(aM + eta[i], logF_a, F_neg_a, pq_a);
          ll += wi * logF_a;
        } else {
          logistic_upper_nolog(aM + eta[i], F_neg_a, pq_a);
        }
        const double gi = wi * F_neg_a;
        const double hi = wi * pq_a;
        gM += gi; hM += hi;
        r_grad[i] = gi; pa_buf[i] = hi; d_eta[i] = hi;
      }
      rs.g_a[M - 1] += gM;
      rs.H_aa_diag[M - 1] += hM;
    } else {
      const double au = alpha[m - 1];
      const double av = alpha[m];
      double gu = 0.0, gv = 0.0, hu = 0.0, hv = 0.0;
      if (use_fast[m]) {
        const double edm = ed_neg[m];
        for (int i = s; i < e; ++i) {
          const double wi = ws[i];
          if constexpr (!AllPos) {
            if (wi == 0.0) {
              r_grad[i] = 0.0; pa_buf[i] = 0.0; pb_buf[i] = 0.0; d_eta[i] = 0.0;
              continue;
            }
          }
          const double ei = eta[i];
          double F_neg_a, F_b, pq_a, pq_b;
          if constexpr (NeedObj) {
            double ll_i;
            middle_row_fast(au + ei, av + ei, edm, ll_i, F_neg_a, F_b, pq_a, pq_b);
            ll += wi * ll_i;
          } else {
            middle_row_nolog(au + ei, av + ei, edm, F_neg_a, F_b, pq_a, pq_b);
          }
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
        for (int i = s; i < e; ++i) {
          const double wi = ws[i];
          if constexpr (!AllPos) {
            if (wi == 0.0) {
              r_grad[i] = 0.0; pa_buf[i] = 0.0; pb_buf[i] = 0.0; d_eta[i] = 0.0;
              continue;
            }
          }
          const double ei = eta[i];
          double F_neg_a, pq_a, F_b, pq_b;
          if constexpr (NeedObj) {
            double logF_a, logF_neg_b;
            logistic_upper(au + ei, logF_a, F_neg_a, pq_a);
            logistic_lower(av + ei, logF_neg_b, F_b, pq_b);
            ll += wi * (logF_a + logF_neg_b);
          } else {
            logistic_upper_nolog(au + ei, F_neg_a, pq_a);
            logistic_lower_nolog(av + ei, F_b, pq_b);
          }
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
      rs.g_a[m - 1] += gu;
      rs.g_a[m] += gv;
      rs.H_aa_diag[m - 1] += hu;
      rs.H_aa_diag[m] += hv;
    }
  }

  if constexpr (NeedObj) {
    if (penalized && p > 0) {
      double quad = 0.0;
      for (int j = 0; j < p; ++j) {
        const double* Pj = P_work + static_cast<size_t>(j) * p;
        double s = 0.0;
        for (int i = 0; i < p; ++i) s += Pj[i] * beta[i];
        quad += beta[j] * s;
      }
      ll -= 0.5 * quad;
    }
    rs.obj = -2.0 * ll;
    rs.obj_valid = true;
  } else {
    rs.obj = 0.0;
    rs.obj_valid = false;
  }
}

inline void eval_rows_st(
    const int K,
    const int M,
    const int p,
    const int* start,
    const double* W_state,
    const double* ws,
    const bool all_pos,
    const bool need_obj,
    const double* alpha,
    const double* beta,
    const double* eta,
    const double* P_work,
    const bool penalized,
    double* ed_neg,
    char* use_fast,
    DrawRowState& rs) {
  if (all_pos) {
    if (need_obj) {
      eval_rows_st_impl<true, true>(K, M, p, start, W_state, ws, alpha, beta, eta, P_work, penalized, ed_neg, use_fast, rs);
    } else {
      eval_rows_st_impl<true, false>(K, M, p, start, W_state, ws, alpha, beta, eta, P_work, penalized, ed_neg, use_fast, rs);
    }
  } else {
    if (need_obj) {
      eval_rows_st_impl<false, true>(K, M, p, start, W_state, ws, alpha, beta, eta, P_work, penalized, ed_neg, use_fast, rs);
    } else {
      eval_rows_st_impl<false, false>(K, M, p, start, W_state, ws, alpha, beta, eta, P_work, penalized, ed_neg, use_fast, rs);
    }
  }
}

inline void eval_gb_st(
    const XView& xv,
    const int p,
    const double* r_grad,
    const double* beta,
    const double* P_work,
    const bool penalized,
    double* g_b) {
  if (p == 0) return;
  matvec_Xt_w(xv, p, r_grad, g_b);
  if (penalized) {
    for (int j = 0; j < p; ++j) {
      const double* Pj = P_work + static_cast<size_t>(j) * p;
      double pb_j = 0.0;
      for (int i = 0; i < p; ++i) pb_j += Pj[i] * beta[i];
      g_b[j] -= pb_j;
    }
  }
}

void assemble_x_st(
    const int K,
    const int M,
    const int p,
    const int* start,
    const XView& xv,
    const DrawRowState& rs,
    const double* beta,
    const double* P_work,
    const bool penalized,
    ThreadWorkspace& tw) {
  if (p == 0) return;
  const int n_act = xv.n_act;
  std::fill(tw.g_b.begin(), tw.g_b.begin() + p, 0.0);
  std::fill(tw.H_ab.begin(), tw.H_ab.begin() + static_cast<size_t>(M) * p, 0.0);
  std::fill(tw.H_bb.begin(), tw.H_bb.begin() + static_cast<size_t>(p) * p, 0.0);

  const double* __restrict__ rptr = rs.r_grad.data();
  const double* __restrict__ paptr = rs.pa_buf.data();
  const double* __restrict__ pbptr = rs.pb_buf.data();
  const double* __restrict__ dptr = rs.d_eta.data();
  const int* __restrict__ act_idx = xv.act_idx;

  constexpr int kTile = 256;
  const int n_tiles = (n_act + kTile - 1) / kTile;
  double* X_tile = tw.X_tile.data();
  double* WX_tile = tw.WX_tile.data();

  if (xv.G >= 2 && xv.oh_id != nullptr) {
    // Exact branchless one-hot + dense decomposition (slot G = sink for reference level):
    //   - Dense SYRK is only (p_dense x p_dense) instead of (p x p)
    //   - One-hot diagonal H_bb[c, c] = sum_{oh==c} d_eta[i], off-diag H_bb[c, c'] == 0
    //   - One-hot x dense H_bb[d, c] = sum_{oh==c} d_eta[i] * x_d[i] (1 L1 cache line per d!)
    const int G = xv.G;
    const int G1 = G + 1;
    const int pd = xv.p_dense;
    const int* oh_cols = xv.oh_cols;
    const int* dense_cols = xv.dense_cols;
    const int16_t* __restrict__ oh_src = xv.oh_id;

    std::fill(tw.g_oh.begin(), tw.g_oh.begin() + G1, 0.0);
    std::fill(tw.H_oh_diag.begin(), tw.H_oh_diag.begin() + G1, 0.0);
    std::fill(tw.H_ab_oh.begin(), tw.H_ab_oh.begin() + static_cast<size_t>(G1) * M, 0.0);
    if (pd > 0) {
      std::fill(tw.H_dd.begin(), tw.H_dd.begin() + static_cast<size_t>(pd) * pd, 0.0);
      std::fill(tw.H_oh_d.begin(), tw.H_oh_d.begin() + static_cast<size_t>(pd) * G1, 0.0);
    }

    double* __restrict__ g_oh = tw.g_oh.data();
    double* __restrict__ h_oh_diag = tw.H_oh_diag.data();
    double* __restrict__ h_ab_oh = tw.H_ab_oh.data();
    double* __restrict__ h_oh_d = tw.H_oh_d.data();
    int16_t* __restrict__ oh_tile = tw.oh_tile.data();

    for (int t = 0; t < n_tiles; ++t) {
      const int r0 = t * kTile;
      const int r1 = std::min(r0 + kTile, n_act);
      const int blen = r1 - r0;

      int m_start = 0;
      while (m_start < K && start[m_start + 1] <= r0) ++m_start;

      const double* __restrict__ dr = dptr + r0;
      const double* __restrict__ rr = rptr + r0;

      // 1. Branchless pack of one-hot ids + accumulate one-hot g_b, H_bb diag, H_ab
      if (act_idx == nullptr) {
        const int16_t* __restrict__ oh_r = oh_src + r0;
        for (int r = 0; r < blen; ++r) {
          const int c = oh_r[r];
          oh_tile[r] = static_cast<int16_t>(c);
          g_oh[c] += rr[r];
          h_oh_diag[c] += dr[r];
        }
      } else {
        const int* __restrict__ idr = act_idx + r0;
        for (int r = 0; r < blen; ++r) {
          const int c = oh_src[idr[r]];
          oh_tile[r] = static_cast<int16_t>(c);
          g_oh[c] += rr[r];
          h_oh_diag[c] += dr[r];
        }
      }

      {
        int m = m_start;
        int i = r0;
        const double* __restrict__ pa_seg = paptr + r0;
        const double* __restrict__ pb_seg = pbptr + r0;
        while (i < r1) {
          const int seg_end = std::min(r1, start[m + 1]);
          const int o0 = i - r0;
          const int o1 = seg_end - r0;
          if (m == 0) {
            double* __restrict__ h0 = h_ab_oh;
            for (int r = o0; r < o1; ++r) h0[oh_tile[r]] += pa_seg[r];
          } else if (m == M) {
            double* __restrict__ hM = h_ab_oh + static_cast<size_t>(M - 1) * G1;
            for (int r = o0; r < o1; ++r) hM[oh_tile[r]] += pa_seg[r];
          } else {
            double* __restrict__ hu = h_ab_oh + static_cast<size_t>(m - 1) * G1;
            double* __restrict__ hv = h_ab_oh + static_cast<size_t>(m) * G1;
            for (int r = o0; r < o1; ++r) {
              const int c = oh_tile[r];
              hu[c] += pa_seg[r];
              hv[c] += pb_seg[r];
            }
          }
          i = seg_end;
          ++m;
        }
      }

      // 2. Pack ONLY the `pd` dense columns + 2-way stall-free H_oh_d accumulate!
      for (int d = 0; d < pd; ++d) {
        const int j = dense_cols[d];
        double* __restrict__ xt = X_tile + static_cast<size_t>(d) * blen;
        double* __restrict__ wxt = WX_tile + static_cast<size_t>(d) * blen;
        double* __restrict__ h_dc = h_oh_d + static_cast<size_t>(d) * G1;
        double gb0 = 0.0, gb1 = 0.0;
        if (G <= 64) {
          double h0[65], h1[65];
          std::fill(h0, h0 + G1, 0.0);
          std::fill(h1, h1 + G1, 0.0);
          int r = 0;
          if (act_idx == nullptr) {
            const double* __restrict__ xj = xv.X + static_cast<size_t>(j) * xv.ld + r0;
            for (; r + 1 < blen; r += 2) {
              const double v0 = xj[r], v1 = xj[r + 1];
              const double wv0 = dr[r] * v0, wv1 = dr[r + 1] * v1;
              xt[r] = v0; xt[r + 1] = v1;
              wxt[r] = wv0; wxt[r + 1] = wv1;
              gb0 += v0 * rr[r]; gb1 += v1 * rr[r + 1];
              h0[oh_tile[r]] += wv0;
              h1[oh_tile[r + 1]] += wv1;
            }
            for (; r < blen; ++r) {
              const double v = xj[r];
              const double wv = dr[r] * v;
              xt[r] = v; wxt[r] = wv;
              gb0 += v * rr[r];
              h0[oh_tile[r]] += wv;
            }
          } else {
            const double* __restrict__ xj = xv.X + static_cast<size_t>(j) * xv.ld;
            const int* __restrict__ idr = act_idx + r0;
            for (; r + 1 < blen; r += 2) {
              const double v0 = xj[idr[r]], v1 = xj[idr[r + 1]];
              const double wv0 = dr[r] * v0, wv1 = dr[r + 1] * v1;
              xt[r] = v0; xt[r + 1] = v1;
              wxt[r] = wv0; wxt[r + 1] = wv1;
              gb0 += v0 * rr[r]; gb1 += v1 * rr[r + 1];
              h0[oh_tile[r]] += wv0;
              h1[oh_tile[r + 1]] += wv1;
            }
            for (; r < blen; ++r) {
              const double v = xj[idr[r]];
              const double wv = dr[r] * v;
              xt[r] = v; wxt[r] = wv;
              gb0 += v * rr[r];
              h0[oh_tile[r]] += wv;
            }
          }
          for (int c = 0; c < G; ++c) h_dc[c] += h0[c] + h1[c];
        } else {
          if (act_idx == nullptr) {
            const double* __restrict__ xj = xv.X + static_cast<size_t>(j) * xv.ld + r0;
            for (int r = 0; r < blen; ++r) {
              const double v = xj[r];
              const double wv = dr[r] * v;
              xt[r] = v; wxt[r] = wv;
              gb0 += v * rr[r];
              h_dc[oh_tile[r]] += wv;
            }
          } else {
            const double* __restrict__ xj = xv.X + static_cast<size_t>(j) * xv.ld;
            const int* __restrict__ idr = act_idx + r0;
            for (int r = 0; r < blen; ++r) {
              const double v = xj[idr[r]];
              const double wv = dr[r] * v;
              xt[r] = v; wxt[r] = wv;
              gb0 += v * rr[r];
              h_dc[oh_tile[r]] += wv;
            }
          }
        }
        tw.g_b[j] += gb0 + gb1;

        double* __restrict__ hab_j = tw.H_ab.data() + static_cast<size_t>(j) * M;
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

      if (pd > 0) {
        syrk_tile_lower_add(X_tile, WX_tile, blen, pd, tw.H_dd.data());
      }
    }

    // Scatter one-hot & dense blocks into full (g_b, H_ab, lower-triangle H_bb)
    for (int c = 0; c < G; ++c) {
      const int jc = oh_cols[c];
      tw.g_b[jc] = g_oh[c];
      tw.H_bb[static_cast<size_t>(jc) * p + jc] = h_oh_diag[c];
      double* hab_dst = tw.H_ab.data() + static_cast<size_t>(jc) * M;
      for (int m = 0; m < M; ++m) {
        hab_dst[m] = h_ab_oh[static_cast<size_t>(m) * G1 + c];
      }
      for (int d = 0; d < pd; ++d) {
        const int jd = dense_cols[d];
        const int col = (jc < jd) ? jc : jd;
        const int row = (jc < jd) ? jd : jc;
        tw.H_bb[static_cast<size_t>(col) * p + row] = h_oh_d[static_cast<size_t>(d) * G1 + c];
      }
    }
    for (int dj = 0; dj < pd; ++dj) {
      const int col = dense_cols[dj];
      for (int di = dj; di < pd; ++di) {
        const int row = dense_cols[di];
        tw.H_bb[static_cast<size_t>(col) * p + row] = tw.H_dd[static_cast<size_t>(dj) * pd + di];
      }
    }
  } else {
    for (int t = 0; t < n_tiles; ++t) {
      const int r0 = t * kTile;
      const int r1 = std::min(r0 + kTile, n_act);
      const int blen = r1 - r0;

      int m_start = 0;
      while (m_start < K && start[m_start + 1] <= r0) ++m_start;

      const double* __restrict__ dr = dptr + r0;
      const double* __restrict__ rr = rptr + r0;

      for (int j = 0; j < p; ++j) {
        double* __restrict__ xt = X_tile + static_cast<size_t>(j) * blen;
        double* __restrict__ wxt = WX_tile + static_cast<size_t>(j) * blen;
        double gb_j = 0.0;
        if (act_idx == nullptr) {
          const double* __restrict__ xj = xv.X + static_cast<size_t>(j) * xv.ld + r0;
          for (int r = 0; r < blen; ++r) {
            const double v = xj[r];
            xt[r] = v;
            wxt[r] = dr[r] * v;
            gb_j += v * rr[r];
          }
        } else {
          const double* __restrict__ xj = xv.X + static_cast<size_t>(j) * xv.ld;
          const int* __restrict__ idr = act_idx + r0;
          for (int r = 0; r < blen; ++r) {
            const double v = xj[idr[r]];
            xt[r] = v;
            wxt[r] = dr[r] * v;
            gb_j += v * rr[r];
          }
        }
        tw.g_b[j] += gb_j;

        double* __restrict__ hab_j = tw.H_ab.data() + static_cast<size_t>(j) * M;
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

      syrk_tile_lower_add(X_tile, WX_tile, blen, p, tw.H_bb.data());
    }
  }

  if (penalized) {
    for (int j = 0; j < p; ++j) {
      const double* Pj = P_work + static_cast<size_t>(j) * p;
      double pb_j = 0.0;
      for (int i = 0; i < p; ++i) pb_j += Pj[i] * beta[i];
      tw.g_b[j] -= pb_j;
      for (int i = j; i < p; ++i) {
        tw.H_bb[static_cast<size_t>(j) * p + i] += Pj[i];
      }
    }
  }
}

bool solve_schur_newton_st(
    const int M,
    const int p,
    const DrawRowState& rs,
    const double lambda,
    ThreadWorkspace& tw) {
  if (!factor_tridiag_ldlt(
          M, rs.H_aa_diag.data(), M > 1 ? rs.H_aa_off.data() : nullptr,
          lambda, tw.D_tr.data(), tw.L_tr.data(), tw.inv_sq_tr.data())) {
    return false;
  }

  tw.yt_g[0] = rs.g_a[0];
  for (int m = 1; m < M; ++m) tw.yt_g[m] = rs.g_a[m] - tw.L_tr[m - 1] * tw.yt_g[m - 1];
  for (int m = 0; m < M; ++m) tw.yt_g[m] *= tw.inv_sq_tr[m];

  if (p == 0) {
    tw.delta_a[M - 1] = tw.yt_g[M - 1] * tw.inv_sq_tr[M - 1];
    for (int m = M - 2; m >= 0; --m) {
      tw.delta_a[m] = tw.yt_g[m] * tw.inv_sq_tr[m] - tw.L_tr[m] * tw.delta_a[m + 1];
    }
    return true;
  }

  for (int j = 0; j < p; ++j) {
    const double* hab_j = tw.H_ab.data() + static_cast<size_t>(j) * M;
    double* yj = tw.Yt_ab.data() + static_cast<size_t>(j) * M;
    yj[0] = hab_j[0];
    for (int m = 1; m < M; ++m) yj[m] = hab_j[m] - tw.L_tr[m - 1] * yj[m - 1];
    for (int m = 0; m < M; ++m) yj[m] *= tw.inv_sq_tr[m];
  }

  for (int j = 0; j < p; ++j) {
    const double* yj = tw.Yt_ab.data() + static_cast<size_t>(j) * M;
    for (int i = j; i < p; ++i) {
      const double* yi = tw.Yt_ab.data() + static_cast<size_t>(i) * M;
      double dot = 0.0;
      for (int m = 0; m < M; ++m) dot += yi[m] * yj[m];
      double val = tw.H_bb[static_cast<size_t>(j) * p + i] - dot;
      if (i == j && lambda > 0.0) {
        val += lambda * std::max(tw.H_bb[static_cast<size_t>(j) * p + j], 1e-6);
      }
      tw.S_mat[static_cast<size_t>(j) * p + i] = val;
    }
  }

  for (int j = 0; j < p; ++j) {
    const double* yj = tw.Yt_ab.data() + static_cast<size_t>(j) * M;
    double dot = 0.0;
    for (int m = 0; m < M; ++m) dot += yj[m] * tw.yt_g[m];
    tw.delta_b[j] = tw.g_b[j] - dot;
  }

  if (!cholesky_lower_factor(tw.S_mat.data(), p)) return false;
  cholesky_lower_solve(tw.S_mat.data(), p, tw.delta_b.data());

  for (int m = 0; m < M; ++m) tw.rhs_a[m] = tw.yt_g[m];
  for (int j = 0; j < p; ++j) {
    const double dbj = tw.delta_b[j];
    const double* yj = tw.Yt_ab.data() + static_cast<size_t>(j) * M;
    for (int m = 0; m < M; ++m) tw.rhs_a[m] -= yj[m] * dbj;
  }

  tw.delta_a[M - 1] = tw.rhs_a[M - 1] * tw.inv_sq_tr[M - 1];
  for (int m = M - 2; m >= 0; --m) {
    tw.delta_a[m] = tw.rhs_a[m] * tw.inv_sq_tr[m] - tw.L_tr[m] * tw.delta_a[m + 1];
  }
  return true;
}

inline void solve_reuse_local_schur(
    const int M,
    const int p,
    const double* g_a,
    const double* g_b,
    ThreadWorkspace& tw) {
  tw.yt_g[0] = g_a[0];
  for (int m = 1; m < M; ++m) tw.yt_g[m] = g_a[m] - tw.L_tr[m - 1] * tw.yt_g[m - 1];
  for (int m = 0; m < M; ++m) tw.yt_g[m] *= tw.inv_sq_tr[m];

  if (p == 0) {
    tw.delta_a[M - 1] = tw.yt_g[M - 1] * tw.inv_sq_tr[M - 1];
    for (int m = M - 2; m >= 0; --m) {
      tw.delta_a[m] = tw.yt_g[m] * tw.inv_sq_tr[m] - tw.L_tr[m] * tw.delta_a[m + 1];
    }
    return;
  }

  for (int j = 0; j < p; ++j) {
    const double* yj = tw.Yt_ab.data() + static_cast<size_t>(j) * M;
    double dot = 0.0;
    for (int m = 0; m < M; ++m) dot += yj[m] * tw.yt_g[m];
    tw.delta_b[j] = g_b[j] - dot;
  }
  cholesky_lower_solve(tw.S_mat.data(), p, tw.delta_b.data());

  for (int m = 0; m < M; ++m) tw.rhs_a[m] = tw.yt_g[m];
  for (int j = 0; j < p; ++j) {
    const double dbj = tw.delta_b[j];
    const double* yj = tw.Yt_ab.data() + static_cast<size_t>(j) * M;
    for (int m = 0; m < M; ++m) tw.rhs_a[m] -= yj[m] * dbj;
  }
  tw.delta_a[M - 1] = tw.rhs_a[M - 1] * tw.inv_sq_tr[M - 1];
  for (int m = M - 2; m >= 0; --m) {
    tw.delta_a[m] = tw.rhs_a[m] * tw.inv_sq_tr[m] - tw.L_tr[m] * tw.delta_a[m + 1];
  }
}

// Single-threaded warm-started solve for one bootstrap/FWB draw.
// Modes:
//   0 = auto (selects optimal measured mode: mode 7 by default, mode 6 / 4 for wide p)
//   1 = Score Jump + Lazy-log1p Unscaled-First Exact Schur-Newton
//   3 = Score Jump + Cached-Schur Shamanskii
//   4 = Score Jump + Cached-Schur L-BFGS-H0
//   6 = Score Jump + Zero-Hbb Anderson(3) on H0^{-1} (fallback to exact Newton)
//   7 = Score Jump + 1 Exact Schur-Newton + Frozen-Hessian Gradient-Only Polish
bool solve_single_draw(
    const int K,
    const int M,
    const int p,
    const XView& xv_orig,
    const int* start,
    const double* W_state,
    const double sumwt,
    const double wt_inv_scale,
    const double* ws,
    const bool all_pos,
    const double* P_orig,
    const bool penalized,
    const double* theta_start,
    const bool has_cache,
    const double* cache_Daa,
    const double* cache_Laa,
    const double* cache_Z,
    const double* cache_Ls,
    const int maxit,
    const double objtol,
    const double gradtol,
    const double paramtol,
    const double maxetastep,
    const bool scale_grad,
    const double n_for_grad,
    const int solver_mode,
    ThreadWorkspace& tw,
    double* coef_out) {
  const int nv = M + p;
  const int n_act = xv_orig.n_act;
  const double base_eff_gradtol = gradtol * (n_for_grad / 1000.0);
  const double eff_gradtol = std::min(base_eff_gradtol, 1e-5);
  const double cached_gtol = std::min(eff_gradtol, 1e-11);

  int mode = solver_mode;
  if (mode == 0) {
    if (has_cache && p >= 40 && maxit > 1) {
      mode = 6;
    } else {
      mode = 1;
    }
  }
  if ((mode == 3 || mode == 4 || mode == 6) && !(has_cache && p > 0)) {
    mode = 7;
  }

  XView xv_cur = xv_orig;
  const double* P_cur = P_orig;
  bool is_scaled = false;

  auto prepare_scaled_X = [&]() -> bool {
    is_scaled = true;
    if (p == 0) return true;
    if (tw.X_sc.size() < static_cast<size_t>(n_act) * p) {
      tw.X_sc.resize(static_cast<size_t>(n_act) * p);
    }
    const int* idx = xv_orig.act_idx;
    for (int j = 0; j < p; ++j) {
      const double* xj_in = xv_orig.X + static_cast<size_t>(j) * xv_orig.ld;
      double* xj_out = tw.X_sc.data() + static_cast<size_t>(j) * n_act;
      double s1 = 0.0;
      if (idx == nullptr) {
        for (int r = 0; r < n_act; ++r) s1 += ws[r] * xj_in[r];
      } else {
        for (int r = 0; r < n_act; ++r) s1 += ws[r] * xj_in[idx[r]];
      }
      const double mj = s1 / sumwt;
      tw.mu[j] = mj;
      double s2 = 0.0;
      if (idx == nullptr) {
        for (int r = 0; r < n_act; ++r) {
          const double d = xj_in[r] - mj;
          xj_out[r] = d;
          s2 += ws[r] * d * d;
        }
      } else {
        for (int r = 0; r < n_act; ++r) {
          const double d = xj_in[idx[r]] - mj;
          xj_out[r] = d;
          s2 += ws[r] * d * d;
        }
      }
      const double sj = std::sqrt(s2 / sumwt);
      if (sj > 1e-12 * std::max(1.0, std::abs(mj))) {
        tw.sd[j] = sj;
        const double isj = 1.0 / sj;
        tw.inv_sd[j] = isj;
        for (int r = 0; r < n_act; ++r) xj_out[r] *= isj;
      } else {
        if (!penalized) return false;
        tw.sd[j] = 1.0;
        tw.inv_sd[j] = 1.0;
      }
    }
    xv_cur.X = tw.X_sc.data();
    xv_cur.ld = n_act;
    xv_cur.n_act = n_act;
    xv_cur.act_idx = nullptr;
    xv_cur.oh_id = nullptr;
    xv_cur.oh_cols = nullptr;
    xv_cur.dense_cols = nullptr;
    xv_cur.G = 0;
    xv_cur.p_dense = p;
    if (penalized) {
      for (int j = 0; j < p; ++j) {
        for (int i = 0; i < p; ++i) {
          tw.P_work[static_cast<size_t>(j) * p + i] =
              P_orig[static_cast<size_t>(j) * p + i] * tw.inv_sd[i] * tw.inv_sd[j];
        }
      }
      P_cur = tw.P_work.data();
    }
    return true;
  };

  auto set_params_from_orig = [&](const double* theta_orig) -> bool {
    if (!is_scaled) {
      for (int m = 0; m < M; ++m) tw.alpha[m] = theta_orig[m];
      for (int j = 0; j < p; ++j) tw.beta[j] = theta_orig[M + j];
    } else {
      double shift = 0.0;
      for (int j = 0; j < p; ++j) {
        const double bj = theta_orig[M + j];
        tw.beta[j] = bj * tw.sd[j];
        shift += tw.mu[j] * bj;
      }
      for (int m = 0; m < M; ++m) tw.alpha[m] = theta_orig[m] + shift;
    }
    for (int m = 1; m < M; ++m) {
      if (!(tw.alpha[m - 1] > tw.alpha[m])) return false;
    }
    return true;
  };

  auto max_conv_grad_pair = [&](const double* ga, const double* gb) -> double {
    double gm = 0.0;
    if (scale_grad || !is_scaled) {
      for (int m = 0; m < M; ++m) gm = std::max(gm, std::abs(ga[m]));
      for (int j = 0; j < p; ++j) gm = std::max(gm, std::abs(gb[j]));
      return gm;
    }
    double sum_ga = 0.0;
    for (int m = 0; m < M; ++m) {
      const double v = ga[m];
      sum_ga += v;
      gm = std::max(gm, std::abs(v));
    }
    for (int j = 0; j < p; ++j) {
      gm = std::max(gm, std::abs(tw.mu[j] * sum_ga + tw.sd[j] * gb[j]));
    }
    return gm;
  };

  auto max_conv_grad = [&]() -> double {
    return max_conv_grad_pair(tw.rs.g_a.data(), tw.g_b.data());
  };

  auto compute_orig_delta_max = [&]() -> double {
    if (!is_scaled) {
      double mx = 0.0;
      for (int m = 0; m < M; ++m) mx = std::max(mx, std::abs(tw.delta_a[m]));
      for (int j = 0; j < p; ++j) mx = std::max(mx, std::abs(tw.delta_b[j]));
      return mx;
    }
    double shift_d = 0.0, mx = 0.0;
    for (int j = 0; j < p; ++j) {
      const double db_o = tw.delta_b[j] * tw.inv_sd[j];
      mx = std::max(mx, std::abs(db_o));
      shift_d += tw.mu[j] * db_o;
    }
    for (int m = 0; m < M; ++m) {
      mx = std::max(mx, std::abs(tw.delta_a[m] - shift_d));
    }
    return mx;
  };

  auto ensure_current_obj = [&]() {
    if (!tw.rs.obj_valid) {
      tw.rs.obj = eval_dev_only_st(
          K, M, p, start, W_state, ws, tw.alpha.data(),
          tw.beta.data(), tw.eta.data(), P_cur, penalized,
          tw.ed_neg.data(), tw.use_fast.data());
      tw.rs.obj_valid = true;
    }
  };

  auto compute_feasible_step = [&](double& eta_shift_out) -> double {
    double max_da = 0.0, max_xd = 0.0;
    if (scale_grad || !is_scaled) {
      for (int m = 0; m < M; ++m) max_da = std::max(max_da, std::abs(tw.delta_a[m]));
      for (int i = 0; i < n_act; ++i) max_xd = std::max(max_xd, std::abs(tw.xdelta[i]));
    } else {
      double shift_d = 0.0;
      for (int j = 0; j < p; ++j) shift_d += tw.mu[j] * (tw.delta_b[j] * tw.inv_sd[j]);
      for (int m = 0; m < M; ++m) max_da = std::max(max_da, std::abs(tw.delta_a[m] - shift_d));
      for (int i = 0; i < n_act; ++i) max_xd = std::max(max_xd, std::abs(tw.xdelta[i] + shift_d));
    }
    const double eta_shift = max_da + max_xd;
    eta_shift_out = eta_shift;
    double step = 1.0;
    for (int h = 0; h < 35; ++h) {
      bool ok = (step * eta_shift <= maxetastep);
      if (ok) {
        for (int m = 1; m < M; ++m) {
          if (!((tw.alpha[m - 1] + step * tw.delta_a[m - 1]) >
                (tw.alpha[m] + step * tw.delta_a[m]))) {
            ok = false;
            break;
          }
        }
      }
      if (ok) break;
      step *= 0.5;
    }
    return step;
  };

  // Backtracking line search with exact deviance (only computes log1p when needed).
  // Uses exact convexity / directional-derivative certificate (`g(theta+d)^T d >= 0`
  // guarantees strict descent on strictly convex ORM deviance with 0 log1p calls!).
  auto accept_line_search = [&](const double g_max_before,
                                const double g_dot_d_before,
                                const bool try_lazy_nolog,
                                double& accepted_step,
                                bool& rows_evaluated,
                                bool& gb_evaluated) -> bool {
    gb_evaluated = false;
    if (p > 0) {
      matvec_X_v(xv_cur, p, tw.delta_b.data(), tw.xdelta.data());
    } else {
      std::fill(tw.xdelta.begin(), tw.xdelta.begin() + n_act, 0.0);
    }
    double eta_shift = 0.0;
    double step = compute_feasible_step(eta_shift);

    // Fast lazy-log1p path when full step = 1.0 is feasible!
    if (try_lazy_nolog && step == 1.0) {
      for (int m = 0; m < M; ++m) tw.alpha_try[m] = tw.alpha[m] + tw.delta_a[m];
      for (int j = 0; j < p; ++j) tw.beta_try[j] = tw.beta[j] + tw.delta_b[j];
      for (int i = 0; i < n_act; ++i) tw.eta_try[i] = tw.eta[i] + tw.xdelta[i];
      eval_rows_st(
          K, M, p, start, W_state, ws, all_pos, /*need_obj=*/false,
          tw.alpha_try.data(), tw.beta_try.data(), tw.eta_try.data(),
          P_cur, penalized, tw.ed_neg.data(), tw.use_fast.data(), tw.rs_try);
      eval_gb_st(xv_cur, p, tw.rs_try.r_grad.data(), tw.beta_try.data(), P_cur, penalized, tw.g_b.data());
      const double g_try = max_conv_grad_pair(tw.rs_try.g_a.data(), tw.g_b.data());
      double g_dot_d_try = 0.0;
      for (int m = 0; m < M; ++m) g_dot_d_try += tw.rs_try.g_a[m] * tw.delta_a[m];
      for (int j = 0; j < p; ++j) g_dot_d_try += tw.g_b[j] * tw.delta_b[j];
      // Strict convexity certificate: g_try^T d >= 0 guarantees strict decrease of
      // deviance along [0, 1]; Wolfe curvature in local basin handles tiny overshoots
      // and float64 roundoff noise when large-scale interaction cols prevent ||g||_inf < 1e-11.
      const double nd_tol = 1e-13 * std::max(1.0, sumwt / 1000.0);
      const bool cert_ok = std::isfinite(g_try) && std::isfinite(g_dot_d_try) &&
          (g_try <= cached_gtol ||
           g_dot_d_try >= 0.0 ||
           (g_dot_d_try >= -0.25 * g_dot_d_before && eta_shift <= 2.5) ||
           (g_dot_d_before <= nd_tol && eta_shift <= 1e-6) ||
           g_try < g_max_before);
      if (cert_ok) {
        accepted_step = 1.0;
        rows_evaluated = true;
        gb_evaluated = true;
        return true;
      }
      // Fall through to exact deviance check with log1p!
    }

    ensure_current_obj();
    const double old_obj = tw.rs.obj;
    const double round_floor = 1e-11 * std::max(1.0, std::abs(old_obj));
    const double obj_slack = std::max(
        std::min(objtol / 10.0, 1e-6 * std::max(1.0, std::abs(old_obj))),
        round_floor);

    for (int ls = 0; ls < 25; ++ls) {
      for (int m = 0; m < M; ++m) tw.alpha_try[m] = tw.alpha[m] + step * tw.delta_a[m];
      for (int j = 0; j < p; ++j) tw.beta_try[j] = tw.beta[j] + step * tw.delta_b[j];
      bool ordered_ok = true;
      for (int m = 1; m < M; ++m) {
        if (!(tw.alpha_try[m - 1] > tw.alpha_try[m])) {
          ordered_ok = false;
          break;
        }
      }
      if (ordered_ok) {
        for (int i = 0; i < n_act; ++i) tw.eta_try[i] = tw.eta[i] + step * tw.xdelta[i];
        double new_obj;
        if (ls == 0 && !(try_lazy_nolog && step == 1.0)) {
          eval_rows_st(
              K, M, p, start, W_state, ws, all_pos, /*need_obj=*/true,
              tw.alpha_try.data(), tw.beta_try.data(), tw.eta_try.data(),
              P_cur, penalized, tw.ed_neg.data(), tw.use_fast.data(), tw.rs_try);
          new_obj = tw.rs_try.obj;
        } else {
          new_obj = eval_dev_only_st(
              K, M, p, start, W_state, ws, tw.alpha_try.data(),
              tw.beta_try.data(), tw.eta_try.data(), P_cur, penalized,
              tw.ed_neg.data(), tw.use_fast.data());
        }
        if (std::isfinite(new_obj) && new_obj <= old_obj + obj_slack) {
          accepted_step = step;
          rows_evaluated = (ls == 0);
          if (ls == 0 && (try_lazy_nolog && step == 1.0)) {
            tw.rs_try.obj = new_obj;
            tw.rs_try.obj_valid = true;
          }
          return true;
        }
      }
      step *= 0.5;
      if (step < 1e-12) break;
    }
    return false;
  };

  // Exact Schur-Newton loop (with optional 1-Hessian frozen gradient-only polish).
  auto run_exact_newton = [&](const bool allow_frozen_polish) -> bool {
    double lambda = 0.0;
    bool have_rs = true; // tw.rs already evaluated at entry!
    bool have_gb = false;

    for (int iter = 1; iter <= maxit; ++iter) {
      if (!have_rs) {
        eval_rows_st(
            K, M, p, start, W_state, ws, all_pos, /*need_obj=*/false,
            tw.alpha.data(), tw.beta.data(), tw.eta.data(), P_cur, penalized,
            tw.ed_neg.data(), tw.use_fast.data(), tw.rs);
        have_rs = true;
        have_gb = false;
      }
      assemble_x_st(K, M, p, start, xv_cur, tw.rs, tw.beta.data(), P_cur, penalized, tw);
      have_gb = true;
      const double g_max_before = max_conv_grad();
      if (g_max_before <= cached_gtol) return true;

      bool solved = false;
      bool used_damping = false;
      double try_lambda = lambda;
      double g_dot_d_cur = 0.0;
      for (int damp_try = 0; damp_try < 25; ++damp_try) {
        if (solve_schur_newton_st(M, p, tw.rs, try_lambda, tw)) {
          double g_dot_d = 0.0;
          for (int m = 0; m < M; ++m) g_dot_d += tw.rs.g_a[m] * tw.delta_a[m];
          for (int j = 0; j < p; ++j) g_dot_d += tw.g_b[j] * tw.delta_b[j];
          if (std::isfinite(g_dot_d) && g_dot_d > 0.0) {
            solved = true;
            used_damping = (try_lambda > 0.0);
            g_dot_d_cur = g_dot_d;
            break;
          }
        }
        try_lambda = (try_lambda == 0.0) ? 1e-6 : try_lambda * 10.0;
        if (try_lambda > 1e12) break;
      }
      if (!solved) return false;

      // Scale-invariant Newton-decrement exact-MLE certificate:
      // On unscaled models with large-scale interaction columns (e.g. age * rcs(time)),
      // ||g_b||_inf hits float64 summation roundoff (~1e-9) before 1e-11 even when the
      // exact deviance gap g^T H^{-1} g < 1e-14 and every parameter step < 1e-10.
      // Taking this final quadratic step yields O(1e-20) error (< 1 ULP in float64)
      // without wasting a post-convergence eval_rows_st or deviance backtracking pass!
      if (!used_damping && g_max_before < eff_gradtol) {
        const double nd_exact = 1e-14 * std::max(1.0, sumwt / 1000.0);
        const double max_d_orig = compute_orig_delta_max();
        if (g_dot_d_cur <= nd_exact && max_d_orig <= 1e-10) {
          bool ord_ok = true;
          double mx_s = 0.0;
          for (int m = 0; m < M; ++m) {
            tw.alpha_try[m] = tw.alpha[m] + tw.delta_a[m];
            mx_s = std::max(mx_s, std::abs(tw.alpha_try[m]));
          }
          for (int m = 1; m < M; ++m) {
            if (!(tw.alpha_try[m - 1] > tw.alpha_try[m])) { ord_ok = false; break; }
          }
          for (int j = 0; j < p; ++j) {
            tw.beta_try[j] = tw.beta[j] + tw.delta_b[j];
            mx_s = std::max(mx_s, std::abs(tw.beta_try[j]));
          }
          if (ord_ok && std::isfinite(mx_s) && mx_s <= 500.0) {
            tw.alpha.swap(tw.alpha_try);
            tw.beta.swap(tw.beta_try);
            return true;
          }
        }
      }

      // Smart late-stage frozen-Hessian polish: ONLY trigger when deep in the
      // quadratic basin (eta_shift < 0.25), where the just-factored exact Hessian
      // changes by <5% and 1 gradient-only polish step finishes to |g| <= 1e-11
      // without paying for a final assemble_x_st!
      if (allow_frozen_polish && !used_damping) {
        if (p > 0) matvec_X_v(xv_cur, p, tw.delta_b.data(), tw.xdelta.data());
        else std::fill(tw.xdelta.begin(), tw.xdelta.begin() + n_act, 0.0);

        double eta_shift_pol = 0.0;
        const double step_feas = compute_feasible_step(eta_shift_pol);
        if (step_feas == 1.0 && eta_shift_pol < 0.25) {
          for (int m = 0; m < M; ++m) tw.alpha_try[m] = tw.alpha[m] + tw.delta_a[m];
          for (int j = 0; j < p; ++j) tw.beta_try[j] = tw.beta[j] + tw.delta_b[j];
          for (int i = 0; i < n_act; ++i) tw.eta_try[i] = tw.eta[i] + tw.xdelta[i];

          // Lightweight gradient-only evaluation (1 exp, 1 div, 0 log1p, 0 Hessian buffers!)
          if (eval_grad_only_st(
                  K, M, start, W_state, ws, all_pos, tw.alpha_try.data(),
                  tw.eta_try.data(), tw.ed_neg.data(), tw.use_fast.data(),
                  tw.rs_try.g_a.data(), tw.rs_try.r_grad.data())) {
            eval_gb_st(xv_cur, p, tw.rs_try.r_grad.data(), tw.beta_try.data(), P_cur, penalized, tw.g_b.data());
            const double g_cur = max_conv_grad_pair(tw.rs_try.g_a.data(), tw.g_b.data());
            double g_dot_d_try = 0.0;
            for (int m = 0; m < M; ++m) g_dot_d_try += tw.rs_try.g_a[m] * tw.delta_a[m];
            for (int j = 0; j < p; ++j) g_dot_d_try += tw.g_b[j] * tw.delta_b[j];
            if (std::isfinite(g_cur) &&
                (g_cur <= cached_gtol || g_dot_d_try >= -0.25 * g_dot_d_cur || g_cur < g_max_before)) {
              tw.alpha.swap(tw.alpha_try);
              tw.beta.swap(tw.beta_try);
              tw.eta.swap(tw.eta_try);
              tw.rs.g_a.swap(tw.rs_try.g_a);
              tw.rs.r_grad.swap(tw.rs_try.r_grad);
              tw.rs.obj_valid = false;
              have_rs = false;
              lambda = 0.0;

              double max_scaled = 0.0;
              for (int m = 0; m < M; ++m) max_scaled = std::max(max_scaled, std::abs(tw.alpha[m]));
              for (int j = 0; j < p; ++j) max_scaled = std::max(max_scaled, std::abs(tw.beta[j]));
              if (!std::isfinite(max_scaled) || max_scaled > 500.0) return false;

              if (g_cur <= cached_gtol) return true;
              if (g_max_before < eff_gradtol && g_cur < 1e-10 && compute_orig_delta_max() < paramtol) {
                return true;
              }

              // Up to 2 frozen-Hessian gradient-only polish steps using ALREADY-FACTORED H!
              double g_prev_pol = g_cur;
              for (int pol = 0; pol < 2; ++pol) {
                solve_reuse_local_schur(M, p, tw.rs.g_a.data(), tw.g_b.data(), tw);
                if (p > 0) matvec_X_v(xv_cur, p, tw.delta_b.data(), tw.xdelta.data());
                else std::fill(tw.xdelta.begin(), tw.xdelta.begin() + n_act, 0.0);
                double es_p = 0.0;
                if (compute_feasible_step(es_p) < 1.0) break;

                for (int m = 0; m < M; ++m) tw.alpha_try[m] = tw.alpha[m] + tw.delta_a[m];
                for (int j = 0; j < p; ++j) tw.beta_try[j] = tw.beta[j] + tw.delta_b[j];
                for (int i = 0; i < n_act; ++i) tw.eta_try[i] = tw.eta[i] + tw.xdelta[i];

                if (!eval_grad_only_st(
                        K, M, start, W_state, ws, all_pos, tw.alpha_try.data(),
                        tw.eta_try.data(), tw.ed_neg.data(), tw.use_fast.data(),
                        tw.rs_try.g_a.data(), tw.rs_try.r_grad.data())) {
                  break;
                }
                eval_gb_st(xv_cur, p, tw.rs_try.r_grad.data(), tw.beta_try.data(), P_cur, penalized, tw.g_b.data());
                const double g_next = max_conv_grad_pair(tw.rs_try.g_a.data(), tw.g_b.data());
                if (!std::isfinite(g_next) || g_next >= g_prev_pol) break;

                tw.alpha.swap(tw.alpha_try);
                tw.beta.swap(tw.beta_try);
                tw.eta.swap(tw.eta_try);
                tw.rs.g_a.swap(tw.rs_try.g_a);
                tw.rs.r_grad.swap(tw.rs_try.r_grad);
                tw.rs.obj_valid = false;

                double mx_s = 0.0;
                for (int m = 0; m < M; ++m) mx_s = std::max(mx_s, std::abs(tw.alpha[m]));
                for (int j = 0; j < p; ++j) mx_s = std::max(mx_s, std::abs(tw.beta[j]));
                if (!std::isfinite(mx_s) || mx_s > 500.0) return false;

                if (g_next <= cached_gtol) return true;
                if (g_next > 0.1 * g_prev_pol) break;
                g_prev_pol = g_next;
              }
              continue;
            }
          }
        }
      }

      // Standard exact Schur-Newton step (convexity-certified lazy log1p on step=1)
      bool step_accepted = false;
      bool rows_evaluated = false;
      bool gb_evaluated = false;
      double accepted_step = 0.0;
      const double old_obj_before = tw.rs.obj_valid ? tw.rs.obj : std::numeric_limits<double>::quiet_NaN();

      for (int lm_retry = 0; lm_retry < 12 && !step_accepted; ++lm_retry) {
        if (lm_retry > 0) {
          try_lambda = (try_lambda == 0.0) ? 1e-4 : try_lambda * 10.0;
          if (try_lambda > 1e12) break;
          if (!solve_schur_newton_st(M, p, tw.rs, try_lambda, tw)) continue;
          double g_dot_d = 0.0;
          for (int m = 0; m < M; ++m) g_dot_d += tw.rs.g_a[m] * tw.delta_a[m];
          for (int j = 0; j < p; ++j) g_dot_d += tw.g_b[j] * tw.delta_b[j];
          if (!(g_dot_d > 0.0) || !std::isfinite(g_dot_d)) continue;
          g_dot_d_cur = g_dot_d;
          used_damping = true;
        }
        if (accept_line_search(g_max_before, g_dot_d_cur, /*try_lazy_nolog=*/!used_damping,
                               accepted_step, rows_evaluated, gb_evaluated)) {
          step_accepted = true;
        }
      }
      if (!step_accepted) return false;

      const double old_obj = tw.rs.obj_valid ? tw.rs.obj : old_obj_before;
      tw.alpha.swap(tw.alpha_try);
      tw.beta.swap(tw.beta_try);
      tw.eta.swap(tw.eta_try);
      if (rows_evaluated) {
        std::swap(tw.rs, tw.rs_try);
        have_rs = true;
        have_gb = gb_evaluated;
      } else {
        eval_rows_st(
            K, M, p, start, W_state, ws, all_pos, /*need_obj=*/true,
            tw.alpha.data(), tw.beta.data(), tw.eta.data(), P_cur, penalized,
            tw.ed_neg.data(), tw.use_fast.data(), tw.rs);
        have_rs = true;
        have_gb = false;
      }

      if (used_damping) {
        lambda = (accepted_step >= 0.5) ? (try_lambda * 0.1) : try_lambda;
        if (lambda < 1e-8) lambda = 0.0;
      } else {
        lambda = 0.0;
      }

      double max_scaled = 0.0;
      for (int m = 0; m < M; ++m) max_scaled = std::max(max_scaled, std::abs(tw.alpha[m]));
      for (int j = 0; j < p; ++j) max_scaled = std::max(max_scaled, std::abs(tw.beta[j]));
      if (!std::isfinite(max_scaled) || max_scaled > 500.0) return false;

      const double max_delta_orig = compute_orig_delta_max();
      if (have_gb) {
        const double g_after = max_conv_grad();
        if (g_after <= cached_gtol) {
          if (!penalized && used_damping) {
            assemble_x_st(K, M, p, start, xv_cur, tw.rs, tw.beta.data(), P_cur, penalized, tw);
            if (!solve_schur_newton_st(M, p, tw.rs, 0.0, tw)) return false;
          }
          return true;
        }
        if (g_max_before < eff_gradtol && g_after < 1e-10 && max_delta_orig < paramtol) {
          if (!penalized && used_damping) {
            assemble_x_st(K, M, p, start, xv_cur, tw.rs, tw.beta.data(), P_cur, penalized, tw);
            if (!solve_schur_newton_st(M, p, tw.rs, 0.0, tw)) return false;
          }
          return true;
        }
      } else if (tw.rs.obj_valid && std::isfinite(old_obj)) {
        const double dobj = old_obj - tw.rs.obj;
        const double conv_slack = std::max(
            objtol / 10.0, 1e-11 * std::max(1.0, std::abs(old_obj)));
        if ((tw.rs.obj <= old_obj + conv_slack) &&
            (dobj < std::max(objtol, conv_slack)) &&
            (g_max_before < eff_gradtol) &&
            (max_delta_orig < paramtol)) {
          if (!penalized && used_damping) {
            assemble_x_st(K, M, p, start, xv_cur, tw.rs, tw.beta.data(), P_cur, penalized, tw);
            if (!solve_schur_newton_st(M, p, tw.rs, 0.0, tw)) return false;
          }
          return true;
        }
      }
    }
    return false;
  };

  // Mode 6: Zero-Hbb Anderson(3) fixed-point acceleration using cached H_0^{-1}
  // with lightweight gradient-only sweeps (0 log1p, 0 H_bb)!
  auto run_anderson_h0 = [&]() -> bool {
    constexpr int kM = ThreadWorkspace::kAaM;
    if (!eval_grad_only_st(
            K, M, start, W_state, ws, all_pos, tw.alpha.data(),
            tw.eta.data(), tw.ed_neg.data(), tw.use_fast.data(),
            tw.rs.g_a.data(), tw.rs.r_grad.data())) {
      return false;
    }
    eval_gb_st(xv_cur, p, tw.rs.r_grad.data(), tw.beta.data(), P_cur, penalized, tw.g_b.data());
    double g_cur = max_conv_grad();
    if (!std::isfinite(g_cur)) return false;
    if (g_cur <= cached_gtol) return true;

    double g_best = g_cur;
    for (int m = 0; m < M; ++m) tw.x_best[m] = tw.alpha[m];
    for (int j = 0; j < p; ++j) tw.x_best[M + j] = tw.beta[j];

    auto compute_r_aa = [&](double* r_out) {
      apply_cached_schur_pure(
          M, p, cache_Daa, cache_Laa, cache_Z, cache_Ls,
          tw.rs.g_a.data(), tw.g_b.data(), r_out, r_out + M);
      if (wt_inv_scale != 1.0) {
        for (int k = 0; k < nv; ++k) r_out[k] *= wt_inv_scale;
      }
    };

    compute_r_aa(tw.r_aa_cur.data());
    int hist_len = 0;
    int hist_head = 0;
    const double g_init = g_cur;

    for (int iter = 1; iter <= 8; ++iter) {
      // Save current x and r for history update
      for (int m = 0; m < M; ++m) tw.theta_prev[m] = tw.alpha[m];
      for (int j = 0; j < p; ++j) tw.theta_prev[M + j] = tw.beta[j];
      std::memcpy(tw.r_aa_prev.data(), tw.r_aa_cur.data(), static_cast<size_t>(nv) * sizeof(double));

      // Compute proposed step delta = x_next - x_cur
      bool used_aa = false;
      if (hist_len > 0) {
        double G[kM * kM];
        double rhs[kM];
        double tr = 0.0;
        for (int i = 0; i < hist_len; ++i) {
          const int idx_i = (hist_head - hist_len + i + kM) % kM;
          const double* dri = tw.dr_aa.data() + static_cast<size_t>(idx_i) * nv;
          double rh = 0.0;
          for (int k = 0; k < nv; ++k) rh += dri[k] * tw.r_aa_cur[k];
          rhs[i] = rh;
          for (int j = 0; j <= i; ++j) {
            const int idx_j = (hist_head - hist_len + j + kM) % kM;
            const double* drj = tw.dr_aa.data() + static_cast<size_t>(idx_j) * nv;
            double dot = 0.0;
            for (int k = 0; k < nv; ++k) dot += dri[k] * drj[k];
            G[j * hist_len + i] = dot;
            if (i == j) tr += dot;
          }
        }
        const double reg = 1e-13 * std::max(tr / static_cast<double>(hist_len), 1e-12);
        for (int i = 0; i < hist_len; ++i) G[i * hist_len + i] += reg;

        if (cholesky_lower_factor(G, hist_len)) {
          cholesky_lower_solve(G, hist_len, rhs);
          // delta = r_cur - sum_i gamma_i * (dx_i + dr_i)
          for (int m = 0; m < M; ++m) tw.delta_a[m] = tw.r_aa_cur[m];
          for (int j = 0; j < p; ++j) tw.delta_b[j] = tw.r_aa_cur[M + j];
          for (int i = 0; i < hist_len; ++i) {
            const int idx_i = (hist_head - hist_len + i + kM) % kM;
            const double gi = rhs[i];
            const double* dxi = tw.dx_aa.data() + static_cast<size_t>(idx_i) * nv;
            const double* dri = tw.dr_aa.data() + static_cast<size_t>(idx_i) * nv;
            for (int m = 0; m < M; ++m) tw.delta_a[m] -= gi * (dxi[m] + dri[m]);
            for (int j = 0; j < p; ++j) tw.delta_b[j] -= gi * (dxi[M + j] + dri[M + j]);
          }
          used_aa = true;
        }
      }
      if (!used_aa) {
        for (int m = 0; m < M; ++m) tw.delta_a[m] = tw.r_aa_cur[m];
        for (int j = 0; j < p; ++j) tw.delta_b[j] = tw.r_aa_cur[M + j];
      }

      // Check step size & threshold ordering; if AA overshot, fall back to plain chord
      auto check_try_ok = [&]() -> bool {
        double md = 0.0;
        for (int m = 0; m < M; ++m) {
          md = std::max(md, std::abs(tw.delta_a[m]));
          tw.alpha_try[m] = tw.alpha[m] + tw.delta_a[m];
        }
        for (int j = 0; j < p; ++j) {
          md = std::max(md, std::abs(tw.delta_b[j]));
          tw.beta_try[j] = tw.beta[j] + tw.delta_b[j];
        }
        if (!std::isfinite(md) || md > 4.0) return false;
        for (int m = 1; m < M; ++m) {
          if (!(tw.alpha_try[m - 1] > tw.alpha_try[m])) return false;
        }
        return true;
      };

      if (!check_try_ok()) {
        if (used_aa) {
          hist_len = 0;
          for (int m = 0; m < M; ++m) tw.delta_a[m] = tw.r_aa_cur[m];
          for (int j = 0; j < p; ++j) tw.delta_b[j] = tw.r_aa_cur[M + j];
          if (!check_try_ok()) break;
        } else {
          break;
        }
      }

      if (p > 0) matvec_X_v(xv_cur, p, tw.delta_b.data(), tw.xdelta.data());
      else std::fill(tw.xdelta.begin(), tw.xdelta.begin() + n_act, 0.0);
      for (int i = 0; i < n_act; ++i) tw.eta_try[i] = tw.eta[i] + tw.xdelta[i];

      if (!eval_grad_only_st(
              K, M, start, W_state, ws, all_pos, tw.alpha_try.data(),
              tw.eta_try.data(), tw.ed_neg.data(), tw.use_fast.data(),
              tw.rs_try.g_a.data(), tw.rs_try.r_grad.data())) {
        break;
      }
      eval_gb_st(xv_cur, p, tw.rs_try.r_grad.data(), tw.beta_try.data(), P_cur, penalized, tw.g_b.data());
      const double g_next = max_conv_grad_pair(tw.rs_try.g_a.data(), tw.g_b.data());
      if (!std::isfinite(g_next) || g_next > 5.0 * g_best) break;

      tw.alpha.swap(tw.alpha_try);
      tw.beta.swap(tw.beta_try);
      tw.eta.swap(tw.eta_try);
      tw.rs.g_a.swap(tw.rs_try.g_a);
      tw.rs.r_grad.swap(tw.rs_try.r_grad);
      tw.rs.obj_valid = false;
      g_cur = g_next;

      if (g_cur < g_best) {
        g_best = g_cur;
        for (int m = 0; m < M; ++m) tw.x_best[m] = tw.alpha[m];
        for (int j = 0; j < p; ++j) tw.x_best[M + j] = tw.beta[j];
      }
      if (g_cur <= cached_gtol) return true;
      if (iter >= 4 && g_best > 0.1 * g_init) break; // slow contraction -> exact Newton!

      compute_r_aa(tw.r_aa_cur.data());
      double* dxh = tw.dx_aa.data() + static_cast<size_t>(hist_head) * nv;
      double* drh = tw.dr_aa.data() + static_cast<size_t>(hist_head) * nv;
      for (int m = 0; m < M; ++m) {
        dxh[m] = tw.alpha[m] - tw.theta_prev[m];
        drh[m] = tw.r_aa_cur[m] - tw.r_aa_prev[m];
      }
      for (int j = 0; j < p; ++j) {
        dxh[M + j] = tw.beta[j] - tw.theta_prev[M + j];
        drh[M + j] = tw.r_aa_cur[M + j] - tw.r_aa_prev[M + j];
      }
      hist_head = (hist_head + 1) % kM;
      if (hist_len < kM) ++hist_len;
    }

    // Restore best iterate before falling back to exact Schur-Newton!
    for (int m = 0; m < M; ++m) tw.alpha[m] = tw.x_best[m];
    for (int j = 0; j < p; ++j) tw.beta[j] = tw.x_best[M + j];
    return false;
  };

  auto run_shamanskii = [&]() -> bool {
    eval_gb_st(xv_cur, p, tw.rs.r_grad.data(), tw.beta.data(), P_cur, penalized, tw.g_b.data());
    double prev_g = std::numeric_limits<double>::infinity();
    for (int iter = 1; iter <= maxit; ++iter) {
      const double g_max_before = max_conv_grad();
      if (g_max_before <= cached_gtol) return true;
      if (iter >= 3 && g_max_before > 0.6 * prev_g) return false;

      apply_cached_schur_pure(
          M, p, cache_Daa, cache_Laa, cache_Z, cache_Ls,
          tw.rs.g_a.data(), tw.g_b.data(), tw.delta_a.data(), tw.delta_b.data());
      if (wt_inv_scale != 1.0) {
        for (int m = 0; m < M; ++m) tw.delta_a[m] *= wt_inv_scale;
        for (int j = 0; j < p; ++j) tw.delta_b[j] *= wt_inv_scale;
      }
      double g_dot_d = 0.0;
      for (int m = 0; m < M; ++m) g_dot_d += tw.rs.g_a[m] * tw.delta_a[m];
      for (int j = 0; j < p; ++j) g_dot_d += tw.g_b[j] * tw.delta_b[j];
      if (!(g_dot_d > 0.0) || !std::isfinite(g_dot_d)) return false;

      double accepted_step = 0.0;
      bool rows_evaluated = false, gb_evaluated = false;
      if (!accept_line_search(g_max_before, g_dot_d, /*try_lazy_nolog=*/true,
                              accepted_step, rows_evaluated, gb_evaluated)) {
        return false;
      }
      tw.alpha.swap(tw.alpha_try);
      tw.beta.swap(tw.beta_try);
      tw.eta.swap(tw.eta_try);
      if (rows_evaluated) std::swap(tw.rs, tw.rs_try);
      else eval_rows_st(K, M, p, start, W_state, ws, all_pos, /*need_obj=*/false,
                        tw.alpha.data(), tw.beta.data(), tw.eta.data(), P_cur, penalized,
                        tw.ed_neg.data(), tw.use_fast.data(), tw.rs);
      if (!gb_evaluated) {
        eval_gb_st(xv_cur, p, tw.rs.r_grad.data(), tw.beta.data(), P_cur, penalized, tw.g_b.data());
      }
      if (max_conv_grad() < cached_gtol) return true;
      if (accepted_step < 1.0) return false;
      prev_g = g_max_before;
    }
    return false;
  };

  auto run_lbfgs_h0 = [&]() -> bool {
    constexpr int m_hist = ThreadWorkspace::kLbfgsM;
    int hist_len = 0, hist_head = 0;
    eval_gb_st(xv_cur, p, tw.rs.r_grad.data(), tw.beta.data(), P_cur, penalized, tw.g_b.data());

    for (int iter = 1; iter <= maxit; ++iter) {
      const double g_max_before = max_conv_grad();
      if (g_max_before <= cached_gtol) return true;

      for (int m = 0; m < M; ++m) tw.q_lb[m] = -tw.rs.g_a[m];
      for (int j = 0; j < p; ++j) tw.q_lb[M + j] = -tw.g_b[j];

      for (int i = hist_len - 1; i >= 0; --i) {
        const int idx = (hist_head - hist_len + i + m_hist) % m_hist;
        const double* si = tw.s_hist.data() + static_cast<size_t>(idx) * nv;
        const double* yi = tw.y_hist.data() + static_cast<size_t>(idx) * nv;
        double dot = 0.0;
        for (int k = 0; k < nv; ++k) dot += si[k] * tw.q_lb[k];
        const double a = tw.rho_hist[idx] * dot;
        tw.alpha_lb[i] = a;
        for (int k = 0; k < nv; ++k) tw.q_lb[k] -= a * yi[k];
      }

      apply_cached_schur_pure(
          M, p, cache_Daa, cache_Laa, cache_Z, cache_Ls,
          tw.q_lb.data(), tw.q_lb.data() + M, tw.r_lb.data(), tw.r_lb.data() + M);
      if (wt_inv_scale != 1.0) {
        for (int k = 0; k < nv; ++k) tw.r_lb[k] *= wt_inv_scale;
      }

      for (int i = 0; i < hist_len; ++i) {
        const int idx = (hist_head - hist_len + i + m_hist) % m_hist;
        const double* si = tw.s_hist.data() + static_cast<size_t>(idx) * nv;
        const double* yi = tw.y_hist.data() + static_cast<size_t>(idx) * nv;
        double dot = 0.0;
        for (int k = 0; k < nv; ++k) dot += yi[k] * tw.r_lb[k];
        const double coeff = tw.alpha_lb[i] - tw.rho_hist[idx] * dot;
        for (int k = 0; k < nv; ++k) tw.r_lb[k] += coeff * si[k];
      }

      for (int m = 0; m < M; ++m) tw.delta_a[m] = -tw.r_lb[m];
      for (int j = 0; j < p; ++j) tw.delta_b[j] = -tw.r_lb[M + j];

      double g_dot_d = 0.0;
      for (int m = 0; m < M; ++m) g_dot_d += tw.rs.g_a[m] * tw.delta_a[m];
      for (int j = 0; j < p; ++j) g_dot_d += tw.g_b[j] * tw.delta_b[j];
      if (!(g_dot_d > 0.0) || !std::isfinite(g_dot_d)) {
        hist_len = 0;
        apply_cached_schur_pure(
            M, p, cache_Daa, cache_Laa, cache_Z, cache_Ls,
            tw.rs.g_a.data(), tw.g_b.data(), tw.delta_a.data(), tw.delta_b.data());
        g_dot_d = 0.0;
        for (int m = 0; m < M; ++m) g_dot_d += tw.rs.g_a[m] * tw.delta_a[m];
        for (int j = 0; j < p; ++j) g_dot_d += tw.g_b[j] * tw.delta_b[j];
        if (!(g_dot_d > 0.0) || !std::isfinite(g_dot_d)) return false;
      }

      for (int m = 0; m < M; ++m) {
        tw.theta_prev[m] = tw.alpha[m];
        tw.g_prev[m] = -tw.rs.g_a[m];
      }
      for (int j = 0; j < p; ++j) {
        tw.theta_prev[M + j] = tw.beta[j];
        tw.g_prev[M + j] = -tw.g_b[j];
      }

      double accepted_step = 0.0;
      bool rows_evaluated = false, gb_evaluated = false;
      if (!accept_line_search(g_max_before, g_dot_d, /*try_lazy_nolog=*/true,
                              accepted_step, rows_evaluated, gb_evaluated)) {
        return false;
      }

      tw.alpha.swap(tw.alpha_try);
      tw.beta.swap(tw.beta_try);
      tw.eta.swap(tw.eta_try);
      if (rows_evaluated) std::swap(tw.rs, tw.rs_try);
      else eval_rows_st(K, M, p, start, W_state, ws, all_pos, /*need_obj=*/false,
                        tw.alpha.data(), tw.beta.data(), tw.eta.data(), P_cur, penalized,
                        tw.ed_neg.data(), tw.use_fast.data(), tw.rs);
      if (!gb_evaluated) {
        eval_gb_st(xv_cur, p, tw.rs.r_grad.data(), tw.beta.data(), P_cur, penalized, tw.g_b.data());
      }
      if (max_conv_grad() < cached_gtol) return true;

      double* sh = tw.s_hist.data() + static_cast<size_t>(hist_head) * nv;
      double* yh = tw.y_hist.data() + static_cast<size_t>(hist_head) * nv;
      double sy = 0.0;
      for (int m = 0; m < M; ++m) {
        const double sm = tw.alpha[m] - tw.theta_prev[m];
        const double ym = (-tw.rs.g_a[m]) - tw.g_prev[m];
        sh[m] = sm; yh[m] = ym; sy += sm * ym;
      }
      for (int j = 0; j < p; ++j) {
        const double sj = tw.beta[j] - tw.theta_prev[M + j];
        const double yj = (-tw.g_b[j]) - tw.g_prev[M + j];
        sh[M + j] = sj; yh[M + j] = yj; sy += sj * yj;
      }
      if (sy > 1e-20) {
        tw.rho_hist[hist_head] = 1.0 / sy;
        hist_head = (hist_head + 1) % m_hist;
        if (hist_len < m_hist) ++hist_len;
      }
    }
    return false;
  };

  // Start unscaled at `theta_start` (already 1-step jumped when score jump applied!)
  if (!set_params_from_orig(theta_start)) return false;

  if (p > 0) {
    matvec_X_v(xv_cur, p, tw.beta.data(), tw.eta.data());
  } else {
    std::fill(tw.eta.begin(), tw.eta.begin() + n_act, 0.0);
  }

  bool converged = false;
  if (mode == 6) {
    converged = run_anderson_h0();
    if (!converged) {
      // Resume seamlessly with unscaled exact Schur-Newton + frozen polish!
      if (p > 0) matvec_X_v(xv_cur, p, tw.beta.data(), tw.eta.data());
      eval_rows_st(
          K, M, p, start, W_state, ws, all_pos, /*need_obj=*/false,
          tw.alpha.data(), tw.beta.data(), tw.eta.data(), P_cur, penalized,
          tw.ed_neg.data(), tw.use_fast.data(), tw.rs);
      converged = run_exact_newton(true);
    }
  } else {
    eval_rows_st(
        K, M, p, start, W_state, ws, all_pos, /*need_obj=*/false,
        tw.alpha.data(), tw.beta.data(), tw.eta.data(), P_cur, penalized,
        tw.ed_neg.data(), tw.use_fast.data(), tw.rs);
    if (mode == 1) {
      converged = run_exact_newton(false);
    } else if (mode == 7) {
      converged = run_exact_newton(true);
    } else {
      converged = (mode == 3) ? run_shamanskii() : run_lbfgs_h0();
    }
  }

  if (!converged) {
    // Guaranteed fallback to centered/scaled exact Schur-Newton with exact deviance!
    for (int m = 0; m < M; ++m) tw.cur_orig[m] = tw.alpha[m];
    for (int j = 0; j < p; ++j) tw.cur_orig[M + j] = tw.beta[j];
    if (prepare_scaled_X() && set_params_from_orig(tw.cur_orig.data())) {
      if (p > 0) matvec_X_v(xv_cur, p, tw.beta.data(), tw.eta.data());
      eval_rows_st(
          K, M, p, start, W_state, ws, all_pos, /*need_obj=*/true,
          tw.alpha.data(), tw.beta.data(), tw.eta.data(), P_cur, penalized,
          tw.ed_neg.data(), tw.use_fast.data(), tw.rs);
      if (std::isfinite(tw.rs.obj)) {
        converged = run_exact_newton(false);
      }
    }
  }

  if (!converged) return false;

  if (!is_scaled) {
    for (int m = 0; m < M; ++m) coef_out[m] = tw.alpha[m];
    for (int j = 0; j < p; ++j) coef_out[M + j] = tw.beta[j];
  } else {
    double shift_orig = 0.0;
    for (int j = 0; j < p; ++j) {
      const double bj = tw.beta[j] * tw.inv_sd[j];
      coef_out[M + j] = bj;
      shift_orig += tw.mu[j] * bj;
    }
    for (int m = 0; m < M; ++m) {
      coef_out[m] = tw.alpha[m] - shift_orig;
    }
  }
  return true;
}

} // namespace

// Batched multi-draw mostr proportional-odds bootstrap & FWB refit kernel.
// Strict zero-oversubscription: runs strictly single-threaded (zero OpenMP
// calls) whenever `n_threads <= 1`; parallelizes across B draws with OpenMP
// only when explicitly requested with `n_threads > 1`.
[[cpp11::register]]
list cpp_mostr_bootstrap_batch(
    doubles_matrix<> x,
    integers y,
    int K,
    doubles orig_w,
    integers row_pat_idx,
    int n_pat,
    bool use_comp,
    integers row_bucket,
    int n_orig_rows,
    doubles_matrix<> pat_weights,
    bool is_boot,
    bool normwt,
    doubles_matrix<> penalty_matrix,
    doubles coef_init,
    bool scale_x,
    doubles xbar,
    doubles xsd,
    doubles cache_Daa,
    doubles cache_Laa,
    doubles_matrix<> cache_Z,
    doubles_matrix<> cache_Ls,
    integers pat_row_counts,
    integers pat_fac_ptr,
    integers pat_fac_lvl,
    int n_fac_lvls,
    list rcs_specs_r,
    integers ia_target,
    integers ia_p1,
    integers ia_p2,
    integers ia_p3,
    int maxit,
    double objtol,
    double gradtol,
    double paramtol,
    double maxetastep,
    int solver_mode,
    int n_threads) {
  const int n_in = static_cast<int>(y.size());
  const int p = x.ncol();
  const int M = K - 1;
  const int nv = M + p;
  const int n_boot = pat_weights.ncol();

  if (K < 2 || M < 1) cpp11::stop("The mostr proportional-odds solver requires at least 2 distinct outcome levels.");
  if (p > 0 && x.nrow() != n_in) cpp11::stop("`x` and `y` must have the same number of rows.");
  if (pat_weights.nrow() != n_pat) cpp11::stop("`pat_weights` nrow must equal `n_pat`.");
  if (static_cast<int>(coef_init.size()) != nv) cpp11::stop("`coef_init` must have length (K - 1) + p.");

  const bool penalized = (p > 0 && penalty_matrix.nrow() > 0);
  const double* P_orig = penalized ? REAL(SEXP(penalty_matrix)) : nullptr;
  const double* init_ptr = REAL(SEXP(coef_init));
  const double* pw_mat = REAL(SEXP(pat_weights));
  const double* x_raw = (p > 0) ? REAL(SEXP(x)) : nullptr;
  const int* y_raw = INTEGER(SEXP(y));
  const double* orig_w_ptr = REAL(SEXP(orig_w));
  const int* rpat_ptr = INTEGER(SEXP(row_pat_idx));
  const int* pat_rc_ptr = INTEGER(SEXP(pat_row_counts));

  const bool has_cache = (p > 0 &&
      static_cast<int>(cache_Daa.size()) == M &&
      (M == 1 || static_cast<int>(cache_Laa.size()) == M - 1) &&
      cache_Z.nrow() == M && cache_Z.ncol() == p &&
      cache_Ls.nrow() == p && cache_Ls.ncol() == p);
  const double* c_Daa = has_cache ? REAL(SEXP(cache_Daa)) : nullptr;
  const double* c_Laa = (has_cache && M > 1) ? REAL(SEXP(cache_Laa)) : nullptr;
  const double* c_Z = has_cache ? REAL(SEXP(cache_Z)) : nullptr;
  const double* c_Ls = has_cache ? REAL(SEXP(cache_Ls)) : nullptr;

  const double* xbar_ptr = (scale_x && p > 0) ? REAL(SEXP(xbar)) : nullptr;
  const double* xsd_ptr = (scale_x && p > 0) ? REAL(SEXP(xsd)) : nullptr;

  // 1. Pre-group input rows by state y in 0..K-1 ONCE.
  std::vector<int> counts_base(K, 0);
  int n_base = 0;
  for (int i = 0; i < n_in; ++i) {
    const int yi = y_raw[i];
    if (yi < 0 || yi >= K) cpp11::stop("`y` must be 0-based in 0..(K-1).");
    if (!use_comp && orig_w_ptr[i] <= 0.0) continue;
    ++counts_base[yi];
    ++n_base;
  }

  std::vector<int> start_base(K + 1, 0);
  for (int m = 0; m < K; ++m) start_base[m + 1] = start_base[m] + counts_base[m];
  std::vector<int> cursor = start_base;
  std::vector<int> src_base(n_base);
  std::vector<int> in_to_grouped(n_in, -1);

  for (int i = 0; i < n_in; ++i) {
    if (!use_comp && orig_w_ptr[i] <= 0.0) continue;
    const int pos = cursor[y_raw[i]]++;
    src_base[pos] = i;
    in_to_grouped[i] = pos;
  }

  std::vector<double> Xs_base(static_cast<size_t>(n_base) * std::max(p, 1));
  for (int j = 0; j < p; ++j) {
    const double* src = x_raw + static_cast<size_t>(j) * n_in;
    double* dst = Xs_base.data() + static_cast<size_t>(j) * n_base;
    for (int r = 0; r < n_base; ++r) dst[r] = src[src_base[r]];
  }

  std::vector<double> orig_w_grouped;
  std::vector<int> pat_grouped;
  std::vector<int> comp_pat_ptr;
  std::vector<int> comp_edge_dst;
  std::vector<double> comp_edge_w;
  double sumwt_0 = 0.0;

  if (!use_comp) {
    orig_w_grouped.resize(n_base);
    pat_grouped.resize(n_base);
    for (int r = 0; r < n_base; ++r) {
      const int oi = src_base[r];
      const double wi = orig_w_ptr[oi];
      orig_w_grouped[r] = wi;
      pat_grouped[r] = rpat_ptr[oi] - 1;
      sumwt_0 += wi;
    }
  } else {
    const int* rb_ptr = INTEGER(SEXP(row_bucket));
    std::vector<std::vector<std::pair<int, double>>> pat_edges(n_pat);
    for (int i = 0; i < n_orig_rows; ++i) {
      const double wi = orig_w_ptr[i];
      if (wi <= 0.0) continue;
      sumwt_0 += wi;
      const int b = rb_ptr[i];
      if (b < 1 || b > n_in) continue;
      const int g = rpat_ptr[i] - 1;
      const int dst = in_to_grouped[b - 1];
      if (g >= 0 && g < n_pat && dst >= 0) {
        pat_edges[g].emplace_back(dst, wi);
      }
    }
    comp_pat_ptr.resize(n_pat + 1, 0);
    for (int g = 0; g < n_pat; ++g) {
      auto& ev = pat_edges[g];
      std::sort(ev.begin(), ev.end(), [](const auto& a, const auto& b) {
        return a.first < b.first;
      });
      size_t out_k = 0;
      for (size_t e = 0; e < ev.size(); ++e) {
        if (out_k > 0 && ev[out_k - 1].first == ev[e].first) {
          ev[out_k - 1].second += ev[e].second;
        } else {
          ev[out_k++] = ev[e];
        }
      }
      ev.resize(out_k);
      comp_pat_ptr[g + 1] = comp_pat_ptr[g] + static_cast<int>(out_k);
    }
    const int total_edges = comp_pat_ptr[n_pat];
    comp_edge_dst.resize(total_edges);
    comp_edge_w.resize(total_edges);
    int pos = 0;
    for (int g = 0; g < n_pat; ++g) {
      for (const auto& kv : pat_edges[g]) {
        comp_edge_dst[pos] = kv.first;
        comp_edge_w[pos] = kv.second;
        ++pos;
      }
    }
  }

  // 2. Precompute per-patient score matrix S_pat (nv x n_pat) at coef_init ONCE
  //    for the 0.02 ms one-step score jump on FWB and non-shifted bootstrap draws!
  std::vector<double> S_pat;
  std::vector<double> P_beta_init(p, 0.0);
  bool has_pat_scores = false;

  if (has_cache && n_boot >= 1 && n_base >= 2) {
    bool init_ordered = true;
    std::vector<double> dphi_0(std::max(M, 1), 0.0);
    std::vector<double> ed_neg_0(std::max(M, 1), 0.0);
    std::vector<char> use_fast_0(std::max(M, 1), 0);
    for (int m = 1; m < M; ++m) {
      const double d = init_ptr[m - 1] - init_ptr[m];
      if (!(d > 0.0) || !std::isfinite(d)) {
        init_ordered = false;
        break;
      }
      dphi_0[m] = gap_dphi_only(d);
      if (d < 30.0) {
        ed_neg_0[m] = std::exp(-d);
        use_fast_0[m] = 1;
      }
    }
    if (init_ordered) {
      std::vector<double> eta_0(n_base, 0.0);
      XView xv0{Xs_base.data(), n_base, n_base, nullptr};
      if (p > 0) matvec_X_v(xv0, p, init_ptr + M, eta_0.data());

      // Per-row unit-weight scores (ga_u, ga_v, r_row)
      std::vector<double> ga_u0(n_base, 0.0), ga_v0(n_base, 0.0), r_row0(n_base, 0.0);
      std::vector<int> state_of_row(n_base, 0);
      for (int m = 0; m < K; ++m) {
        const int s = start_base[m], e = start_base[m + 1];
        for (int i = s; i < e; ++i) state_of_row[i] = m;
        if (m == 0) {
          const double a0 = init_ptr[0];
          for (int i = s; i < e; ++i) {
            const double g0 = -logistic_lower_prob_only(a0 + eta_0[i]);
            ga_u0[i] = g0;
            r_row0[i] = g0;
          }
        } else if (m == M) {
          const double aM = init_ptr[M - 1];
          for (int i = s; i < e; ++i) {
            const double gM = logistic_upper_prob_only(aM + eta_0[i]);
            ga_u0[i] = gM;
            r_row0[i] = gM;
          }
        } else {
          const double au = init_ptr[m - 1], av = init_ptr[m];
          const double dp = dphi_0[m];
          if (use_fast_0[m]) {
            const double edm = ed_neg_0[m];
            for (int i = s; i < e; ++i) {
              double F_neg_a, F_b;
              middle_row_grad_only(au + eta_0[i], av + eta_0[i], edm, F_neg_a, F_b);
              ga_u0[i] = F_neg_a + dp;
              ga_v0[i] = -(F_b + dp);
              r_row0[i] = F_neg_a - F_b;
            }
          } else {
            for (int i = s; i < e; ++i) {
              const double F_neg_a = logistic_upper_prob_only(au + eta_0[i]);
              const double F_b = logistic_lower_prob_only(av + eta_0[i]);
              ga_u0[i] = F_neg_a + dp;
              ga_v0[i] = -(F_b + dp);
              r_row0[i] = F_neg_a - F_b;
            }
          }
        }
      }

      S_pat.assign(static_cast<size_t>(nv) * n_pat, 0.0);
      if (!use_comp) {
        for (int i = 0; i < n_base; ++i) {
          const int g = pat_grouped[i];
          const double wi = orig_w_grouped[i];
          double* sg = S_pat.data() + static_cast<size_t>(g) * nv;
          const int m = state_of_row[i];
          if (m == 0) {
            sg[0] += wi * ga_u0[i];
          } else if (m == M) {
            sg[M - 1] += wi * ga_u0[i];
          } else {
            sg[m - 1] += wi * ga_u0[i];
            sg[m] += wi * ga_v0[i];
          }
          const double wr = wi * r_row0[i];
          for (int j = 0; j < p; ++j) {
            sg[M + j] += wr * Xs_base[static_cast<size_t>(j) * n_base + i];
          }
        }
      } else {
        for (int g = 0; g < n_pat; ++g) {
          double* sg = S_pat.data() + static_cast<size_t>(g) * nv;
          for (int e = comp_pat_ptr[g]; e < comp_pat_ptr[g + 1]; ++e) {
            const int u = comp_edge_dst[e];
            const double wi = comp_edge_w[e];
            const int m = state_of_row[u];
            if (m == 0) {
              sg[0] += wi * ga_u0[u];
            } else if (m == M) {
              sg[M - 1] += wi * ga_u0[u];
            } else {
              sg[m - 1] += wi * ga_u0[u];
              sg[m] += wi * ga_v0[u];
            }
            const double wr = wi * r_row0[u];
            for (int j = 0; j < p; ++j) {
              sg[M + j] += wr * Xs_base[static_cast<size_t>(j) * n_base + u];
            }
          }
        }
      }

      if (penalized) {
        for (int j = 0; j < p; ++j) {
          const double* Pj = P_orig + static_cast<size_t>(j) * p;
          double s = 0.0;
          for (int i = 0; i < p; ++i) s += Pj[i] * init_ptr[M + i];
          P_beta_init[j] = s;
        }
      }
      has_pat_scores = true;
    }
  }

  // 3. Unpack RCS specs & interaction rules (for ordinary bootstrap)
  const int n_rcs = is_boot ? static_cast<int>(rcs_specs_r.size()) : 0;
  std::vector<RcsSpec> rcs_specs(n_rcs);
  int max_U = 1;
  bool any_rcs_updatable = false;
  for (int r = 0; r < n_rcs; ++r) {
    list sp = rcs_specs_r[r];
    RcsSpec& s = rcs_specs[r];
    SEXP bt_sexp = sp["basis_type"];
    s.basis_type = (bt_sexp != R_NilValue && Rf_length(bt_sexp) >= 1)
        ? cpp11::as_cpp<int>(bt_sexp)
        : 0;
    if (s.basis_type != 0 && s.basis_type != 1) {
      cpp11::stop("Unsupported basis_type in rcs_specs_r.");
    }
    s.nk = cpp11::as_cpp<int>(sp["nk"]);
    s.updatable = cpp11::as_cpp<bool>(sp["updatable"]);
    SEXP fr_sexp = sp["fractied"];
    s.fractied = (fr_sexp != R_NilValue && Rf_length(fr_sexp) >= 1)
        ? cpp11::as_cpp<double>(fr_sexp)
        : 0.05;
    doubles u_v = sp["u_vals"];
    integers pp = sp["pat_ptr"];
    integers pu = sp["pat_u_idx"];
    integers pc = sp["pat_u_cnt"];
    doubles ok = sp["orig_knots"];
    integers nc = sp["nonlin_cols"];
    s.U = static_cast<int>(u_v.size());
    max_U = std::max(max_U, s.U);
    s.u_vals = REAL(SEXP(u_v));
    s.pat_ptr = INTEGER(SEXP(pp));
    s.pat_u_idx = INTEGER(SEXP(pu));
    s.pat_u_cnt = INTEGER(SEXP(pc));
    s.orig_knots = REAL(SEXP(ok));
    s.nonlin_cols.resize(nc.size());
    for (int j = 0; j < static_cast<int>(nc.size()); ++j) {
      s.nonlin_cols[j] = nc[j] - 1;
    }
    const int expected_cols = (s.basis_type == 1) ? (s.nk - 1) : (s.nk - 2);
    const int min_nk = (s.basis_type == 1) ? 2 : 3;
    const int max_nk = (s.basis_type == 1) ? (NsBasisCtx::kMaxDf + 1) : 64;
    if (s.nk < min_nk || s.nk > max_nk || static_cast<int>(ok.size()) != s.nk ||
        (s.updatable && static_cast<int>(s.nonlin_cols.size()) != expected_cols)) {
      s.updatable = false;
    }
    if (s.updatable) {
      any_rcs_updatable = true;
      doubles xv = sp["x_vals"];
      const double* xv_ptr = REAL(SEXP(xv));
      s.x_grouped.resize(n_base);
      for (int idx = 0; idx < n_base; ++idx) {
        s.x_grouped[idx] = xv_ptr[src_base[idx]];
      }
    }
  }

  const int n_ia = static_cast<int>(ia_target.size());
  std::vector<IaRule> ia_rules(n_ia);
  const int* iat_ptr = (n_ia > 0) ? INTEGER(SEXP(ia_target)) : nullptr;
  const int* ia1_ptr = (n_ia > 0) ? INTEGER(SEXP(ia_p1)) : nullptr;
  const int* ia2_ptr = (n_ia > 0) ? INTEGER(SEXP(ia_p2)) : nullptr;
  const int* ia3_ptr = (n_ia > 0) ? INTEGER(SEXP(ia_p3)) : nullptr;
  for (int i = 0; i < n_ia; ++i) {
    ia_rules[i].target = iat_ptr[i] - 1;
    ia_rules[i].p1 = ia1_ptr[i] - 1;
    ia_rules[i].p2 = ia2_ptr[i] - 1;
    ia_rules[i].p3 = (ia3_ptr[i] > 0) ? (ia3_ptr[i] - 1) : -1;
  }

  const int* pfac_ptr = (n_fac_lvls > 0) ? INTEGER(SEXP(pat_fac_ptr)) : nullptr;
  const int* pfac_lvl = (n_fac_lvls > 0) ? INTEGER(SEXP(pat_fac_lvl)) : nullptr;

  // 3b. Detect largest mutually-exclusive non-mutable 0/1 one-hot indicator group
  //     (e.g. factor `yprev` dummies) ONCE per batch for exact sparse H_bb / H_ab / matvec!
  std::vector<int> oh_cols, dense_cols;
  std::vector<int16_t> oh_id_base;
  if (p >= 3 && n_base >= 2) {
    std::vector<char> col_mut(p, 0);
    for (int r = 0; r < n_rcs; ++r) {
      for (int c : rcs_specs[r].nonlin_cols) {
        if (c >= 0 && c < p) col_mut[c] = 1;
      }
    }
    for (int ia = 0; ia < n_ia; ++ia) {
      if (ia_rules[ia].target >= 0 && ia_rules[ia].target < p) {
        col_mut[ia_rules[ia].target] = 1;
      }
    }
    std::vector<int> bin_cols;
    for (int j = 0; j < p; ++j) {
      if (col_mut[j]) continue;
      const double* xj = Xs_base.data() + static_cast<size_t>(j) * n_base;
      bool is_bin = true;
      for (int i = 0; i < n_base; ++i) {
        if (xj[i] != 0.0 && xj[i] != 1.0) {
          is_bin = false;
          break;
        }
      }
      if (is_bin) bin_cols.push_back(j);
    }
    const int nb = static_cast<int>(bin_cols.size());
    if (nb >= 2) {
      std::vector<char> overlap(static_cast<size_t>(nb) * nb, 0);
      std::vector<int> active_b;
      active_b.reserve(nb);
      for (int i = 0; i < n_base; ++i) {
        active_b.clear();
        for (int a = 0; a < nb; ++a) {
          if (Xs_base[static_cast<size_t>(bin_cols[a]) * n_base + i] == 1.0) {
            active_b.push_back(a);
          }
        }
        const int na = static_cast<int>(active_b.size());
        for (int u = 0; u < na; ++u) {
          for (int v = u + 1; v < na; ++v) {
            overlap[static_cast<size_t>(active_b[u]) * nb + active_b[v]] = 1;
            overlap[static_cast<size_t>(active_b[v]) * nb + active_b[u]] = 1;
          }
        }
      }
      std::vector<int> best_grp;
      std::vector<int> cur_grp;
      for (int s = 0; s < nb; ++s) {
        cur_grp.clear();
        cur_grp.push_back(s);
        for (int t = 0; t < nb; ++t) {
          if (t == s) continue;
          bool ok = true;
          for (int m : cur_grp) {
            if (overlap[static_cast<size_t>(m) * nb + t]) {
              ok = false;
              break;
            }
          }
          if (ok) cur_grp.push_back(t);
        }
        if (cur_grp.size() > best_grp.size()) {
          best_grp = cur_grp;
        }
      }
      if (best_grp.size() >= 2) {
        std::sort(best_grp.begin(), best_grp.end());
        std::vector<char> is_oh(p, 0);
        oh_cols.reserve(best_grp.size());
        for (int a : best_grp) {
          oh_cols.push_back(bin_cols[a]);
          is_oh[bin_cols[a]] = 1;
        }
        for (int j = 0; j < p; ++j) {
          if (!is_oh[j]) dense_cols.push_back(j);
        }
        oh_id_base.assign(n_base, static_cast<int16_t>(oh_cols.size()));
        for (int c = 0; c < static_cast<int>(oh_cols.size()); ++c) {
          const double* xj = Xs_base.data() + static_cast<size_t>(oh_cols[c]) * n_base;
          for (int i = 0; i < n_base; ++i) {
            if (xj[i] == 1.0) oh_id_base[i] = static_cast<int16_t>(c);
          }
        }
      }
    }
  }
  const int G_oh = static_cast<int>(oh_cols.size());
  const int p_dense_oh = static_cast<int>(dense_cols.size());
  const bool has_oh = (G_oh >= 2);

  // 4. Allocate outputs BEFORE parallel region
  writable::doubles_matrix<> coef_mat(nv, n_boot);
  double* coef_mat_ptr = REAL(SEXP(coef_mat));
  std::fill(coef_mat_ptr, coef_mat_ptr + static_cast<size_t>(nv) * n_boot, NA_REAL);

  std::vector<char> fallback_flags(n_boot, 0);
  std::vector<std::vector<double>> knots_buf(n_rcs);
  std::vector<int> rcs_any_shifted(n_rcs, 0);
  for (int r = 0; r < n_rcs; ++r) {
    knots_buf[r].assign(static_cast<size_t>(rcs_specs[r].nk) * n_boot, NA_REAL);
  }

  // Strict zero-oversubscription threading:
  //   n_threads <= 1 => strictly single-threaded (0 OpenMP calls!)
  //   n_threads >  1 => clamp to min(n_threads, omp_get_max_threads(), omp_get_thread_limit(), n_boot)
  int threads = 1;
#ifdef _OPENMP
  if (n_threads > 1) {
    const int cap = std::min(omp_get_max_threads(), omp_get_thread_limit());
    threads = std::max(1, std::min(n_threads, std::min(cap, std::max(n_boot, 1))));
  }
#endif

  // X_work is ONLY needed when rcs() knots actually shift (zero-copy read-only X otherwise!)
  const bool need_X_work = (is_boot && any_rcs_updatable);

  auto process_draw = [&](const int b,
                          ThreadWorkspace& tw,
                          std::vector<double>& W_state,
                          std::vector<int>& start_act,
                          std::vector<char>& rcs_shifted_draw,
                          std::vector<int>& local_any_shifted) {
    const double* pw = pw_mat + static_cast<size_t>(b) * n_pat;

    bool bad_w = false;
    double total_rows_boot = 0.0;
    for (int g = 0; g < n_pat; ++g) {
      const double wg = pw[g];
      if (!std::isfinite(wg) || wg < 0.0) {
        bad_w = true;
        break;
      }
      if (is_boot && wg > 0.0) {
        total_rows_boot += wg * static_cast<double>(pat_rc_ptr[g]);
      }
    }
    if (bad_w) {
      fallback_flags[b] = 1;
      return;
    }

    if (is_boot && n_fac_lvls > 0) {
      std::fill(tw.fac_seen.begin(), tw.fac_seen.begin() + n_fac_lvls, 0);
      for (int g = 0; g < n_pat; ++g) {
        if (pw[g] > 0.0) {
          const int e0 = pfac_ptr[g];
          const int e1 = pfac_ptr[g + 1];
          for (int e = e0; e < e1; ++e) tw.fac_seen[pfac_lvl[e]] = 1;
        }
      }
      for (int l = 0; l < n_fac_lvls; ++l) {
        if (!tw.fac_seen[l]) {
          fallback_flags[b] = 1;
          return;
        }
      }
    }

    bool any_shifted_b = false;
    bool rcs_ok = true;
    if (is_boot && n_rcs > 0) {
      for (int r = 0; r < n_rcs; ++r) {
        const RcsSpec& sp = rcs_specs[r];
        std::fill(tw.u_cnt.begin(), tw.u_cnt.begin() + sp.U, 0);
        for (int g = 0; g < n_pat; ++g) {
          const double wg = pw[g];
          if (wg > 0.0) {
            const int64_t mult = static_cast<int64_t>(std::llround(wg));
            const int e0 = sp.pat_ptr[g];
            const int e1 = sp.pat_ptr[g + 1];
            for (int e = e0; e < e1; ++e) {
              tw.u_cnt[sp.pat_u_idx[e]] += mult * static_cast<int64_t>(sp.pat_u_cnt[e]);
            }
          }
        }
        double* k_dst = knots_buf[r].data() + static_cast<size_t>(b) * sp.nk;
        const bool k_ok = (sp.basis_type == 1)
            ? compute_ns_knots_from_counts(
                  sp.u_vals, sp.U, tw.u_cnt.data(), sp.nk,
                  tw.val_act, tw.cum_act, k_dst)
            : compute_rcs_knots_from_counts(
                  sp.u_vals, sp.U, tw.u_cnt.data(), sp.nk, sp.fractied,
                  tw.val_act, tw.cum_act, k_dst);
        if (!k_ok) {
          rcs_ok = false;
          break;
        }
        const double shift_tol = (sp.basis_type == 1) ? 1e-13 : 1e-12;
        bool shifted = false;
        for (int j = 0; j < sp.nk; ++j) {
          if (std::abs(k_dst[j] - sp.orig_knots[j]) > shift_tol) {
            shifted = true;
            break;
          }
        }
        rcs_shifted_draw[r] = shifted ? 1 : 0;
        if (shifted) {
          if (!sp.updatable) {
            rcs_ok = false;
            break;
          }
          any_shifted_b = true;
        }
      }
      if (!rcs_ok) {
        for (int r = 0; r < n_rcs; ++r) {
          double* k_dst = knots_buf[r].data() + static_cast<size_t>(b) * rcs_specs[r].nk;
          std::fill(k_dst, k_dst + rcs_specs[r].nk, NA_REAL);
        }
        fallback_flags[b] = 1;
        return;
      }
    }

    XView xv_solve{
        Xs_base.data(), n_base, n_base, nullptr,
        has_oh ? oh_id_base.data() : nullptr,
        has_oh ? oh_cols.data() : nullptr,
        has_oh ? dense_cols.data() : nullptr,
        G_oh, p_dense_oh};
    const double* ws_solve = tw.ws_base.data();
    const int* start_solve = start_base.data();
    bool all_pos = true;
    double sumwt = 0.0;
    double scale_w = 1.0;

    if (use_comp) {
      std::fill(tw.ws_base.begin(), tw.ws_base.begin() + n_base, 0.0);
      for (int g = 0; g < n_pat; ++g) {
        const double wg = pw[g];
        if (wg == 0.0) continue;
        const int e0 = comp_pat_ptr[g];
        const int e1 = comp_pat_ptr[g + 1];
        for (int e = e0; e < e1; ++e) {
          tw.ws_base[comp_edge_dst[e]] += wg * comp_edge_w[e];
        }
      }
      int n_pos_b = 0;
      for (int m = 0; m < K; ++m) {
        double wm = 0.0;
        const int s = start_base[m], e = start_base[m + 1];
        for (int i = s; i < e; ++i) {
          const double wi = tw.ws_base[i];
          if (wi > 0.0) {
            wm += wi;
            ++n_pos_b;
          } else {
            all_pos = false;
          }
        }
        W_state[m] = wm;
        sumwt += wm;
      }
      bool supp_ok = (n_pos_b >= 2 && sumwt > 0.0);
      for (int m = 0; m < K; ++m) {
        if (!(W_state[m] > 0.0)) supp_ok = false;
      }
      if (!supp_ok) {
        fallback_flags[b] = 1;
        return;
      }
      if (normwt) {
        scale_w = (is_boot ? total_rows_boot : static_cast<double>(n_orig_rows)) / sumwt;
        for (int i = 0; i < n_base; ++i) tw.ws_base[i] *= scale_w;
        for (int m = 0; m < K; ++m) W_state[m] *= scale_w;
        sumwt *= scale_w;
      }
      if (any_shifted_b) {
        std::memcpy(tw.X_work.data(), Xs_base.data(),
                    sizeof(double) * static_cast<size_t>(n_base) * p);
        for (int r = 0; r < n_rcs; ++r) {
          if (!rcs_shifted_draw[r]) continue;
          const RcsSpec& sp = rcs_specs[r];
          const double* k_cur = knots_buf[r].data() + static_cast<size_t>(b) * sp.nk;
          if (sp.basis_type == 1) {
            if (!update_ns_basis_cols(
                    sp.x_grouped.data(), n_base, k_cur, sp.nk,
                    sp.nonlin_cols.data(), tw.X_work.data())) {
              for (int rr = 0; rr < n_rcs; ++rr) {
                double* kd = knots_buf[rr].data() + static_cast<size_t>(b) * rcs_specs[rr].nk;
                std::fill(kd, kd + rcs_specs[rr].nk, NA_REAL);
              }
              fallback_flags[b] = 1;
              return;
            }
          } else {
            update_rcs_basis_cols(
                sp.x_grouped.data(), n_base, k_cur, sp.nk,
                sp.nonlin_cols.data(), tw.X_work.data());
          }
        }
        for (int ia = 0; ia < n_ia; ++ia) {
          const IaRule& rule = ia_rules[ia];
          double* dst = tw.X_work.data() + static_cast<size_t>(rule.target) * n_base;
          const double* c1 = tw.X_work.data() + static_cast<size_t>(rule.p1) * n_base;
          const double* c2 = tw.X_work.data() + static_cast<size_t>(rule.p2) * n_base;
          if (rule.p3 < 0) {
            for (int idx = 0; idx < n_base; ++idx) dst[idx] = c1[idx] * c2[idx];
          } else {
            const double* c3 = tw.X_work.data() + static_cast<size_t>(rule.p3) * n_base;
            for (int idx = 0; idx < n_base; ++idx) dst[idx] = c1[idx] * c2[idx] * c3[idx];
          }
        }
        xv_solve.X = tw.X_work.data();
      }
    } else {
      int n_pos_b = 0;
      for (int m = 0; m < K; ++m) {
        double wm = 0.0;
        const int s = start_base[m], e = start_base[m + 1];
        for (int i = s; i < e; ++i) {
          const double wi = orig_w_grouped[i] * pw[pat_grouped[i]];
          tw.ws_base[i] = wi;
          if (wi > 0.0) {
            wm += wi;
            ++n_pos_b;
          } else {
            all_pos = false;
          }
        }
        W_state[m] = wm;
        sumwt += wm;
      }
      bool supp_ok = (n_pos_b >= 3 && sumwt > 0.0);
      for (int m = 0; m < K; ++m) {
        if (!(W_state[m] > 0.0)) supp_ok = false;
      }
      if (!supp_ok) {
        for (int r = 0; r < n_rcs; ++r) {
          double* k_dst = knots_buf[r].data() + static_cast<size_t>(b) * rcs_specs[r].nk;
          std::fill(k_dst, k_dst + rcs_specs[r].nk, NA_REAL);
        }
        fallback_flags[b] = 1;
        return;
      }
      if (normwt) {
        scale_w = (is_boot ? total_rows_boot : static_cast<double>(n_orig_rows)) / sumwt;
        for (int i = 0; i < n_base; ++i) tw.ws_base[i] *= scale_w;
        for (int m = 0; m < K; ++m) W_state[m] *= scale_w;
        sumwt *= scale_w;
      }

      if (any_shifted_b) {
        // Must materialize active rows into X_work to overwrite shifted rcs() columns
        int pos = 0;
        start_act[0] = 0;
        for (int m = 0; m < K; ++m) {
          const int s = start_base[m], e = start_base[m + 1];
          for (int i = s; i < e; ++i) {
            const double wi = tw.ws_base[i];
            if (wi > 0.0) {
              tw.act_src[pos] = i;
              tw.ws_act[pos] = wi;
              ++pos;
            }
          }
          start_act[m + 1] = pos;
        }
        const int n_act = pos;
        for (int j = 0; j < p; ++j) {
          const double* src = Xs_base.data() + static_cast<size_t>(j) * n_base;
          double* dst = tw.X_work.data() + static_cast<size_t>(j) * n_act;
          for (int r = 0; r < n_act; ++r) dst[r] = src[tw.act_src[r]];
        }
        for (int r = 0; r < n_rcs; ++r) {
          if (!rcs_shifted_draw[r]) continue;
          const RcsSpec& sp = rcs_specs[r];
          const double* xg = sp.x_grouped.data();
          for (int idx = 0; idx < n_act; ++idx) tw.x_rcs_act[idx] = xg[tw.act_src[idx]];
          const double* k_cur = knots_buf[r].data() + static_cast<size_t>(b) * sp.nk;
          if (sp.basis_type == 1) {
            if (!update_ns_basis_cols(
                    tw.x_rcs_act.data(), n_act, k_cur, sp.nk,
                    sp.nonlin_cols.data(), tw.X_work.data())) {
              for (int rr = 0; rr < n_rcs; ++rr) {
                double* kd = knots_buf[rr].data() + static_cast<size_t>(b) * rcs_specs[rr].nk;
                std::fill(kd, kd + rcs_specs[rr].nk, NA_REAL);
              }
              fallback_flags[b] = 1;
              return;
            }
          } else {
            update_rcs_basis_cols(
                tw.x_rcs_act.data(), n_act, k_cur, sp.nk,
                sp.nonlin_cols.data(), tw.X_work.data());
          }
        }
        for (int ia = 0; ia < n_ia; ++ia) {
          const IaRule& rule = ia_rules[ia];
          double* dst = tw.X_work.data() + static_cast<size_t>(rule.target) * n_act;
          const double* c1 = tw.X_work.data() + static_cast<size_t>(rule.p1) * n_act;
          const double* c2 = tw.X_work.data() + static_cast<size_t>(rule.p2) * n_act;
          if (rule.p3 < 0) {
            for (int idx = 0; idx < n_act; ++idx) dst[idx] = c1[idx] * c2[idx];
          } else {
            const double* c3 = tw.X_work.data() + static_cast<size_t>(rule.p3) * n_act;
            for (int idx = 0; idx < n_act; ++idx) dst[idx] = c1[idx] * c2[idx] * c3[idx];
          }
        }
        xv_solve.X = tw.X_work.data();
        xv_solve.ld = n_act;
        xv_solve.n_act = n_act;
        xv_solve.act_idx = nullptr;
        if (has_oh) {
          for (int r = 0; r < n_act; ++r) tw.oh_id_act[r] = oh_id_base[tw.act_src[r]];
          xv_solve.oh_id = tw.oh_id_act.data();
        }
        ws_solve = tw.ws_act.data();
        start_solve = start_act.data();
        all_pos = true;
      } else if (!all_pos && n_pos_b <= (n_base * 85) / 100) {
        // Zero-copy read-only X in ordinary bootstrap: build only the tiny
        // active-row index vector `act_src` (0 MB X_work copy!) and skip all
        // zero-weight rows in matvec / eval_rows / assemble_x!
        int pos = 0;
        start_act[0] = 0;
        for (int m = 0; m < K; ++m) {
          const int s = start_base[m], e = start_base[m + 1];
          for (int i = s; i < e; ++i) {
            const double wi = tw.ws_base[i];
            if (wi > 0.0) {
              tw.act_src[pos] = i;
              tw.ws_act[pos] = wi;
              ++pos;
            }
          }
          start_act[m + 1] = pos;
        }
        xv_solve.X = Xs_base.data();
        xv_solve.ld = n_base;
        xv_solve.n_act = pos;
        xv_solve.act_idx = tw.act_src.data();
        ws_solve = tw.ws_act.data();
        start_solve = start_act.data();
        all_pos = true;
      }
    }

    // 0.02 ms One-Step Score Jump from precomputed patient score matrix S_pat!
    const double wt_inv_scale = (!penalized && sumwt_0 > 0.0 && sumwt > 0.0) ? (sumwt_0 / sumwt) : 1.0;
    const double* start_theta_ptr = init_ptr;
    const double n_for_grad = is_boot ? total_rows_boot : static_cast<double>(n_orig_rows);
    double* out_col = coef_mat_ptr + static_cast<size_t>(b) * nv;

    if (has_pat_scores && !any_shifted_b) {
      std::fill(tw.g0_jump.begin(), tw.g0_jump.end(), 0.0);
      for (int g = 0; g < n_pat; ++g) {
        const double wg = pw[g];
        if (wg == 0.0) continue;
        const double* sg = S_pat.data() + static_cast<size_t>(g) * nv;
        for (int k = 0; k < nv; ++k) tw.g0_jump[k] += wg * sg[k];
      }
      if (normwt && scale_w != 1.0) {
        for (int k = 0; k < nv; ++k) tw.g0_jump[k] *= scale_w;
      }
      if (penalized) {
        for (int j = 0; j < p; ++j) tw.g0_jump[M + j] -= P_beta_init[j];
      }
      double g0_max = 0.0;
      for (int k = 0; k < nv; ++k) g0_max = std::max(g0_max, std::abs(tw.g0_jump[k]));
      if (g0_max <= 1e-13 * std::max(1.0, n_for_grad / 1000.0)) {
        // Already at exact MLE (e.g. unit weights)!
        std::memcpy(out_col, init_ptr, static_cast<size_t>(nv) * sizeof(double));
        if (scale_x && p > 0) {
          double shift = 0.0;
          for (int j = 0; j < p; ++j) {
            const double bj = out_col[M + j] / xsd_ptr[j];
            out_col[M + j] = bj;
            shift += bj * xbar_ptr[j];
          }
          for (int m = 0; m < M; ++m) out_col[m] -= shift;
        }
        return;
      }
      apply_cached_schur_pure(
          M, p, c_Daa, c_Laa, c_Z, c_Ls,
          tw.g0_jump.data(), tw.g0_jump.data() + M,
          tw.delta_a.data(), tw.delta_b.data());
      double max_jump = 0.0;
      for (int m = 0; m < M; ++m) {
        const double dm = tw.delta_a[m] * wt_inv_scale;
        max_jump = std::max(max_jump, std::abs(dm));
        tw.theta_start[m] = init_ptr[m] + dm;
      }
      for (int j = 0; j < p; ++j) {
        const double dj = tw.delta_b[j] * wt_inv_scale;
        max_jump = std::max(max_jump, std::abs(dj));
        tw.theta_start[M + j] = init_ptr[M + j] + dj;
      }
      bool jump_ok = std::isfinite(max_jump) && max_jump < 4.0;
      if (jump_ok) {
        for (int m = 1; m < M; ++m) {
          if (!(tw.theta_start[m - 1] > tw.theta_start[m] + 1e-6)) {
            jump_ok = false;
            break;
          }
        }
      }
      if (jump_ok) {
        start_theta_ptr = tw.theta_start.data();
      }
    }

    const bool ok = solve_single_draw(
        K, M, p, xv_solve, start_solve, W_state.data(), sumwt, wt_inv_scale,
        ws_solve, all_pos, P_orig, penalized, start_theta_ptr,
        has_cache, c_Daa, c_Laa, c_Z, c_Ls,
        maxit, objtol, gradtol, paramtol, maxetastep,
        scale_x, n_for_grad, solver_mode, tw, out_col);

    if (!ok) {
      std::fill(out_col, out_col + nv, NA_REAL);
      for (int r = 0; r < n_rcs; ++r) {
        double* k_dst = knots_buf[r].data() + static_cast<size_t>(b) * rcs_specs[r].nk;
        std::fill(k_dst, k_dst + rcs_specs[r].nk, NA_REAL);
      }
      fallback_flags[b] = 1;
      return;
    }

    if (scale_x && p > 0) {
      double shift = 0.0;
      for (int j = 0; j < p; ++j) {
        const double bj = out_col[M + j] / xsd_ptr[j];
        out_col[M + j] = bj;
        shift += bj * xbar_ptr[j];
      }
      for (int m = 0; m < M; ++m) out_col[m] -= shift;
    }

    for (int r = 0; r < n_rcs; ++r) {
      if (rcs_shifted_draw[r]) local_any_shifted[r] = 1;
    }
  };

  constexpr int kOuterChunk = 256;
  if (threads <= 1) {
    // Pure serial execution: ZERO OpenMP runtime calls, ZERO threads spawned!
    ThreadWorkspace tw;
    tw.init(n_base, M, p, max_U, n_fac_lvls, need_X_work);
    std::vector<double> W_state(K);
    std::vector<int> start_act(K + 1);
    std::vector<char> rcs_shifted_draw(std::max(n_rcs, 1), 0);

    for (int b0 = 0; b0 < n_boot; b0 += kOuterChunk) {
      R_CheckUserInterrupt();
      const int b1 = std::min(b0 + kOuterChunk, n_boot);
      for (int b = b0; b < b1; ++b) {
        process_draw(b, tw, W_state, start_act, rcs_shifted_draw, rcs_any_shifted);
      }
    }
  } else {
#ifdef _OPENMP
    for (int b0 = 0; b0 < n_boot; b0 += kOuterChunk) {
      R_CheckUserInterrupt();
      const int b1 = std::min(b0 + kOuterChunk, n_boot);
      if ((b1 - b0) < 2) {
        ThreadWorkspace tw;
        tw.init(n_base, M, p, max_U, n_fac_lvls, need_X_work);
        std::vector<double> W_state(K);
        std::vector<int> start_act(K + 1);
        std::vector<char> rcs_shifted_draw(std::max(n_rcs, 1), 0);
        for (int b = b0; b < b1; ++b) {
          process_draw(b, tw, W_state, start_act, rcs_shifted_draw, rcs_any_shifted);
        }
      } else {
        #pragma omp parallel num_threads(threads)
        {
          ThreadWorkspace tw;
          tw.init(n_base, M, p, max_U, n_fac_lvls, need_X_work);
          std::vector<double> W_state(K);
          std::vector<int> start_act(K + 1);
          std::vector<char> rcs_shifted_draw(std::max(n_rcs, 1), 0);
          std::vector<int> local_any_shifted(std::max(n_rcs, 1), 0);

          #pragma omp for schedule(dynamic, 4)
          for (int b = b0; b < b1; ++b) {
            process_draw(b, tw, W_state, start_act, rcs_shifted_draw, local_any_shifted);
          }

          #pragma omp critical
          {
            for (int r = 0; r < n_rcs; ++r) {
              if (local_any_shifted[r]) rcs_any_shifted[r] = 1;
            }
          }
        }
      }
    }
#else
    ThreadWorkspace tw;
    tw.init(n_base, M, p, max_U, n_fac_lvls, need_X_work);
    std::vector<double> W_state(K);
    std::vector<int> start_act(K + 1);
    std::vector<char> rcs_shifted_draw(std::max(n_rcs, 1), 0);
    for (int b0 = 0; b0 < n_boot; b0 += kOuterChunk) {
      R_CheckUserInterrupt();
      const int b1 = std::min(b0 + kOuterChunk, n_boot);
      for (int b = b0; b < b1; ++b) {
        process_draw(b, tw, W_state, start_act, rcs_shifted_draw, rcs_any_shifted);
      }
    }
#endif
  }

  writable::logicals fb_out(n_boot);
  for (int b = 0; b < n_boot; ++b) {
    fb_out[b] = fallback_flags[b] ? TRUE : FALSE;
  }

  writable::list knots_list(n_rcs);
  writable::logicals shifted_out(n_rcs);
  for (int r = 0; r < n_rcs; ++r) {
    shifted_out[r] = rcs_any_shifted[r] ? TRUE : FALSE;
    if (rcs_any_shifted[r]) {
      writable::doubles_matrix<> km(rcs_specs[r].nk, n_boot);
      std::memcpy(REAL(SEXP(km)), knots_buf[r].data(),
                  sizeof(double) * static_cast<size_t>(rcs_specs[r].nk) * n_boot);
      knots_list[r] = km;
    } else {
      knots_list[r] = R_NilValue;
    }
  }

  writable::list out(4);
  out[0] = coef_mat;
  out[1] = fb_out;
  out[2] = knots_list;
  out[3] = shifted_out;
  out.names() = {"coef_mat", "fallback", "knots_list", "rcs_shifted"};
  return out;
}
