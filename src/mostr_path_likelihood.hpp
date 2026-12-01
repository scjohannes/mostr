// Log-likelihood of a proportional-odds Markov transition model when some
// visits have no exactly observed state, with its exact first and second
// derivatives and deterministic chunked OpenMP parallelism.
//
// Observed transitions enter as ordinary cell probabilities. A run of visits
// whose states are known only to lie in a range of states (a "stretch"; an
// unobserved visit is the range of states it could be in) enters as the
// probability of all state paths consistent with the ranges, summed by a
// forward recursion over the states in each step's range. Derivatives with
// respect to theta = c(alpha, beta) come from a forward and a backward pass
// over each stretch (see evaluate_stretches()).
//
// Prior work. This likelihood is not new. The statistical analysis plan of
// the ACTIV-6 trial (version 5.0, 2022-04-01; statisticians Thomas G.
// Stewart and Frank Harrell; section 4.8, "Missing outcome data") specifies
// it for a first-order Markov ordinal model: "if outcome values are observed
// for days 1, 3, and 12, then the likelihood contribution will be"
//   P(Y1 = y1, Y3 = y3, Y12 = y12 | y0, trt)
//     = P(Y12 = y12 | y3, trt) P(Y3 = y3 | y1, trt) P(Y1 = y1 | y0, trt),
// "where the probabilities conditional on outcomes from more than a day
// prior are calculated using the Chapman-Kolmogorov equation for n-step
// transition probabilities", the sum over the states i_1, ..., i_{r-1} of
// the r - 1 days in between of the product of the one-day transition
// probabilities. The forward recursion here computes that sum without
// listing its terms. What this file adds to the plan's formula: states known
// only to lie in a range, an absorbing state that may have been entered
// during a gap, mixed starting states, exact derivatives, and deterministic
// chunked OpenMP parallelism (0.0e+00 bit-exact across 1T vs >1T).
// https://cdn.clinicaltrials.gov/large-docs/86/NCT05890586/SAP_003.pdf
//
// Model: for a design row x and cut-point k = 1..K-1,
//   c_k = plogis(alpha_k + x'beta) = P(Y >= k + 1),
//   P(Y = y) = c_{y-1} - c_y with c_0 = 1 and c_K = 0.
// With g_k = (e_k, x), the derivatives are dc_k = s_k g_k and
// d2c_k = u_k g_k g_k', where s_k = c_k (1 - c_k) and u_k = s_k (1 - 2 c_k).
// With random intercepts, a cluster's shift gamma_c is added to alpha_k +
// x'beta in every row and step of the cluster (Problem::cluster_shift).

#ifndef MOSTR_PATH_LIKELIHOOD_HPP
#define MOSTR_PATH_LIKELIHOOD_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace mostr {
namespace paths {

// The data of one likelihood. All indices are 1-based, as R passes them.
// Matrices are stored by row (row r of an n x p matrix at x + r * p).
//
// Design rows of the stretches. The design row for step u when the previous
// state is j is
//   x_gap[step_rows[u, j]] + x_prev[j],
// and for step 1 of stretch s, whose previous state first_prev[s] is known,
//   x_gap[first_row[s]] + x_prev[first_prev[s]].
// Two layouts use this:
// - general: x_gap holds every distinct design row and x_prev is null;
// - additive: when the previous state enters the model only through columns
//   that depend on nothing else, x_gap holds one row per step with those
//   columns set to 0, x_prev the K rows of those columns, and every
//   step_rows[u, j] of a step is the same row. The linear predictor is then
//   eta(u) + eta_prev(j), one dot product per step instead of one per
//   (step, previous state), and the score is accumulated per step.
struct Problem {
  int thresholds = 0;  // K - 1
  int p = 0;           // length of beta

  // Observed transitions.
  int n_obs = 0;
  const double* x_obs = nullptr;   // n_obs x p
  const int* y_obs = nullptr;      // in 1..K
  const double* w_obs = nullptr;   // weights; rows of weight 0 are skipped
  const int* group_obs = nullptr;  // in 1..n_groups; may be null when no
                                   // group scores are requested
  int n_groups = 0;

  // Stretches.
  int n_gap = 0;
  const double* x_gap = nullptr;   // n_gap x p
  const double* x_prev = nullptr;  // K x p, or null (general layout)
  const int* absorbing = nullptr;  // K flags: from an absorbing state the
                                   // transition is the identity
  int m = 0;                       // stretches
  const int* first_row = nullptr;  // row of x_gap for step 1 (known start;
                                   // ignored for a mixed start)
  const int* first_prev = nullptr; // previous state of step 1 (known start;
                                   // needed only with x_prev)
  const int* first_step = nullptr; // stretch s covers steps first_step[s] ..
  const int* n_steps = nullptr;    //   first_step[s] + n_steps[s] - 1
  const double* stretch_weight = nullptr;
  int n_steps_total = 0;
  const int* lo = nullptr;         // at step u the state lies in lo..hi
  const int* hi = nullptr;
  const int* step_rows = nullptr;  // n_steps_total x K; row of x_gap for
                                   // step u and previous state j, 0 where
                                   // unused. Must be valid for every
                                   // non-absorbing j in the previous step's
                                   // range (t > 1) and, for a mixed start,
                                   // every j with positive weight at step 1;
                                   // ignored at step 1 of a known start.

  // Mixed starting states (optional). When a stretch has an unknown starting
  // state, start_weight_index[s] (1-based, in 1..n_start_weights; 0 for a
  // known starting state) picks a row of start_weights (n_start_weights x K,
  // row-major), holding non-negative weights w_j for j = 1..K (with positive
  // sum and 0 on absorbing states). With n_start_weights == 0 (start_weights
  // null), every stretch has a known starting state and start_weight_index
  // is not read.
  int n_start_weights = 0;
  const double* start_weights = nullptr;    // n_start_weights x K (row-major)
  const int* start_weight_index = nullptr;  // m, 0 or 1..n_start_weights

  // Optional scalar random-intercept shifts gamma_c added to alpha_k + x'beta
  // for every observed row of cluster c and every step of its stretches.
  int n_clusters = 0;
  const double* cluster_shift = nullptr;  // n_clusters
  const int* obs_cluster = nullptr;       // n_obs, in 1..n_clusters
  const int* stretch_cluster = nullptr;   // m, in 1..n_clusters
};

// What evaluate() writes. Pointers that are null are not computed. Matrices
// are stored by column, as R stores them. Rows and stretches with weight 0
// do not enter loglik, the totals or the Hessian, so an impossible
// zero-weight row does not turn the total into NaN.
struct Output {
  int order = 0;                     // 0: loglik; 1: and scores; 2: and Hessian
  double loglik = 0.0;               // -Inf when a weighted term is impossible
  double* stretch_loglik = nullptr;  // m
  double* total_score = nullptr;     // q = K - 1 + p, needs order >= 1
  double* group_scores = nullptr;    // n_groups x q, needs order >= 1
  double* stretch_scores = nullptr;  // m x q, needs order >= 1
  double* hessian = nullptr;         // q x q, needs order 2
  double* cluster_scores = nullptr;  // n_clusters, needs order >= 1 & cluster_shift
};

namespace detail {

// Cut-point quantities of one design row. Both c_k and 1 - c_k are kept
// to full relative precision, because a cell probability c_{y-1} - c_y
// computed from c alone loses all its digits when both are close to 1.
struct CutPoints {
  std::vector<double> upper;          // c_k
  std::vector<double> lower;          // 1 - c_k
  std::vector<double> exp_alpha;      // exp(alpha_k)
  std::vector<double> exp_neg_alpha;  // exp(-alpha_k)
  bool factor = true;

  // exp is slow (about 40 ns per call in the Windows runtime) and caching
  // the design rows was dominated by it, so exp(-|alpha_k + eta|) is formed
  // as exp(-+alpha_k) * exp(-+eta): one exp per row instead of K - 1. The
  // product is within a few ulps of the direct exp. Beyond kFactorLimit
  // the factors could overflow to Inf while the product is finite, so
  // large values take the direct exp.
  static constexpr double kFactorLimit = 300.0;

  CutPoints(const double* alpha, const int thresholds)
      : upper(static_cast<size_t>(thresholds)),
        lower(static_cast<size_t>(thresholds)),
        exp_alpha(static_cast<size_t>(thresholds)),
        exp_neg_alpha(static_cast<size_t>(thresholds)) {
    for (int k = 0; k < thresholds; ++k) {
      exp_alpha[static_cast<size_t>(k)] = std::exp(alpha[k]);
      exp_neg_alpha[static_cast<size_t>(k)] = std::exp(-alpha[k]);
      if (!(std::fabs(alpha[k]) < kFactorLimit)) factor = false;
    }
  }

  void set(const double* alpha, const int thresholds, const double eta) {
    const bool use_factor = factor && std::fabs(eta) < kFactorLimit;
    set(alpha, thresholds, eta, use_factor ? std::exp(eta) : 0.0, use_factor);
  }

  // exp_eta is exp(eta), used only when `factorable`: the caller may form it
  // as a product of cached factors (see evaluate_stretches()).
  void set(const double* alpha, const int thresholds, const double eta,
           const double exp_eta, const bool factorable) {
    set(alpha, eta, exp_eta, factorable, 0, thresholds);
  }

  // Only the cut-points k_begin <= k < k_end (0-based); the others keep
  // stale values and must not be read.
  void set(const double* alpha, const double eta, const double exp_eta,
           const bool factorable, const int k_begin, const int k_end) {
    const bool use_factor =
        factor && factorable && std::fabs(eta) < kFactorLimit;
    const double exp_neg_eta = use_factor ? 1.0 / exp_eta : 0.0;
    for (int k = k_begin; k < k_end; ++k) {
      const double z = alpha[k] + eta;
      double e;
      if (use_factor) {
        e = z >= 0.0
            ? exp_neg_alpha[static_cast<size_t>(k)] * exp_neg_eta
            : exp_alpha[static_cast<size_t>(k)] * exp_eta;
      } else {
        e = std::exp(-std::fabs(z));
      }
      const double big = 1.0 / (1.0 + e);
      const double small = e * big;
      upper[static_cast<size_t>(k)] = z >= 0.0 ? big : small;
      lower[static_cast<size_t>(k)] = z >= 0.0 ? small : big;
    }
  }
};

// P(Y = y) for 1-based y from the cut-point values c (upper) and 1 - c
// (lower) of one row. Whichever form subtracts the smaller numbers is used,
// so the difference keeps its relative precision in both tails.
inline double cell_probability(const double* upper, const double* lower,
                               const int thresholds, const int y) {
  const int lo = y - 1;
  const int hi = y;
  const double c_lo = lo >= 1 ? upper[lo - 1] : 1.0;
  const double c_hi = hi <= thresholds ? upper[hi - 1] : 0.0;
  const double q_lo = lo >= 1 ? lower[lo - 1] : 0.0;
  const double q_hi = hi <= thresholds ? lower[hi - 1] : 1.0;
  return c_lo > 0.5 ? q_hi - q_lo : c_lo - c_hi;
}

// s_k = c_k (1 - c_k) and u_k = s_k (1 - 2 c_k) for 1-based k; 0 outside
// 1..K-1, where c_k is the constant 1 or 0.
inline double slope_at(const double* upper, const double* lower,
                       const int thresholds, const int k) {
  if (k < 1 || k > thresholds) return 0.0;
  return upper[k - 1] * lower[k - 1];
}

inline double curvature_at(const double* upper, const double* lower,
                           const int thresholds, const int k) {
  if (k < 1 || k > thresholds) return 0.0;
  return upper[k - 1] * lower[k - 1] * (lower[k - 1] - upper[k - 1]);
}

// Adds log(factor) to `log_sum` through a running product, so that a log is
// taken once per many factors instead of once per factor.
inline void accumulate_probability(const double factor, double& product,
                                   double& log_sum) {
  if (factor < 1e-100 || factor > 1e100) {
    log_sum += std::log(factor);
    return;
  }
  product *= factor;
  if (product < 1e-200) {
    log_sum += std::log(product);
    product = 1.0;
  }
}

inline double dot(const double* x, const double* beta, const int p) {
  double eta = 0.0;
  for (int l = 0; l < p; ++l) eta += x[l] * beta[l];
  return eta;
}

// Observed transitions, closed form, with deterministic chunked OpenMP.
// Fixed chunk count (independent of n_threads) guarantees 0.0e+00 bit-exactness
// between n_threads = 1 and n_threads > 1.
inline void evaluate_observed(const Problem& d, const double* alpha,
                              const double* beta, Output& out,
                              double& loglik, bool& impossible,
                              const int n_threads) {
  const int thresholds = d.thresholds;
  const int p = d.p;
  const int q = thresholds + p;
  const int order = out.order;
  const int eff_threads = (n_threads > 1) ? n_threads : 1;
  (void)eff_threads;

  const size_t stride = static_cast<size_t>(d.n_groups);
  const bool has_shift = d.cluster_shift != nullptr;
  const bool want_group = (order >= 1 && out.group_scores != nullptr && d.n_groups > 0);
  const bool want_total = (order >= 1 && out.total_score != nullptr);
  const bool want_cluster = (order >= 1 && out.cluster_scores != nullptr);
  const bool want_hess = (order >= 2);

  // Fixed chunk count independent of n_threads for 0.0e+00 bit-exactness.
  const int n_chunks = (d.n_obs >= 2048) ? 8 : ((d.n_obs >= 512) ? 4 : 1);
  const bool by_group_csr = (want_group && n_chunks > 1 && d.n_groups >= n_chunks);
  const bool need_local_group = (want_group && n_chunks > 1 && !by_group_csr);

  std::vector<int> grp_ptr;
  std::vector<int> grp_rows;
  if (by_group_csr) {
    grp_ptr.assign(static_cast<size_t>(d.n_groups + 1), 0);
    for (int i = 0; i < d.n_obs; ++i) {
      grp_ptr[static_cast<size_t>(d.group_obs[i])]++;
    }
    for (int g = 0; g < d.n_groups; ++g) {
      grp_ptr[static_cast<size_t>(g + 1)] += grp_ptr[static_cast<size_t>(g)];
    }
    grp_rows.resize(static_cast<size_t>(d.n_obs));
    std::vector<int> cur(grp_ptr.begin(), grp_ptr.begin() + d.n_groups);
    for (int i = 0; i < d.n_obs; ++i) {
      const int g0 = d.group_obs[i] - 1;
      grp_rows[static_cast<size_t>(cur[static_cast<size_t>(g0)]++)] = i;
    }
  }

  std::vector<double> ll_ch(static_cast<size_t>(n_chunks), 0.0);
  std::vector<unsigned char> imp_ch(static_cast<size_t>(n_chunks), 0);
  std::vector<std::vector<double>> total_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<double>> group_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<double>> cluster_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<double>> aa_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<double>> ax_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<double>> xx_ch(static_cast<size_t>(n_chunks));

  for (int ch = 0; ch < n_chunks; ++ch) {
    if (want_total) total_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(q), 0.0);
    if (need_local_group) {
      group_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(d.n_groups) * q, 0.0);
    }
    if (want_cluster) {
      cluster_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(d.n_clusters), 0.0);
    }
    if (want_hess) {
      aa_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(thresholds) * thresholds, 0.0);
      ax_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(thresholds) * p, 0.0);
      xx_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(p) * p, 0.0);
    }
  }

  auto run_chunk = [&](const int ch) {
    CutPoints cuts(alpha, thresholds);
    double ll_loc = 0.0;
    double unit_product = 1.0;
    bool imp_loc = false;
    double* tot_loc = want_total ? total_ch[static_cast<size_t>(ch)].data() : nullptr;
    double* grp_dst = want_group
        ? (need_local_group ? group_ch[static_cast<size_t>(ch)].data() : out.group_scores)
        : nullptr;
    double* cl_loc = want_cluster ? cluster_ch[static_cast<size_t>(ch)].data() : nullptr;
    double* aa_loc = want_hess ? aa_ch[static_cast<size_t>(ch)].data() : nullptr;
    double* ax_loc = want_hess ? ax_ch[static_cast<size_t>(ch)].data() : nullptr;
    double* xx_loc = want_hess ? xx_ch[static_cast<size_t>(ch)].data() : nullptr;

    auto process_row = [&](const int i) {
      const double w = d.w_obs[i];
      if (w == 0.0) return;
      const double* x_row = d.x_obs + static_cast<size_t>(i) * p;
      double eta = dot(x_row, beta, p);
      if (has_shift) eta += d.cluster_shift[d.obs_cluster[i] - 1];
      cuts.set(alpha, thresholds, eta);
      const int y = d.y_obs[i];
      const double prob = cell_probability(cuts.upper.data(), cuts.lower.data(),
                                           thresholds, y);
      if (!(prob > 0.0)) {
        imp_loc = true;
        return;
      }
      if (w == 1.0) {
        accumulate_probability(prob, unit_product, ll_loc);
      } else {
        ll_loc += w * std::log(prob);
      }
      if (order < 1) return;
      const double* up = cuts.upper.data();
      const double* low = cuts.lower.data();
      const int lo = y - 1;
      const int hi = y;
      const double a_lo = slope_at(up, low, thresholds, lo) / prob;
      const double a_hi = -slope_at(up, low, thresholds, hi) / prob;
      const double slope_coef = w * (a_lo + a_hi);
      if (cl_loc != nullptr) cl_loc[d.obs_cluster[i] - 1] += slope_coef;
      if (grp_dst != nullptr) {
        double* score = grp_dst + (d.group_obs[i] - 1);
        if (lo >= 1) score[stride * static_cast<size_t>(lo - 1)] += w * a_lo;
        if (hi <= thresholds) score[stride * static_cast<size_t>(hi - 1)] += w * a_hi;
        for (int l = 0; l < p; ++l) {
          score[stride * static_cast<size_t>(thresholds + l)] += slope_coef * x_row[l];
        }
      }
      if (tot_loc != nullptr) {
        if (lo >= 1) tot_loc[lo - 1] += w * a_lo;
        if (hi <= thresholds) tot_loc[hi - 1] += w * a_hi;
        for (int l = 0; l < p; ++l) tot_loc[thresholds + l] += slope_coef * x_row[l];
      }
      if (order < 2) return;
      const double b_lo = curvature_at(up, low, thresholds, lo) / prob;
      const double b_hi = -curvature_at(up, low, thresholds, hi) / prob;
      const double h_ll = w * (b_lo - a_lo * a_lo);
      const double h_hh = w * (b_hi - a_hi * a_hi);
      const double h_lh = -w * a_lo * a_hi;
      if (lo >= 1) aa_loc[(lo - 1) + thresholds * (lo - 1)] += h_ll;
      if (hi <= thresholds) aa_loc[(hi - 1) + thresholds * (hi - 1)] += h_hh;
      if (lo >= 1 && hi <= thresholds) {
        aa_loc[(lo - 1) + thresholds * (hi - 1)] += h_lh;
        aa_loc[(hi - 1) + thresholds * (lo - 1)] += h_lh;
      }
      const double v_lo = h_ll + h_lh;
      const double v_hi = h_hh + h_lh;
      for (int l = 0; l < p; ++l) {
        if (lo >= 1) ax_loc[(lo - 1) + thresholds * l] += v_lo * x_row[l];
        if (hi <= thresholds) ax_loc[(hi - 1) + thresholds * l] += v_hi * x_row[l];
      }
      const double v_xx = h_ll + h_hh + 2.0 * h_lh;
      for (int l2 = 0; l2 < p; ++l2) {
        const double scaled = v_xx * x_row[l2];
        for (int l1 = 0; l1 <= l2; ++l1) {
          xx_loc[l1 + static_cast<size_t>(p) * l2] += scaled * x_row[l1];
        }
      }
    };

    if (by_group_csr) {
      const int g0 = static_cast<int>((static_cast<long long>(ch) * d.n_groups) / n_chunks);
      const int g1 = static_cast<int>((static_cast<long long>(ch + 1) * d.n_groups) / n_chunks);
      for (int g = g0; g < g1; ++g) {
        const int p0 = grp_ptr[static_cast<size_t>(g)];
        const int p1 = grp_ptr[static_cast<size_t>(g + 1)];
        for (int idx = p0; idx < p1; ++idx) {
          process_row(grp_rows[static_cast<size_t>(idx)]);
        }
      }
    } else {
      const int r0 = static_cast<int>((static_cast<long long>(ch) * d.n_obs) / n_chunks);
      const int r1 = static_cast<int>((static_cast<long long>(ch + 1) * d.n_obs) / n_chunks);
      for (int i = r0; i < r1; ++i) {
        process_row(i);
      }
    }

    ll_loc += std::log(unit_product);
    ll_ch[static_cast<size_t>(ch)] = ll_loc;
    imp_ch[static_cast<size_t>(ch)] = imp_loc ? 1 : 0;
  };

  if (eff_threads > 1 && n_chunks > 1) {
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(eff_threads)
    for (int ch = 0; ch < n_chunks; ++ch) {
      run_chunk(ch);
    }
#else
    for (int ch = 0; ch < n_chunks; ++ch) run_chunk(ch);
#endif
  } else {
    for (int ch = 0; ch < n_chunks; ++ch) run_chunk(ch);
  }

  // Deterministic sequential reduction over ch = 0..n_chunks-1.
  for (int ch = 0; ch < n_chunks; ++ch) {
    loglik += ll_ch[static_cast<size_t>(ch)];
    if (imp_ch[static_cast<size_t>(ch)]) impossible = true;
    if (want_total) {
      const auto& tc = total_ch[static_cast<size_t>(ch)];
      for (int b = 0; b < q; ++b) out.total_score[b] += tc[static_cast<size_t>(b)];
    }
    if (need_local_group) {
      const auto& gc = group_ch[static_cast<size_t>(ch)];
      const size_t n_el = gc.size();
      for (size_t idx = 0; idx < n_el; ++idx) out.group_scores[idx] += gc[idx];
    }
    if (want_cluster) {
      const auto& cc = cluster_ch[static_cast<size_t>(ch)];
      for (int c = 0; c < d.n_clusters; ++c) out.cluster_scores[c] += cc[static_cast<size_t>(c)];
    }
  }

  if (!want_hess) return;
  double* hessian = out.hessian;
  for (int ch = 0; ch < n_chunks; ++ch) {
    const auto& aa = aa_ch[static_cast<size_t>(ch)];
    const auto& ax = ax_ch[static_cast<size_t>(ch)];
    const auto& xx = xx_ch[static_cast<size_t>(ch)];
    for (int k2 = 0; k2 < thresholds; ++k2) {
      for (int k1 = 0; k1 < thresholds; ++k1) {
        hessian[k1 + static_cast<size_t>(q) * k2] +=
            aa[static_cast<size_t>(k1) + static_cast<size_t>(thresholds) * k2];
      }
    }
    for (int l = 0; l < p; ++l) {
      for (int k = 0; k < thresholds; ++k) {
        const double value = ax[static_cast<size_t>(k) + static_cast<size_t>(thresholds) * l];
        hessian[k + static_cast<size_t>(q) * (thresholds + l)] += value;
        hessian[(thresholds + l) + static_cast<size_t>(q) * k] += value;
      }
    }
    for (int l2 = 0; l2 < p; ++l2) {
      for (int l1 = 0; l1 <= l2; ++l1) {
        const double value = xx[static_cast<size_t>(l1) + static_cast<size_t>(p) * l2];
        hessian[(thresholds + l1) + static_cast<size_t>(q) * (thresholds + l2)] += value;
        if (l1 != l2) {
          hessian[(thresholds + l2) + static_cast<size_t>(q) * (thresholds + l1)] += value;
        }
      }
    }
  }
}

// Stretches. Write f = a_0' M_1 M_2 ... M_T 1, where M_t is the transition
// matrix of step t restricted to the ranges (rows: previous states in the
// previous range, identity rows for absorbing ones; columns: states in the
// step's range) and a_0 picks the known previous state of step 1 (or mixed
// starting weights). Uses fixed chunk partitioning (independent of n_threads)
// and deterministic sequential reduction for 0.0e+00 bit-exactness across
// 1T vs >1T.
inline void evaluate_stretches(const Problem& d, const double* alpha,
                               const double* beta, Output& out,
                               double& loglik, bool& impossible,
                               const int n_threads) {
  const int thresholds = d.thresholds;
  const int states = thresholds + 1;
  const int p = d.p;
  const int q = thresholds + p;
  const int m = d.m;
  const int order = out.order;
  const int eff_threads = (n_threads > 1) ? n_threads : 1;
  (void)eff_threads;
  const double neg_inf = -std::numeric_limits<double>::infinity();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double* x_prev = d.x_prev;
  const bool has_prev = x_prev != nullptr;
  const bool has_shift = d.cluster_shift != nullptr;
  const bool hess_wanted = order >= 2;
  const bool want_total = (order >= 1 && out.total_score != nullptr);
  const bool want_cluster = (order >= 1 && out.cluster_scores != nullptr);

  constexpr double limit = CutPoints::kFactorLimit;
  std::vector<double> eta_gap(static_cast<size_t>(d.n_gap));
  std::vector<double> exp_gap(static_cast<size_t>(d.n_gap));
  if (eff_threads > 1 && d.n_gap >= 1024) {
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(eff_threads)
    for (int r = 0; r < d.n_gap; ++r) {
      const double eta = dot(d.x_gap + static_cast<size_t>(r) * p, beta, p);
      eta_gap[static_cast<size_t>(r)] = eta;
      exp_gap[static_cast<size_t>(r)] = std::fabs(eta) < limit ? std::exp(eta) : 0.0;
    }
#else
    for (int r = 0; r < d.n_gap; ++r) {
      const double eta = dot(d.x_gap + static_cast<size_t>(r) * p, beta, p);
      eta_gap[static_cast<size_t>(r)] = eta;
      exp_gap[static_cast<size_t>(r)] = std::fabs(eta) < limit ? std::exp(eta) : 0.0;
    }
#endif
  } else {
    for (int r = 0; r < d.n_gap; ++r) {
      const double eta = dot(d.x_gap + static_cast<size_t>(r) * p, beta, p);
      eta_gap[static_cast<size_t>(r)] = eta;
      exp_gap[static_cast<size_t>(r)] = std::fabs(eta) < limit ? std::exp(eta) : 0.0;
    }
  }

  std::vector<double> eta_prev(static_cast<size_t>(states), 0.0);
  std::vector<double> exp_prev(static_cast<size_t>(states), 1.0);
  if (has_prev) {
    for (int j = 0; j < states; ++j) {
      const double eta = dot(x_prev + static_cast<size_t>(j) * p, beta, p);
      eta_prev[static_cast<size_t>(j)] = eta;
      exp_prev[static_cast<size_t>(j)] = std::fabs(eta) < limit ? std::exp(eta) : 0.0;
    }
  }

  // Fixed chunk count independent of n_threads guarantees 0.0e+00 bit-exactness
  // between n_threads = 1 and n_threads > 1.
  const int n_chunks = (m >= 256) ? 16 : ((m >= 64) ? 4 : 1);

  std::vector<double> ll_ch(static_cast<size_t>(n_chunks), 0.0);
  std::vector<unsigned char> imp_ch(static_cast<size_t>(n_chunks), 0);
  std::vector<std::vector<double>> total_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<double>> cluster_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<unsigned char>> cluster_nan_ch(static_cast<size_t>(n_chunks));
  std::vector<std::vector<double>> hess_ch(static_cast<size_t>(n_chunks));

  for (int ch = 0; ch < n_chunks; ++ch) {
    if (want_total) total_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(q), 0.0);
    if (want_cluster) {
      cluster_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(d.n_clusters), 0.0);
      cluster_nan_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(d.n_clusters), 0);
    }
    if (hess_wanted) {
      hess_ch[static_cast<size_t>(ch)].assign(static_cast<size_t>(q) * q, 0.0);
    }
  }

  auto run_chunk = [&](const int ch) {
    const int s0 = static_cast<int>((static_cast<long long>(ch) * m) / n_chunks);
    const int s1 = static_cast<int>((static_cast<long long>(ch + 1) * m) / n_chunks);
    if (s0 >= s1) return;

    int longest = 1;
    int r_min = d.n_gap;
    int r_max = -1;
    bool any_weighted = false;
    for (int s = s0; s < s1; ++s) {
      longest = std::max(longest, d.n_steps[s]);
      if (hess_wanted && d.stretch_weight[s] != 0.0) {
        any_weighted = true;
        const int first = d.first_step[s] - 1;
        const int steps = d.n_steps[s];
        const int sw_idx = d.start_weights != nullptr ? d.start_weight_index[s] : 0;
        const double* sw = sw_idx > 0
            ? d.start_weights + static_cast<size_t>(sw_idx - 1) * states
            : nullptr;
        if (sw == nullptr) {
          const int row = d.first_row[s] - 1;
          if (row < r_min) r_min = row;
          if (row > r_max) r_max = row;
        } else {
          for (int j = 1; j <= states; ++j) {
            if (!(sw[j - 1] > 0.0)) continue;
            const int row = d.step_rows[static_cast<size_t>(first) * states + (j - 1)] - 1;
            if (row < r_min) r_min = row;
            if (row > r_max) r_max = row;
          }
        }
        for (int t = 1; t < steps; ++t) {
          const int u = first + t;
          for (int j = d.lo[u - 1]; j <= d.hi[u - 1]; ++j) {
            if (d.absorbing[j - 1]) continue;
            const int row = d.step_rows[static_cast<size_t>(u) * states + (j - 1)] - 1;
            if (row < r_min) r_min = row;
            if (row > r_max) r_max = row;
          }
        }
      }
    }

    const int r_span = (hess_wanted && any_weighted && r_min <= r_max)
        ? (r_max - r_min + 1)
        : 0;

    CutPoints cuts(alpha, thresholds);
    double* tot_loc = want_total ? total_ch[static_cast<size_t>(ch)].data() : nullptr;
    double* cl_loc = want_cluster ? cluster_ch[static_cast<size_t>(ch)].data() : nullptr;
    unsigned char* cl_nan_loc = want_cluster ? cluster_nan_ch[static_cast<size_t>(ch)].data() : nullptr;
    double* hess_loc = hess_wanted ? hess_ch[static_cast<size_t>(ch)].data() : nullptr;

    std::vector<double> gap_curv(
        r_span > 0 ? static_cast<size_t>(r_span) * thresholds : 0, 0.0);
    std::vector<double> prev_curv(
        (r_span > 0 && has_prev) ? static_cast<size_t>(states) * thresholds : 0, 0.0);
    std::vector<double> row_prev(
        (r_span > 0 && has_prev) ? static_cast<size_t>(r_span) * states : 0, 0.0);
    std::vector<double> cross(
        (hess_wanted && any_weighted) ? static_cast<size_t>(q) * q : 0, 0.0);
    std::vector<double> prev_vec(
        (hess_wanted && any_weighted && has_prev) ? static_cast<size_t>(states) * q : 0, 0.0);
    std::vector<double> run_vec((hess_wanted && any_weighted) ? static_cast<size_t>(q) : 0, 0.0);

    const size_t pairs = static_cast<size_t>(longest + 1) * states;
    std::vector<int> row_tab(pairs, -1);
    std::vector<double> prob_tab(pairs * states);
    std::vector<double> s_tab(pairs * thresholds);
    std::vector<double> u_tab(hess_wanted ? pairs * thresholds : 0);
    std::vector<double> fwd(static_cast<size_t>(longest + 1) * states, 0.0);
    std::vector<double> bwd(static_cast<size_t>(longest + 1) * states, 0.0);
    std::vector<double> scale(static_cast<size_t>(longest + 1), 1.0);
    std::vector<double> diff(static_cast<size_t>(thresholds));
    std::vector<double> da_in(hess_wanted ? static_cast<size_t>(states) * q : 0);
    std::vector<double> da_out(da_in.size());
    std::vector<double> v(static_cast<size_t>(thresholds));
    std::vector<double> x_full(static_cast<size_t>(p));
    std::vector<double> score_local(static_cast<size_t>(q));
    std::vector<double> prev_coef(static_cast<size_t>(states), 0.0);

    double ll_loc = 0.0;
    bool imp_loc = false;

    for (int s = s0; s < s1; ++s) {
      const int first = d.first_step[s] - 1;
      const int steps = d.n_steps[s];
      const double weight = d.stretch_weight[s];
      const int cluster = has_shift ? d.stretch_cluster[s] - 1 : 0;
      const double shift = has_shift ? d.cluster_shift[cluster] : 0.0;
      const bool shift_factorable = std::fabs(shift) < limit;
      const double exp_shift = has_shift && shift_factorable ? std::exp(shift) : 1.0;
      const int sw_idx = d.start_weights != nullptr ? d.start_weight_index[s] : 0;
      const double* sw = sw_idx > 0
          ? d.start_weights + static_cast<size_t>(sw_idx - 1) * states
          : nullptr;
      const int first_prev = (sw == nullptr && has_prev) ? d.first_prev[s] : 1;
      auto pair = [&](int t, int j) {
        return static_cast<size_t>(t) * states + (j - 1);
      };
      auto in_range = [&](int t, int& in_lo, int& in_hi) {
        const int u = first + t - 1;
        if (t == 1) {
          in_lo = sw != nullptr ? 1 : first_prev;
          in_hi = sw != nullptr ? states : first_prev;
        } else {
          in_lo = d.lo[u - 1];
          in_hi = d.hi[u - 1];
        }
      };

      // Cell probabilities of every (step, previous state) pair.
      for (int t = 1; t <= steps; ++t) {
        const int u = first + t - 1;
        int in_lo, in_hi;
        in_range(t, in_lo, in_hi);
        const int out_lo = d.lo[u];
        const int out_hi = d.hi[u];
        const int k_lo = std::max(1, out_lo - 1);
        const int k_hi = std::min(thresholds, out_hi);
        for (int j = in_lo; j <= in_hi; ++j) {
          if (t == 1 && sw != nullptr && !(sw[j - 1] > 0.0)) continue;
          if (t > 1 && d.absorbing[j - 1]) continue;
          const int row = (t == 1 && sw == nullptr)
              ? d.first_row[s] - 1
              : d.step_rows[static_cast<size_t>(u) * states + (j - 1)] - 1;
          const size_t at = pair(t, j);
          row_tab[at] = row;
          double eta = eta_gap[static_cast<size_t>(row)] + eta_prev[static_cast<size_t>(j - 1)];
          bool factorable = std::fabs(eta_gap[static_cast<size_t>(row)]) < limit &&
                            std::fabs(eta_prev[static_cast<size_t>(j - 1)]) < limit;
          double exp_eta = exp_gap[static_cast<size_t>(row)] * exp_prev[static_cast<size_t>(j - 1)];
          if (has_shift) {
            eta += shift;
            exp_eta *= exp_shift;
            factorable = factorable && shift_factorable;
          }
          cuts.set(alpha, eta, exp_eta, factorable, k_lo - 1, k_hi);
          const double* up = cuts.upper.data();
          const double* low = cuts.lower.data();
          double* prob = prob_tab.data() + at * states;
          for (int y = out_lo; y <= out_hi; ++y) {
            prob[y - 1] = cell_probability(up, low, thresholds, y);
          }
          if (order >= 1) {
            double* s_row = s_tab.data() + at * thresholds;
            for (int k = k_lo; k <= k_hi; ++k) {
              s_row[k - 1] = slope_at(up, low, thresholds, k);
            }
            if (hess_wanted) {
              double* u_row = u_tab.data() + at * thresholds;
              for (int k = k_lo; k <= k_hi; ++k) {
                u_row[k - 1] = curvature_at(up, low, thresholds, k);
              }
            }
          }
        }
      }

      // Pass 1: forward values.
      bool negative_cell = false;
      bool possible = true;
      double log_f = 0.0;
      double scale_product = 1.0;
      for (int t = 1; t <= steps && possible; ++t) {
        const int u = first + t - 1;
        const int out_lo = d.lo[u];
        const int out_hi = d.hi[u];
        double* a_t = fwd.data() + static_cast<size_t>(t) * states;
        std::fill(a_t + (out_lo - 1), a_t + out_hi, 0.0);
        if (t == 1) {
          if (sw == nullptr) {
            const double* prob = prob_tab.data() + pair(1, first_prev) * states;
            for (int y = out_lo; y <= out_hi; ++y) {
              if (prob[y - 1] < 0.0) negative_cell = true;
              a_t[y - 1] = prob[y - 1];
            }
          } else {
            for (int j = 1; j <= states; ++j) {
              const double w_j = sw[j - 1];
              if (!(w_j > 0.0)) continue;
              const double* prob = prob_tab.data() + pair(1, j) * states;
              for (int y = out_lo; y <= out_hi; ++y) {
                if (prob[y - 1] < 0.0) negative_cell = true;
                a_t[y - 1] += w_j * prob[y - 1];
              }
            }
          }
        } else {
          const double* a_prev = fwd.data() + static_cast<size_t>(t - 1) * states;
          for (int j = d.lo[u - 1]; j <= d.hi[u - 1]; ++j) {
            const double a_j = a_prev[j - 1];
            if (d.absorbing[j - 1]) {
              if (j >= out_lo && j <= out_hi) a_t[j - 1] += a_j;
              continue;
            }
            const double* prob = prob_tab.data() + pair(t, j) * states;
            for (int y = out_lo; y <= out_hi; ++y) {
              if (prob[y - 1] < 0.0) negative_cell = true;
              a_t[y - 1] += a_j * prob[y - 1];
            }
          }
        }
        double total = 0.0;
        for (int y = out_lo; y <= out_hi; ++y) total += a_t[y - 1];
        if (!(total > 0.0) || negative_cell) {
          possible = false;
          break;
        }
        scale[static_cast<size_t>(t)] = total;
        accumulate_probability(total, scale_product, log_f);
        for (int y = out_lo; y <= out_hi; ++y) a_t[y - 1] /= total;
      }
      if (possible) log_f += std::log(scale_product);
      if (out.stretch_loglik != nullptr) {
        out.stretch_loglik[s] = possible ? log_f : neg_inf;
      }
      if (weight != 0.0) {
        if (possible) {
          ll_loc += weight * log_f;
        } else {
          imp_loc = true;
        }
      }
      if (order < 1) continue;
      if (!possible) {
        if (out.stretch_scores != nullptr) {
          for (int b = 0; b < q; ++b) {
            out.stretch_scores[s + static_cast<size_t>(m) * b] = nan;
          }
        }
        if (weight != 0.0 && cl_nan_loc != nullptr) {
          cl_nan_loc[cluster] = 1;
        }
        continue;
      }

      // Pass 2: backward values.
      {
        const int u_last = first + steps - 1;
        double* b_last = bwd.data() + static_cast<size_t>(steps) * states;
        std::fill(b_last, b_last + states, 0.0);
        for (int y = d.lo[u_last]; y <= d.hi[u_last]; ++y) b_last[y - 1] = 1.0;
        for (int t = steps; t >= 2; --t) {
          const int u = first + t - 1;
          const double* b_t = bwd.data() + static_cast<size_t>(t) * states;
          double* b_prev = bwd.data() + static_cast<size_t>(t - 1) * states;
          std::fill(b_prev, b_prev + states, 0.0);
          const int out_lo = d.lo[u];
          const int out_hi = d.hi[u];
          for (int j = d.lo[u - 1]; j <= d.hi[u - 1]; ++j) {
            double value = 0.0;
            if (d.absorbing[j - 1]) {
              if (j >= out_lo && j <= out_hi) value = b_t[j - 1];
            } else {
              const double* prob = prob_tab.data() + pair(t, j) * states;
              for (int y = out_lo; y <= out_hi; ++y) value += prob[y - 1] * b_t[y - 1];
            }
            b_prev[j - 1] = value / scale[static_cast<size_t>(t)];
          }
        }
      }

      // Pass 3: score by the adjoint form and, for order 2, the Hessian.
      std::fill(score_local.begin(), score_local.end(), 0.0);
      if (has_prev) std::fill(prev_coef.begin(), prev_coef.end(), 0.0);
      const bool hess = hess_wanted && weight != 0.0;
      int run_row = -1;
      double run_coef = 0.0;
      auto flush = [&]() {
        if (run_row < 0) return;
        const double* r = d.x_gap + static_cast<size_t>(run_row) * p;
        for (int l = 0; l < p; ++l) score_local[static_cast<size_t>(thresholds + l)] += run_coef * r[l];
        if (hess) {
          for (int l = 0; l < p; ++l) {
            const double r_l = r[l];
            if (r_l == 0.0) continue;
            double* col = cross.data() + static_cast<size_t>(q) * (thresholds + l);
            for (int b = 0; b < q; ++b) col[b] += run_vec[static_cast<size_t>(b)] * r_l;
          }
          std::fill(run_vec.begin(), run_vec.end(), 0.0);
        }
        run_row = -1;
        run_coef = 0.0;
      };
      for (int t = 1; t <= steps; ++t) {
        const int u = first + t - 1;
        const int out_lo = d.lo[u];
        const int out_hi = d.hi[u];
        const double* b_t = bwd.data() + static_cast<size_t>(t) * states;
        const double inv_scale = 1.0 / scale[static_cast<size_t>(t)];
        for (int k = 1; k <= thresholds; ++k) {
          const double b_k = (k >= out_lo && k <= out_hi) ? b_t[k - 1] : 0.0;
          const double b_k1 = (k + 1 >= out_lo && k + 1 <= out_hi) ? b_t[k] : 0.0;
          diff[static_cast<size_t>(k - 1)] = b_k1 - b_k;
        }
        const bool propagate = hess && t < steps;
        const int kb = std::max(1, out_lo - 1) - 1;
        const int ke = std::min(thresholds, out_hi);
        if (propagate) {
          std::fill(da_out.begin() + static_cast<size_t>(out_lo - 1) * q,
                    da_out.begin() + static_cast<size_t>(out_hi) * q, 0.0);
        }
        int in_lo, in_hi;
        in_range(t, in_lo, in_hi);
        const double* a_prev = fwd.data() + static_cast<size_t>(t - 1) * states;
        for (int j = in_lo; j <= in_hi; ++j) {
          if (t == 1 && sw != nullptr && !(sw[j - 1] > 0.0)) continue;
          const double a_j = t == 1 ? (sw != nullptr ? sw[j - 1] : 1.0) : a_prev[j - 1];
          const double* da_j = (hess && t > 1)
              ? da_in.data() + static_cast<size_t>(j - 1) * q
              : nullptr;
          if (t > 1 && d.absorbing[j - 1]) {
            if (propagate && j >= out_lo && j <= out_hi) {
              double* da_y = da_out.data() + static_cast<size_t>(j - 1) * q;
              for (int b = 0; b < q; ++b) da_y[b] += da_j[b] * inv_scale;
            }
            continue;
          }
          const size_t at = pair(t, j);
          const int row = row_tab[at];
          const double* s_row = s_tab.data() + at * thresholds;
          const double coef = a_j * inv_scale;
          double m_sum = 0.0;
          for (int k = kb; k < ke; ++k) {
            v[static_cast<size_t>(k)] = s_row[k] * diff[static_cast<size_t>(k)];
            m_sum += v[static_cast<size_t>(k)];
            score_local[static_cast<size_t>(k)] += coef * v[static_cast<size_t>(k)];
          }
          if (row != run_row) {
            flush();
            run_row = row;
          }
          const double slope_coef = coef * m_sum;
          run_coef += slope_coef;
          if (has_prev) prev_coef[static_cast<size_t>(j - 1)] += slope_coef;
          if (!hess) continue;
          const double* u_row = u_tab.data() + at * thresholds;
          const int loc_r = row - r_min;
          double* curv = gap_curv.data() + static_cast<size_t>(loc_r) * thresholds;
          const double curv_coef = weight * coef;
          double curv_total = 0.0;
          for (int k = kb; k < ke; ++k) {
            const double value = curv_coef * u_row[k] * diff[static_cast<size_t>(k)];
            curv[k] += value;
            if (has_prev) {
              prev_curv[static_cast<size_t>(j - 1) * thresholds + k] += value;
              curv_total += value;
            }
          }
          if (has_prev) row_prev[static_cast<size_t>(loc_r) * states + (j - 1)] += curv_total;
          if (t > 1) {
            for (int k = kb; k < ke; ++k) {
              const double scaled = weight * v[static_cast<size_t>(k)] * inv_scale;
              if (scaled == 0.0) continue;
              double* col = cross.data() + static_cast<size_t>(q) * k;
              for (int b = 0; b < q; ++b) col[b] += da_j[b] * scaled;
            }
            const double scaled = weight * m_sum * inv_scale;
            if (scaled != 0.0) {
              for (int b = 0; b < q; ++b) run_vec[static_cast<size_t>(b)] += da_j[b] * scaled;
              if (has_prev) {
                double* pv = prev_vec.data() + static_cast<size_t>(j - 1) * q;
                for (int b = 0; b < q; ++b) pv[b] += da_j[b] * scaled;
              }
            }
          }
          if (!propagate) continue;
          const double* x = d.x_gap + static_cast<size_t>(row) * p;
          if (has_prev) {
            const double* xp = x_prev + static_cast<size_t>(j - 1) * p;
            for (int l = 0; l < p; ++l) x_full[static_cast<size_t>(l)] = x[l] + xp[l];
            x = x_full.data();
          }
          const double* prob = prob_tab.data() + at * states;
          for (int y = out_lo; y <= out_hi; ++y) {
            double* da_y = da_out.data() + static_cast<size_t>(y - 1) * q;
            if (da_j != nullptr) {
              const double weight_prob = prob[y - 1] * inv_scale;
              for (int b = 0; b < q; ++b) da_y[b] += da_j[b] * weight_prob;
            }
            const double s_lo = y - 1 >= 1 ? s_row[y - 2] : 0.0;
            const double s_hi = y <= thresholds ? s_row[y - 1] : 0.0;
            if (y - 1 >= 1) da_y[y - 2] += coef * s_lo;
            if (y <= thresholds) da_y[y - 1] -= coef * s_hi;
            const double slope = coef * (s_lo - s_hi);
            for (int l = 0; l < p; ++l) da_y[thresholds + l] += slope * x[l];
          }
        }
        flush();
        if (propagate) std::swap(da_in, da_out);
      }
      if (has_prev) {
        for (int j = 0; j < states; ++j) {
          const double c = prev_coef[static_cast<size_t>(j)];
          if (c == 0.0) continue;
          const double* xp = x_prev + static_cast<size_t>(j) * p;
          for (int l = 0; l < p; ++l) score_local[static_cast<size_t>(thresholds + l)] += c * xp[l];
        }
      }
      if (out.stretch_scores != nullptr) {
        for (int b = 0; b < q; ++b) {
          out.stretch_scores[s + static_cast<size_t>(m) * b] = score_local[static_cast<size_t>(b)];
        }
      }
      if (tot_loc != nullptr && weight != 0.0) {
        for (int b = 0; b < q; ++b) tot_loc[b] += weight * score_local[static_cast<size_t>(b)];
      }
      if (cl_loc != nullptr && weight != 0.0) {
        double shift_score = 0.0;
        for (int k = 0; k < thresholds; ++k) shift_score += score_local[static_cast<size_t>(k)];
        cl_loc[cluster] += weight * shift_score;
      }
      if (!hess) continue;
      for (int b2 = 0; b2 < q; ++b2) {
        const double score_b2 = weight * score_local[static_cast<size_t>(b2)];
        for (int b1 = 0; b1 <= b2; ++b1) {
          const double value = score_local[static_cast<size_t>(b1)] * score_b2;
          hess_loc[b1 + static_cast<size_t>(q) * b2] -= value;
          if (b1 != b2) hess_loc[b2 + static_cast<size_t>(q) * b1] -= value;
        }
      }
    }

    ll_ch[static_cast<size_t>(ch)] = ll_loc;
    imp_ch[static_cast<size_t>(ch)] = imp_loc ? 1 : 0;

    if (!hess_wanted || !any_weighted) return;

    if (has_prev) {
      for (int j = 0; j < states; ++j) {
        const double* pv = prev_vec.data() + static_cast<size_t>(j) * q;
        const double* xp = x_prev + static_cast<size_t>(j) * p;
        for (int l = 0; l < p; ++l) {
          if (xp[l] == 0.0) continue;
          double* col = cross.data() + static_cast<size_t>(q) * (thresholds + l);
          for (int b = 0; b < q; ++b) col[b] += pv[b] * xp[l];
        }
      }
    }
    for (int b2 = 0; b2 < q; ++b2) {
      for (int b1 = 0; b1 < q; ++b1) {
        hess_loc[b1 + static_cast<size_t>(q) * b2] +=
            cross[b1 + static_cast<size_t>(q) * b2] +
            cross[b2 + static_cast<size_t>(q) * b1];
      }
    }

    std::vector<double> xx(static_cast<size_t>(p) * p, 0.0);
    std::vector<double> ax(static_cast<size_t>(thresholds) * p, 0.0);
    std::vector<double> mixed(has_prev ? static_cast<size_t>(p) : 0);
    for (int loc_r = 0; loc_r < r_span; ++loc_r) {
      const int r = r_min + loc_r;
      const double* curv = gap_curv.data() + static_cast<size_t>(loc_r) * thresholds;
      const double* x = d.x_gap + static_cast<size_t>(r) * p;
      double total = 0.0;
      for (int k = 0; k < thresholds; ++k) {
        const double w_rk = curv[k];
        if (w_rk == 0.0) continue;
        total += w_rk;
        hess_loc[k + static_cast<size_t>(q) * k] += w_rk;
        double* ax_k = ax.data() + static_cast<size_t>(k) * p;
        for (int l = 0; l < p; ++l) ax_k[l] += w_rk * x[l];
      }
      if (total != 0.0) {
        for (int l2 = 0; l2 < p; ++l2) {
          const double scaled = total * x[l2];
          for (int l1 = 0; l1 <= l2; ++l1) {
            xx[l1 + static_cast<size_t>(p) * l2] += scaled * x[l1];
          }
        }
      }
      if (!has_prev) continue;
      std::fill(mixed.begin(), mixed.end(), 0.0);
      bool any = false;
      for (int j = 0; j < states; ++j) {
        const double w_rj = row_prev[static_cast<size_t>(loc_r) * states + j];
        if (w_rj == 0.0) continue;
        any = true;
        const double* xp = x_prev + static_cast<size_t>(j) * p;
        for (int l = 0; l < p; ++l) mixed[static_cast<size_t>(l)] += w_rj * xp[l];
      }
      if (!any) continue;
      for (int l2 = 0; l2 < p; ++l2) {
        for (int l1 = 0; l1 <= l2; ++l1) {
          xx[l1 + static_cast<size_t>(p) * l2] +=
              x[l1] * mixed[static_cast<size_t>(l2)] +
              mixed[static_cast<size_t>(l1)] * x[l2];
        }
      }
    }
    if (has_prev) {
      for (int j = 0; j < states; ++j) {
        const double* curv = prev_curv.data() + static_cast<size_t>(j) * thresholds;
        const double* xp = x_prev + static_cast<size_t>(j) * p;
        double total = 0.0;
        for (int k = 0; k < thresholds; ++k) {
          const double w_jk = curv[k];
          if (w_jk == 0.0) continue;
          total += w_jk;
          double* ax_k = ax.data() + static_cast<size_t>(k) * p;
          for (int l = 0; l < p; ++l) ax_k[l] += w_jk * xp[l];
        }
        if (total == 0.0) continue;
        for (int l2 = 0; l2 < p; ++l2) {
          const double scaled = total * xp[l2];
          for (int l1 = 0; l1 <= l2; ++l1) {
            xx[l1 + static_cast<size_t>(p) * l2] += scaled * xp[l1];
          }
        }
      }
    }
    for (int k = 0; k < thresholds; ++k) {
      for (int l = 0; l < p; ++l) {
        const double value = ax[static_cast<size_t>(k) * p + l];
        hess_loc[k + static_cast<size_t>(q) * (thresholds + l)] += value;
        hess_loc[(thresholds + l) + static_cast<size_t>(q) * k] += value;
      }
    }
    for (int l2 = 0; l2 < p; ++l2) {
      for (int l1 = 0; l1 <= l2; ++l1) {
        const double value = xx[l1 + static_cast<size_t>(p) * l2];
        hess_loc[(thresholds + l1) + static_cast<size_t>(q) * (thresholds + l2)] += value;
        if (l1 != l2) {
          hess_loc[(thresholds + l2) + static_cast<size_t>(q) * (thresholds + l1)] += value;
        }
      }
    }
  };

  if (eff_threads > 1 && n_chunks > 1) {
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(eff_threads)
    for (int ch = 0; ch < n_chunks; ++ch) {
      run_chunk(ch);
    }
#else
    for (int ch = 0; ch < n_chunks; ++ch) run_chunk(ch);
#endif
  } else {
    for (int ch = 0; ch < n_chunks; ++ch) run_chunk(ch);
  }

  // Deterministic sequential reduction over ch = 0..n_chunks-1.
  bool any_imp = false;
  for (int ch = 0; ch < n_chunks; ++ch) {
    loglik += ll_ch[static_cast<size_t>(ch)];
    if (imp_ch[static_cast<size_t>(ch)]) any_imp = true;
    if (want_total) {
      const auto& tc = total_ch[static_cast<size_t>(ch)];
      for (int b = 0; b < q; ++b) out.total_score[b] += tc[static_cast<size_t>(b)];
    }
    if (want_cluster) {
      const auto& cc = cluster_ch[static_cast<size_t>(ch)];
      for (int c = 0; c < d.n_clusters; ++c) out.cluster_scores[c] += cc[static_cast<size_t>(c)];
    }
    if (hess_wanted) {
      const auto& hc = hess_ch[static_cast<size_t>(ch)];
      const size_t n_el = static_cast<size_t>(q) * q;
      for (size_t idx = 0; idx < n_el; ++idx) out.hessian[idx] += hc[idx];
    }
  }

  if (any_imp) {
    impossible = true;
    if (want_total) std::fill(out.total_score, out.total_score + q, nan);
    if (want_cluster) {
      for (int ch = 0; ch < n_chunks; ++ch) {
        const auto& cn = cluster_nan_ch[static_cast<size_t>(ch)];
        for (int c = 0; c < d.n_clusters; ++c) {
          if (cn[static_cast<size_t>(c)]) out.cluster_scores[c] = nan;
        }
      }
    }
    if (hess_wanted) {
      std::fill(out.hessian, out.hessian + static_cast<size_t>(q) * q, nan);
    }
  }
}

}  // namespace detail

// Check every index once, so that evaluate() can trust them. Throws
// std::invalid_argument naming the offending argument.
inline void validate(const Problem& d, const bool need_groups) {
  const int states = d.thresholds + 1;
  if (d.thresholds < 1) throw std::invalid_argument("alpha must have length >= 1.");
  if (d.p < 0 || d.n_obs < 0 || d.n_gap < 0 || d.m < 0 || d.n_steps_total < 0) {
    throw std::invalid_argument("Sizes must be non-negative.");
  }
  if (d.n_groups < 0) throw std::invalid_argument("n_groups must be non-negative.");
  if (d.cluster_shift != nullptr) {
    if (d.n_clusters < 1) throw std::invalid_argument("cluster_shift needs at least one cluster.");
    for (int i = 0; i < d.n_obs; ++i) {
      if (d.obs_cluster[i] < 1 || d.obs_cluster[i] > d.n_clusters) {
        throw std::invalid_argument("obs_cluster must lie in 1..length(cluster_shift).");
      }
    }
    for (int s = 0; s < d.m; ++s) {
      if (d.stretch_cluster[s] < 1 || d.stretch_cluster[s] > d.n_clusters) {
        throw std::invalid_argument("stretch_cluster must lie in 1..length(cluster_shift).");
      }
    }
  }
  for (int i = 0; i < d.n_obs; ++i) {
    if (d.y_obs[i] < 1 || d.y_obs[i] > states) {
      throw std::invalid_argument("y_obs must lie in 1..K.");
    }
    if (need_groups && (d.group_obs[i] < 1 || d.group_obs[i] > d.n_groups)) {
      throw std::invalid_argument("group_obs must lie in 1..n_groups.");
    }
  }
  for (int u = 0; u < d.n_steps_total; ++u) {
    if (d.lo[u] < 1 || d.hi[u] < d.lo[u] || d.hi[u] > states) {
      throw std::invalid_argument("step_lo and step_hi must satisfy 1 <= lo <= hi <= K.");
    }
  }
  if (d.n_start_weights < 0) {
    throw std::invalid_argument("n_start_weights must be non-negative.");
  }
  if (d.n_start_weights > 0) {
    if (d.start_weights == nullptr || (d.m > 0 && d.start_weight_index == nullptr)) {
      throw std::invalid_argument("start_weights and start_weight_index must be supplied.");
    }
    for (int r = 0; r < d.n_start_weights; ++r) {
      const double* sw = d.start_weights + static_cast<size_t>(r) * states;
      double total = 0.0;
      for (int j = 0; j < states; ++j) {
        if (!std::isfinite(sw[j]) || sw[j] < 0.0) {
          throw std::invalid_argument("start_weights must be finite and non-negative.");
        }
        if (sw[j] > 0.0 && d.absorbing[j]) {
          throw std::invalid_argument("start_weights cannot put positive weight on an absorbing state.");
        }
        total += sw[j];
      }
      if (!(total > 0.0)) {
        throw std::invalid_argument("Each row of start_weights must have a positive sum.");
      }
    }
  }
  for (int s = 0; s < d.m; ++s) {
    const int sw_idx = d.n_start_weights > 0 ? d.start_weight_index[s] : 0;
    if (d.n_start_weights > 0 && (sw_idx < 0 || sw_idx > d.n_start_weights)) {
      throw std::invalid_argument("stretch_start_weight must lie in 0..nrow(start_weights).");
    }
    if (d.n_steps[s] < 1 || d.first_step[s] < 1 ||
        d.first_step[s] > d.n_steps_total - d.n_steps[s] + 1) {
      throw std::invalid_argument("stretch_first_step and stretch_n_steps point outside the step arrays.");
    }
    if (sw_idx == 0) {
      if (d.first_row[s] < 1 || d.first_row[s] > d.n_gap) {
        throw std::invalid_argument("stretch_first_row must lie in 1..nrow(x_gap).");
      }
      if (d.x_prev != nullptr && (d.first_prev[s] < 1 || d.first_prev[s] > states)) {
        throw std::invalid_argument("stretch_first_prev must lie in 1..K.");
      }
    } else {
      const int u0 = d.first_step[s] - 1;
      const double* sw = d.start_weights + static_cast<size_t>(sw_idx - 1) * states;
      for (int j = 1; j <= states; ++j) {
        if (!(sw[j - 1] > 0.0)) continue;
        const int row = d.step_rows[static_cast<size_t>(u0) * states + (j - 1)];
        if (row < 1 || row > d.n_gap) {
          throw std::invalid_argument("step_rows needs a row in 1..nrow(x_gap) for every starting state with positive weight.");
        }
      }
    }
    for (int t = 1; t < d.n_steps[s]; ++t) {
      const int u = d.first_step[s] - 1 + t;
      for (int j = d.lo[u - 1]; j <= d.hi[u - 1]; ++j) {
        if (d.absorbing[j - 1]) continue;
        const int row = d.step_rows[static_cast<size_t>(u) * states + (j - 1)];
        if (row < 1 || row > d.n_gap) {
          throw std::invalid_argument("step_rows needs a row in 1..nrow(x_gap) for every non-absorbing previous state in range.");
        }
      }
    }
  }
}

// The log-likelihood and, by out.order, its derivatives at
// theta = c(alpha, beta). Every requested output is overwritten.
inline void evaluate(const Problem& d, const double* alpha, const double* beta,
                     Output& out, const int n_threads = 1) {
  if (out.order < 0 || out.order > 2) {
    throw std::invalid_argument("order must be 0, 1 or 2.");
  }
  const int q = d.thresholds + d.p;
  if (out.order < 1 || d.cluster_shift == nullptr) out.cluster_scores = nullptr;
  if (out.order < 1) {
    out.total_score = out.group_scores = out.stretch_scores = nullptr;
  }
  if (out.order < 2) out.hessian = nullptr;
  if (out.total_score != nullptr) std::fill(out.total_score, out.total_score + q, 0.0);
  if (out.cluster_scores != nullptr) {
    std::fill(out.cluster_scores, out.cluster_scores + d.n_clusters, 0.0);
  }
  if (out.group_scores != nullptr) {
    std::fill(out.group_scores, out.group_scores + static_cast<size_t>(d.n_groups) * q, 0.0);
  }
  if (out.stretch_scores != nullptr) {
    std::fill(out.stretch_scores, out.stretch_scores + static_cast<size_t>(d.m) * q, 0.0);
  }
  if (out.hessian != nullptr) {
    std::fill(out.hessian, out.hessian + static_cast<size_t>(q) * q, 0.0);
  } else if (out.order >= 2) {
    throw std::invalid_argument("order 2 needs a Hessian to write to.");
  }
  double loglik = 0.0;
  bool impossible = false;
  if (d.n_obs > 0) detail::evaluate_observed(d, alpha, beta, out, loglik, impossible, n_threads);
  if (d.m > 0) detail::evaluate_stretches(d, alpha, beta, out, loglik, impossible, n_threads);
  out.loglik = impossible ? -std::numeric_limits<double>::infinity() : loglik;
}

}  // namespace paths
}  // namespace mostr

#endif  // MOSTR_PATH_LIKELIHOOD_HPP
