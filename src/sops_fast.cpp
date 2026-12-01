#include <cpp11.hpp>
#include <R_ext/Arith.h>
#include <R_ext/Utils.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <unordered_map>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace cpp11;

namespace {

constexpr double kCrossedToleranceFast = 1e-10;
// Upper bound on |a| and |b| for the algebraic identity
// plogis(a + b) = 1 / (1 + exp(-a) * exp(-b)).
// exp(+/-300) ~= 1.94e130 / 5.15e-131, so their product stays strictly within
// IEEE-754 normal doubles with zero overflow, underflow-to-zero, or NaN.
constexpr double kExpSplitLimitFast = 300.0;

R_xlen_t checked_prod(std::initializer_list<int> dims) {
  R_xlen_t result = 1;
  for (const int d : dims) {
    if (d < 0) {
      cpp11::stop("Native SOP dimensions must be non-negative.");
    }
    if (d != 0 && result > R_XLEN_T_MAX / static_cast<R_xlen_t>(d)) {
      cpp11::stop("Native SOP dimensions exceed R's vector-size limit.");
    }
    result *= static_cast<R_xlen_t>(d);
  }
  return result;
}

inline double stable_logistic_fast(const double value) {
  if (ISNAN(value)) {
    return NA_REAL;
  }
  if (value >= 0.0) {
    return 1.0 / (1.0 + std::exp(-value));
  }
  const double e = std::exp(value);
  return e / (1.0 + e);
}

inline double cumulative_to_categories_fast(
    const double* cumulative,
    double* probabilities,
    const int states,
    double& total) {
  const int thresholds = states - 1;
  probabilities[0] = 1.0 - cumulative[0];
  for (int state = 1; state < thresholds; ++state) {
    probabilities[state] = cumulative[state - 1] - cumulative[state];
  }
  probabilities[states - 1] = cumulative[thresholds - 1];
  double minimum = probabilities[0];
  total = 0.0;
  for (int state = 0; state < states; ++state) {
    const double p = probabilities[state];
    if (p < minimum) {
      minimum = p;
    }
    const double clipped = (p > 0.0) ? p : 0.0;
    probabilities[state] = clipped;
    total += clipped;
  }
  return minimum;
}

inline double ordinal_pairwise_benefit_fast(
    const double* ref,
    const double* comp,
    const int states) {
  double total = 0.0;
  for (int s = 0; s < states; ++s) {
    total += comp[s];
  }
  double lower = 0.0;
  double benefit = 0.0;
  for (int s = 0; s < states; ++s) {
    const double upper = total - lower - comp[s];
    benefit += ref[s] * (lower - upper);
    lower += comp[s];
  }
  return benefit;
}

// Exact Hmisc::rcspline.eval(..., norm = 2, type = "ordinary") nonlinear basis
// columns j = 0 .. nk - 3.
inline void eval_rcspline_nl(
    const double x,
    const double* knots,
    const int nk,
    const double inv_kd,
    const double inv_gap,
    double* out_nl) {
  const double knk = knots[nk - 1];
  const double knk1 = knots[nk - 2];
  const double d_nk = (x > knk) ? ((x - knk) * inv_kd) : 0.0;
  const double t_nk = d_nk * d_nk * d_nk;
  const double d_nk1 = (x > knk1) ? ((x - knk1) * inv_kd) : 0.0;
  const double t_nk1 = d_nk1 * d_nk1 * d_nk1;
  const int n_nl = nk - 2;
  for (int j = 0; j < n_nl; ++j) {
    const double kj = knots[j];
    const double dj = (x > kj) ? ((x - kj) * inv_kd) : 0.0;
    const double tj = dj * dj * dj;
    out_nl[j] = tj + ((knk1 - kj) * t_nk - (knk - kj) * t_nk1) * inv_gap;
  }
}

// Exact base R `splines::ns(x, df, intercept = FALSE)` basis context.
// Precomputes the 2 LINPACK `dqrdc2` Householder reflectors of the boundary
// 2nd-derivative constraint matrix and projected boundary values/slopes once
// per draw so per-profile evaluation takes ~37 flops and zero heap allocs.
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

    for (int j = 0; j < 4; ++j) aknots[j] = b0;
    for (int j = 1; j < df; ++j) aknots[3 + j] = knots[j];
    for (int j = 0; j < 4; ++j) aknots[df + 3 + j] = b1;

    const double h0 = aknots[4] - b0;
    const double h1 = aknots[5] - b0;
    const double g0 = b1 - aknots[df + 2];
    const double g1 = b1 - aknots[df + 1];
    if (!(h0 > 0.0) || !(h1 > 0.0) || !(g0 > 0.0) || !(g1 > 0.0)) return false;

    const double c0_0 = -6.0 / (h0 * h0) - 6.0 / (h0 * h1);
    const double c0_1 = 6.0 / (h0 * h1);

    double c1[kMaxMc];
    for (int k = 0; k < Mc; ++k) c1[k] = 0.0;
    c1[df - 1] = 6.0 / (g0 * g1);
    c1[df] = -6.0 / (g0 * g1) - 6.0 / (g0 * g0);
    c1[df + 1] = 6.0 / (g0 * g0);
    const double orig_nrm1 = std::sqrt(
        c1[df - 1] * c1[df - 1] + c1[df] * c1[df] + c1[df + 1] * c1[df + 1]);

    double nrm0 = std::hypot(c0_0, c0_1);
    if (!(nrm0 > 0.0) || !std::isfinite(nrm0)) return false;
    if (c0_0 < 0.0) nrm0 = -nrm0;
    u0_0 = (c0_0 / nrm0) + 1.0;
    u0_1 = c0_1 / nrm0;
    inv_u0 = 1.0 / u0_0;

    const double t0 = -(u0_0 * c1[0] + u0_1 * c1[1]) * inv_u0;
    c1[0] += t0 * u0_0;
    c1[1] += t0 * u0_1;

    double ss1 = 0.0;
    for (int k = 1; k < Mc; ++k) ss1 += c1[k] * c1[k];
    double nrm1 = std::sqrt(ss1);
    if (!(nrm1 > 1e-7 * orig_nrm1) || !std::isfinite(nrm1)) return false;
    if (c1[1] < 0.0) nrm1 = -nrm1;
    u1[0] = 0.0;
    for (int k = 1; k < Mc; ++k) u1[k] = c1[k] / nrm1;
    u1[1] += 1.0;
    inv_u1 = 1.0 / u1[1];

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
    if (ISNAN(x)) {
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

    const int curs = 4 + s;
    const double ldel0 = x - aknots[curs - 1];
    const double ldel1 = x - aknots[curs - 2];
    const double ldel2 = x - aknots[curs - 3];
    const double rdel0 = aknots[curs] - x;
    const double rdel1 = aknots[curs + 1] - x;
    const double rdel2 = aknots[curs + 2] - x;

    double b0_v = 1.0, b1_v = 0.0, b2_v = 0.0, b3_v = 0.0;
    {
      const double term = b0_v / (rdel0 + ldel0);
      b0_v = rdel0 * term;
      b1_v = ldel0 * term;
    }
    {
      double saved = 0.0;
      double term = b0_v / (rdel0 + ldel1);
      b0_v = saved + rdel0 * term;
      saved = ldel1 * term;
      term = b1_v / (rdel1 + ldel0);
      b1_v = saved + rdel1 * term;
      b2_v = ldel0 * term;
    }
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

    const double t0 = -(u0_0 * v[0] + u0_1 * v[1]) * inv_u0;
    v[1] += t0 * u0_1;

    const int k_start = (df >= 3) ? (df - 1) : 2;
    double dot1 = u1[1] * v[1];
    for (int k = k_start; k < Mc; ++k) dot1 += u1[k] * v[k];
    const double t1 = -dot1 * inv_u1;
    for (int k = k_start; k < Mc; ++k) v[k] += t1 * u1[k];

    for (int j = 0; j < df; ++j) out[j] = v[j + 2];
  }
};

int resolve_sop_threads(
    const int n_threads,
    const int D,
    const R_xlen_t work,
    const R_xlen_t min_work = 40000) {
#ifdef _OPENMP
  // Strict single-threaded execution whenever n_threads <= 1 so parallel
  // `future` simulations never spawn hidden OpenMP threads or oversubscribe.
  if (n_threads <= 1 || D <= 1) {
    return 1;
  }
  const int max_t = omp_get_max_threads();
  const int target = std::min(n_threads, max_t);
  if (target <= 1 || work < min_work) {
    return 1;
  }
  return std::min(target, D);
#else
  (void)n_threads;
  (void)D;
  (void)work;
  (void)min_work;
  return 1;
#endif
}

struct RcsStatSpec {
  int basis_type = 0;             // 0 = rms::rcs, 1 = splines::ns
  const double* x = nullptr;
  const double* knots = nullptr;  // [nk x D] column-major
  int nk = 0;
  std::vector<int> po_init_idx;    // 0-based index in po_cols
  std::vector<int> po_stat_idx;    // 0-based index in stat_po (-1 if none)
  std::vector<int> basis_j;        // 0-based 0..n_basis-1
  std::vector<int> mult_stat_idx;  // -1 if direct, else 0-based in stat_po
};

struct RcsTimeSpec {
  int basis_type = 0;                 // 0 = rms::rcs, 1 = splines::ns
  const double* times_val = nullptr;  // [T] raw numeric visit values
  const double* knots = nullptr;      // [nk x D] column-major
  int nk = 0;
  std::vector<int> po_init_idx;    // 0-based index in po_cols (-1 if none)
  std::vector<int> po_pat_idx;     // 0-based index in pat_po (-1 if none)
  std::vector<int> time_col_idx;   // 0-based index in X_time (-1 if none)
  std::vector<int> basis_j;        // 0-based 0..n_basis-1
  std::vector<int> mult_stat_idx;  // -1 if direct, else 0-based in stat_po (for t=0 init)
};

// Bit-exact row key for profile deduplication.
struct DedupColRef {
  int kind = 0;  // 0 = int/lgl/factor, 1 = double, 2 = char
  const int* iptr = nullptr;
  const double* dptr = nullptr;
  SEXP sexp = R_NilValue;
};

inline uint64_t canonical_double_bits(const double v) {
  if (v == 0.0) {
    return 0ULL;  // Normalize -0.0 to +0.0
  }
  if (ISNAN(v)) {
    return R_IsNA(v) ? 0x7ff80000000007a2ULL : 0x7ff8000000000001ULL;
  }
  uint64_t bits = 0;
  std::memcpy(&bits, &v, sizeof(double));
  return bits;
}

inline uint64_t splitmix64(uint64_t x) {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

}  // namespace

// Exact IEEE-754 bit-level deduplication of prediction profiles across atomic
// / factor / character columns. O(N) hash table; preserves first-occurrence
// order and returns 1-based first_idx [U], map [N], and counts [U].
[[cpp11::register]] list cpp_dedup_profiles(list cols) {
  const int n_cols = static_cast<int>(cols.size());
  if (n_cols == 0) {
    cpp11::stop("Profile deduplication requires at least one column.");
  }

  std::vector<DedupColRef> refs(static_cast<size_t>(n_cols));
  R_xlen_t n_rows = -1;
  for (int c = 0; c < n_cols; ++c) {
    SEXP col = cols[c];
    const R_xlen_t len = Rf_xlength(col);
    if (n_rows < 0) {
      n_rows = len;
    } else if (len != n_rows) {
      cpp11::stop("Profile deduplication columns must have identical lengths.");
    }
    const int type = TYPEOF(col);
    if (type == INTSXP || type == LGLSXP) {
      refs[static_cast<size_t>(c)].kind = 0;
      refs[static_cast<size_t>(c)].iptr = INTEGER(col);
    } else if (type == REALSXP) {
      refs[static_cast<size_t>(c)].kind = 1;
      refs[static_cast<size_t>(c)].dptr = REAL(col);
    } else if (type == STRSXP) {
      refs[static_cast<size_t>(c)].kind = 2;
      refs[static_cast<size_t>(c)].sexp = col;
    } else {
      cpp11::stop("Unsupported column type in profile deduplication.");
    }
  }

  if (n_rows > std::numeric_limits<int>::max()) {
    cpp11::stop("Too many rows for integer profile deduplication.");
  }
  const int N = static_cast<int>(n_rows);

  auto row_hash = [&](const int row) -> size_t {
    uint64_t h = 0x123456789abcdef0ULL;
    for (int c = 0; c < n_cols; ++c) {
      const DedupColRef& ref = refs[static_cast<size_t>(c)];
      uint64_t v = 0;
      if (ref.kind == 0) {
        v = static_cast<uint64_t>(static_cast<uint32_t>(ref.iptr[row]));
      } else if (ref.kind == 1) {
        v = canonical_double_bits(ref.dptr[row]);
      } else {
        v = reinterpret_cast<uintptr_t>(STRING_ELT(ref.sexp, row));
      }
      h = splitmix64(h ^ splitmix64(v + static_cast<uint64_t>(c) * 0x9e3779b9ULL));
    }
    return static_cast<size_t>(h);
  };

  auto rows_equal = [&](const int a, const int b) -> bool {
    for (int c = 0; c < n_cols; ++c) {
      const DedupColRef& ref = refs[static_cast<size_t>(c)];
      if (ref.kind == 0) {
        if (ref.iptr[a] != ref.iptr[b]) return false;
      } else if (ref.kind == 1) {
        if (canonical_double_bits(ref.dptr[a]) != canonical_double_bits(ref.dptr[b])) {
          return false;
        }
      } else {
        if (STRING_ELT(ref.sexp, a) != STRING_ELT(ref.sexp, b)) return false;
      }
    }
    return true;
  };

  // Open-addressing hash table storing 0-based unique profile id u (with
  // first_row[u] as representative row index in 0..N-1).
  size_t cap = 16;
  while (cap < static_cast<size_t>(N) * 2) {
    cap <<= 1;
  }
  std::vector<int> table(cap, -1);
  const size_t mask = cap - 1;

  std::vector<int> first_row;
  std::vector<int> counts_vec;
  first_row.reserve(static_cast<size_t>(std::min(N, 4096)));
  counts_vec.reserve(static_cast<size_t>(std::min(N, 4096)));

  writable::integers map_out(N);
  int* map_ptr = (N > 0) ? INTEGER(static_cast<SEXP>(map_out)) : nullptr;

  for (int i = 0; i < N; ++i) {
    size_t slot = row_hash(i) & mask;
    while (true) {
      const int u = table[slot];
      if (u < 0) {
        const int new_u = static_cast<int>(first_row.size());
        table[slot] = new_u;
        first_row.push_back(i);
        counts_vec.push_back(1);
        map_ptr[i] = new_u + 1;
        break;
      }
      if (rows_equal(first_row[static_cast<size_t>(u)], i)) {
        ++counts_vec[static_cast<size_t>(u)];
        map_ptr[i] = u + 1;
        break;
      }
      slot = (slot + 1) & mask;
    }
  }

  const int U = static_cast<int>(first_row.size());
  writable::integers first_out(U);
  writable::integers counts_out(U);
  int* first_ptr = (U > 0) ? INTEGER(static_cast<SEXP>(first_out)) : nullptr;
  int* cnt_ptr = (U > 0) ? INTEGER(static_cast<SEXP>(counts_out)) : nullptr;
  for (int u = 0; u < U; ++u) {
    first_ptr[u] = first_row[static_cast<size_t>(u)] + 1;
    cnt_ptr[u] = counts_vec[static_cast<size_t>(u)];
  }

  return writable::list({
    "first_idx"_nm = first_out,
    "map"_nm = map_out,
    "counts"_nm = counts_out
  });
}

// Fast column-major [D, n_cells] draw summarizer matching
// draw_summary_function() in R/sops-draws.R:
// - O(D) std::nth_element for exact R type = 7 quantiles.
// - Two-pass sample SD (NA_REAL if any Inf/-Inf or fewer than 2 non-NA draws).
// - Keeps Inf/-Inf in percentile bounds while dropping NA_REAL and NaN.
// - Counts NaN (excluding NA_REAL) per column for warn_undefined_draws().
[[cpp11::register]] list cpp_summarize_draw_matrix(
    doubles_matrix<> draw_values,
    double alpha,
    bool is_perc,
    double critical,
    doubles point_estimates,
    int n_threads) {
  const int n_draws = draw_values.nrow();
  const int n_cells = draw_values.ncol();
  if (n_draws < 0 || n_cells < 0) {
    cpp11::stop("Draw summary matrix dimensions must be non-negative.");
  }
  if (!is_perc && point_estimates.size() != n_cells) {
    cpp11::stop("Point estimates length does not match draw matrix columns.");
  }

  writable::doubles conf_low(n_cells);
  writable::doubles conf_high(n_cells);
  writable::doubles std_error(n_cells);
  writable::integers n_nan(n_cells);

  const double* data_ptr = (n_draws > 0 && n_cells > 0)
    ? REAL(static_cast<SEXP>(draw_values))
    : nullptr;
  const double* pt_ptr = (!is_perc && n_cells > 0)
    ? REAL(static_cast<SEXP>(point_estimates))
    : nullptr;
  double* lo_out = (n_cells > 0) ? REAL(static_cast<SEXP>(conf_low)) : nullptr;
  double* hi_out = (n_cells > 0) ? REAL(static_cast<SEXP>(conf_high)) : nullptr;
  double* se_out = (n_cells > 0) ? REAL(static_cast<SEXP>(std_error)) : nullptr;
  int* nan_out = (n_cells > 0) ? INTEGER(static_cast<SEXP>(n_nan)) : nullptr;

  const double p_lo = alpha * 0.5;
  const double p_hi = 1.0 - p_lo;
  const int threads = resolve_sop_threads(
    n_threads, n_cells, static_cast<R_xlen_t>(n_draws) * n_cells
  );
  (void)threads;

#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (threads > 1 && n_cells >= 64)
#endif
  {
    std::vector<double> buf(static_cast<size_t>(std::max(1, n_draws)));
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int j = 0; j < n_cells; ++j) {
      const double* col = data_ptr + static_cast<R_xlen_t>(j) * n_draws;
      int m = 0;
      int nan_cnt = 0;
      bool has_inf = false;
      double sum = 0.0;
      for (int d = 0; d < n_draws; ++d) {
        const double v = col[d];
        if (ISNAN(v)) {
          if (!R_IsNA(v)) {
            ++nan_cnt;
          }
          continue;
        }
        if (!std::isfinite(v)) {
          has_inf = true;
        } else {
          sum += v;
        }
        buf[static_cast<size_t>(m++)] = v;
      }
      nan_out[j] = nan_cnt;

      double se = NA_REAL;
      if (!has_inf && m >= 2) {
        const double mean = sum / static_cast<double>(m);
        double ss = 0.0;
        for (int k = 0; k < m; ++k) {
          const double diff = buf[static_cast<size_t>(k)] - mean;
          ss += diff * diff;
        }
        se = std::sqrt(ss / static_cast<double>(m - 1));
      }
      se_out[j] = se;

      if (is_perc) {
        if (m == 0) {
          lo_out[j] = NA_REAL;
          hi_out[j] = NA_REAL;
        } else if (m == 1) {
          lo_out[j] = buf[0];
          hi_out[j] = buf[0];
        } else {
          const double h1 = static_cast<double>(m - 1) * p_lo;
          int lo1 = static_cast<int>(std::floor(h1));
          int hi1 = static_cast<int>(std::ceil(h1));
          if (lo1 < 0) lo1 = 0;
          if (lo1 >= m) lo1 = m - 1;
          if (hi1 < 0) hi1 = 0;
          if (hi1 >= m) hi1 = m - 1;
          const double f1 = h1 - static_cast<double>(lo1);

          std::nth_element(buf.begin(), buf.begin() + lo1, buf.begin() + m);
          const double vlo1 = buf[static_cast<size_t>(lo1)];
          double qlo = vlo1;
          if (hi1 > lo1 && f1 > 0.0) {
            const double vhi1 =
              *std::min_element(buf.begin() + lo1 + 1, buf.begin() + m);
            qlo = (vlo1 == vhi1) ? vlo1 : ((1.0 - f1) * vlo1 + f1 * vhi1);
          }

          const double h2 = static_cast<double>(m - 1) * p_hi;
          int lo2 = static_cast<int>(std::floor(h2));
          int hi2 = static_cast<int>(std::ceil(h2));
          if (lo2 < 0) lo2 = 0;
          if (lo2 >= m) lo2 = m - 1;
          if (hi2 < 0) hi2 = 0;
          if (hi2 >= m) hi2 = m - 1;
          const double f2 = h2 - static_cast<double>(lo2);

          const int start2 = (lo2 >= lo1) ? lo1 : 0;
          std::nth_element(
            buf.begin() + start2,
            buf.begin() + lo2,
            buf.begin() + m
          );
          const double vlo2 = buf[static_cast<size_t>(lo2)];
          double qhi = vlo2;
          if (hi2 > lo2 && f2 > 0.0) {
            const double vhi2 =
              *std::min_element(buf.begin() + lo2 + 1, buf.begin() + m);
            qhi = (vlo2 == vhi2) ? vlo2 : ((1.0 - f2) * vlo2 + f2 * vhi2);
          }

          lo_out[j] = qlo;
          hi_out[j] = qhi;
        }
      } else {
        const double center = pt_ptr[j];
        if (R_IsNA(se) || R_IsNA(center)) {
          lo_out[j] = NA_REAL;
          hi_out[j] = NA_REAL;
        } else if (ISNAN(se) || ISNAN(center)) {
          lo_out[j] = R_NaN;
          hi_out[j] = R_NaN;
        } else {
          lo_out[j] = center - critical * se;
          hi_out[j] = center + critical * se;
        }
      }
    }
  }

  return writable::list({
    "conf.low"_nm = conf_low,
    "conf.high"_nm = conf_high,
    "std.error"_nm = std_error,
    "n_nan"_nm = n_nan
  });
}

// Aggregates per-patient weights [n_pat x D] into normalized unique-profile
// weights [n_u x D], normalized to sum to 1 within each (by-group, draw).
[[cpp11::register]] doubles cpp_aggregate_group_weights(
    integers pat_to_u,
    integers u_to_group,
    doubles_matrix<> pat_weights,
    int n_u,
    int n_groups,
    int n_threads) {
  const int n_pat = pat_weights.nrow();
  const int D = pat_weights.ncol();
  if (pat_to_u.size() != n_pat || u_to_group.size() != n_u) {
    cpp11::stop("Weight aggregation index dimensions do not match.");
  }
  if (n_u < 1 || n_groups < 1 || D < 1) {
    cpp11::stop("Weight aggregation dimensions must be positive.");
  }

  const int* p2u = INTEGER(static_cast<SEXP>(pat_to_u));
  const int* u2g = INTEGER(static_cast<SEXP>(u_to_group));
  const double* pw = REAL(static_cast<SEXP>(pat_weights));

  writable::doubles out(checked_prod({n_u, D}));
  double* out_ptr = REAL(static_cast<SEXP>(out));
  std::fill(out_ptr, out_ptr + static_cast<R_xlen_t>(n_u) * D, 0.0);
  out.attr("dim") = writable::integers({n_u, D});

  const int threads = resolve_sop_threads(
    n_threads, D, static_cast<R_xlen_t>(n_pat) * D
  );
  (void)threads;

#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (threads > 1 && D >= 8)
#endif
  {
    std::vector<double> g_sum(static_cast<size_t>(n_groups), 0.0);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int d = 0; d < D; ++d) {
      const double* w_d = pw + static_cast<R_xlen_t>(d) * n_pat;
      double* dst = out_ptr + static_cast<R_xlen_t>(d) * n_u;
      std::fill(g_sum.begin(), g_sum.end(), 0.0);
      for (int i = 0; i < n_pat; ++i) {
        const double w = w_d[i];
        if (w == 0.0) continue;
        const int u = p2u[i] - 1;
        dst[u] += w;
        g_sum[static_cast<size_t>(u2g[u] - 1)] += w;
      }
      for (int u = 0; u < n_u; ++u) {
        const double denom = g_sum[static_cast<size_t>(u2g[u] - 1)];
        if (denom > 0.0) {
          dst[u] /= denom;
        } else {
          dst[u] = 0.0;
        }
      }
    }
  }

  return out;
}

// Unified batched first-order Markov SOP engine on a factorized design.
//
// Supports:
// - Single point estimate (D = 1) or batched bootstrap/FWB draws (D = B).
// - Full PO (orm / vglm PO) and Partial PO (vglm PPO).
// - Factorized transition columns:
//     * pat_inv:      X_pat   [(T-1)*O x n_pat_po] (and npo)
//     * orig_static:  X_stat  [U x n_stat_po] (and npo)
//     * bilinear_vis: stat_col * time_col (X_time [(T-1) x n_time_cols])
//     * bilinear_prev: stat_col * prev_col (X_prev [O x n_prev_cols])
//     * general_vis:  X_vis   [(T-1)*U x n_vis_po] (and npo)
//     * general_bp:   X_bp    [U*O x n_bp_po] (and npo)
// - In-place per-draw shifted rcs() knot evaluation (for static & time rcs).
// - 4-patient vectorized zero-exp() monotone-PO fast paths for pure additive,
//   visit-bilinear (e.g. age * rcs(time, 4)), and prev-bilinear (age * yprev).
// - Zero-weight profile skipping on ordinary bootstrap draws under monotone PO.
// - Four fused output modes:
//     * 0: grouped weighted SOPs [D, G * T * K], col = g + G * (t + T * k)
//     * 1: individual SOPs       [D, U * T * K], col = u + U * (t + T * k)
//     * 2: grouped time_benefit  [D, G_by * n_comp], col = g + G_by * c
//     * 3: indiv time_benefit    [D, U_base * n_comp], col = u_b + U_base * c
[[cpp11::register]] list cpp_run_sop_factorized_batch(
    doubles_matrix<> X_init_po,        // [U x n_po]
    doubles_matrix<> X_init_npo,       // [U x n_npo]
    doubles_matrix<> X_pat_po,         // [(T-1)*O x n_pat_po]
    doubles_matrix<> X_pat_npo,        // [(T-1)*O x n_pat_npo]
    doubles_matrix<> X_stat_po,        // [U x n_stat_po]
    doubles_matrix<> X_stat_npo,       // [U x n_stat_npo]
    doubles_matrix<> X_time,           // [(T-1) x n_time_cols]
    doubles_matrix<> X_prev,           // [O x n_prev_cols]
    integers bvis_coef_idx,            // 1-based into po_coefs
    integers bvis_stat_idx,            // 1-based into X_stat_po
    integers bvis_time_idx,            // 1-based into X_time
    integers bprev_coef_idx,           // 1-based into po_coefs
    integers bprev_stat_idx,           // 1-based into X_stat_po
    integers bprev_prev_idx,           // 1-based into X_prev
    doubles_matrix<> X_vis_po,         // [(T-1)*U x n_vis_po]
    doubles_matrix<> X_vis_npo,        // [(T-1)*U x n_vis_npo]
    doubles_matrix<> X_bp_po,          // [U*O x n_bp_po]
    doubles_matrix<> X_bp_npo,         // [U*O x n_bp_npo]
    integers pat_po_coef_idx,          // 1-based into po_coefs
    integers pat_npo_coef_idx,         // 1-based into npo_coefs
    integers stat_po_coef_idx,         // 1-based into po_coefs
    integers stat_npo_coef_idx,        // 1-based into npo_coefs
    integers vis_po_coef_idx,          // 1-based into po_coefs
    integers vis_npo_coef_idx,         // 1-based into npo_coefs
    integers bp_po_coef_idx,           // 1-based into po_coefs
    integers bp_npo_coef_idx,          // 1-based into npo_coefs
    doubles_matrix<> cutpoints,        // [M x D]
    doubles_matrix<> po_coefs,         // [n_po x D]
    doubles_matrix<> npo_coefs,        // [M*n_npo x D]
    logicals skip_draws,               // [D]
    integers non_absorb,               // [O] 1-based
    integers absorb,                   // [n_abs] 1-based
    int n_times,                       // T
    integers profile_counts,           // [U] integer multiplicities for crossing msg
    int output_mode,                   // 0=grp SOP, 1=ind SOP, 2=grp TB, 3=ind TB
    int n_groups,                      // G (mode 0) or G_by (mode 2)
    integers row_group,                // [U] (mode 0) or [U_base] (mode 2), 1-based
    doubles_matrix<> row_weights,      // [U x (1 or D)] or [U_base x (1 or D)]
    int n_cf,                          // for mode 2/3 (U = n_cf * U_base)
    list tb_rt,                        // optional real-time interpolation spec for TB
    list rcs_stat_updates,             // optional per-draw static rcs() knot specs
    list rcs_time_updates,             // optional per-draw time rcs() knot specs
    integers miss_u_idx,               // [U_miss] 1-based into 1..U (empty = none)
    doubles_matrix<> X_init_po_mix,    // [S * U_miss x n_po]
    doubles_matrix<> X_init_npo_mix,   // [S * U_miss x n_npo]
    doubles_matrix<> p0_weights,       // [S * U_miss x (1 or D)]
    integers start_state_idx,          // [S] 1-based in 1..K (for tb_rt baseline)
    int n_threads) {
  const int U = X_init_po.nrow();
  const int T = n_times;
  const int M = cutpoints.nrow();
  const int D = cutpoints.ncol();
  const int K = M + 1;
  const int O = static_cast<int>(non_absorb.size());
  const int n_abs = static_cast<int>(absorb.size());
  const int n_po = X_init_po.ncol();
  const int n_npo = X_init_npo.ncol();
  const int n_trans = std::max(0, T - 1);

  if (U < 1 || T < 1 || M < 1 || D < 1) {
    cpp11::stop("Factorized SOP dimensions must be positive.");
  }
  if (skip_draws.size() != D) {
    cpp11::stop("skip_draws length must equal number of draws.");
  }
  if (po_coefs.nrow() != n_po || po_coefs.ncol() != D) {
    cpp11::stop("po_coefs dimensions do not match X_init_po.");
  }
  if (static_cast<R_xlen_t>(npo_coefs.nrow()) != checked_prod({M, n_npo}) ||
      npo_coefs.ncol() != D) {
    cpp11::stop("npo_coefs dimensions do not match X_init_npo.");
  }

  std::vector<int> non_absorb_0(static_cast<size_t>(O));
  for (int o = 0; o < O; ++o) non_absorb_0[static_cast<size_t>(o)] = non_absorb[o] - 1;
  std::vector<int> absorb_0(static_cast<size_t>(n_abs));
  for (int a = 0; a < n_abs; ++a) absorb_0[static_cast<size_t>(a)] = absorb[a] - 1;

  const int n_pat_po = X_pat_po.ncol();
  const int n_pat_npo = X_pat_npo.ncol();
  const int n_stat_po = X_stat_po.ncol();
  const int n_stat_npo = X_stat_npo.ncol();
  const int n_time_cols = X_time.ncol();
  const int n_prev_cols = X_prev.ncol();
  const int n_bvis = static_cast<int>(bvis_coef_idx.size());
  const int n_bprev = static_cast<int>(bprev_coef_idx.size());
  const int n_vis_po = X_vis_po.ncol();
  const int n_vis_npo = X_vis_npo.ncol();
  const int n_bp_po = X_bp_po.ncol();
  const int n_bp_npo = X_bp_npo.ncol();

  const bool has_npo = (n_npo > 0);
  const bool has_bilin_vis = (n_bvis > 0);
  const bool has_bilin_prev = (n_bprev > 0);
  const bool has_gen_vis = (n_vis_po > 0 || n_vis_npo > 0);
  const bool has_gen_bp = (n_bp_po > 0 || n_bp_npo > 0);
  const bool has_npo_orig = (n_stat_npo > 0 || n_vis_npo > 0);

  auto to_zero_based = [](const integers& v) {
    std::vector<int> out(static_cast<size_t>(v.size()));
    for (R_xlen_t i = 0; i < v.size(); ++i) out[static_cast<size_t>(i)] = v[i] - 1;
    return out;
  };
  const std::vector<int> pat_po_cidx = to_zero_based(pat_po_coef_idx);
  const std::vector<int> pat_npo_cidx = to_zero_based(pat_npo_coef_idx);
  const std::vector<int> stat_po_cidx = to_zero_based(stat_po_coef_idx);
  const std::vector<int> stat_npo_cidx = to_zero_based(stat_npo_coef_idx);
  const std::vector<int> vis_po_cidx = to_zero_based(vis_po_coef_idx);
  const std::vector<int> vis_npo_cidx = to_zero_based(vis_npo_coef_idx);
  const std::vector<int> bp_po_cidx = to_zero_based(bp_po_coef_idx);
  const std::vector<int> bp_npo_cidx = to_zero_based(bp_npo_coef_idx);
  const std::vector<int> bvis_cidx = to_zero_based(bvis_coef_idx);
  const std::vector<int> bvis_sidx = to_zero_based(bvis_stat_idx);
  const std::vector<int> bvis_tidx = to_zero_based(bvis_time_idx);
  const std::vector<int> bprev_cidx = to_zero_based(bprev_coef_idx);
  const std::vector<int> bprev_sidx = to_zero_based(bprev_stat_idx);
  const std::vector<int> bprev_pidx = to_zero_based(bprev_prev_idx);

  // Convert column-major R matrices into contiguous row-major layouts for
  // cache-friendly per-patient / per-visit dot products.
  auto to_row_major = [](const doubles_matrix<>& mat) {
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
  };

  const std::vector<double> init_po_rm = to_row_major(X_init_po);
  const std::vector<double> init_npo_rm = to_row_major(X_init_npo);
  const std::vector<double> pat_po_rm = to_row_major(X_pat_po);
  const std::vector<double> pat_npo_rm = to_row_major(X_pat_npo);
  const std::vector<double> stat_po_rm = to_row_major(X_stat_po);
  const std::vector<double> stat_npo_rm = to_row_major(X_stat_npo);
  const std::vector<double> time_rm = to_row_major(X_time);
  const std::vector<double> prev_rm = to_row_major(X_prev);
  const std::vector<double> vis_po_rm = to_row_major(X_vis_po);
  const std::vector<double> vis_npo_rm = to_row_major(X_vis_npo);
  const std::vector<double> bp_po_rm = to_row_major(X_bp_po);
  const std::vector<double> bp_npo_rm = to_row_major(X_bp_npo);

  // Optional zero-expansion mixed-start inputs (empty when U_miss == 0 -> zero overhead).
  const int U_miss = static_cast<int>(miss_u_idx.size());
  const bool has_mix_start = (U_miss > 0);
  int S_mix = 0;
  bool p0_per_draw = false;
  const double* p0_ptr = nullptr;
  std::vector<int> u_to_miss;
  std::vector<int> start_state_idx_0;
  std::vector<double> init_po_mix_rm;
  std::vector<double> init_npo_mix_rm;
  if (has_mix_start) {
    S_mix = static_cast<int>(start_state_idx.size());
    if (S_mix < 1) {
      cpp11::stop("start_state_idx must have length >= 1 when miss_u_idx is non-empty.");
    }
    const int SU = S_mix * U_miss;
    if (n_po > 0 && (X_init_po_mix.nrow() != SU || X_init_po_mix.ncol() != n_po)) {
      cpp11::stop("X_init_po_mix must have dim [S * U_miss, n_po].");
    }
    if (n_npo > 0 && (X_init_npo_mix.nrow() != SU || X_init_npo_mix.ncol() != n_npo)) {
      cpp11::stop("X_init_npo_mix must have dim [S * U_miss, n_npo].");
    }
    if (p0_weights.nrow() != SU || (p0_weights.ncol() != 1 && p0_weights.ncol() != D)) {
      cpp11::stop("p0_weights must have dim [S * U_miss, 1] or [S * U_miss, D].");
    }
    p0_per_draw = (p0_weights.ncol() == D);
    p0_ptr = REAL(static_cast<SEXP>(p0_weights));
    start_state_idx_0.resize(static_cast<size_t>(S_mix));
    for (int s = 0; s < S_mix; ++s) {
      const int st = start_state_idx[s];
      if (st == NA_INTEGER || st < 1 || st > K) {
        cpp11::stop("start_state_idx entries must lie in 1..K.");
      }
      start_state_idx_0[static_cast<size_t>(s)] = st - 1;
    }
    u_to_miss.assign(static_cast<size_t>(U), -1);
    for (int im = 0; im < U_miss; ++im) {
      const int u1 = miss_u_idx[im];
      if (u1 == NA_INTEGER || u1 < 1 || u1 > U) {
        cpp11::stop("miss_u_idx entries must lie in 1..U.");
      }
      if (u_to_miss[static_cast<size_t>(u1 - 1)] >= 0) {
        cpp11::stop("miss_u_idx entries must be unique.");
      }
      u_to_miss[static_cast<size_t>(u1 - 1)] = im;
    }
    init_po_mix_rm = to_row_major(X_init_po_mix);
    init_npo_mix_rm = to_row_major(X_init_npo_mix);
  }

  // Parse optional static rcs() / ns() update specs.
  std::vector<RcsStatSpec> rcs_stat;
  std::vector<unsigned char> init_po_skip(static_cast<size_t>(n_po), 0);
  std::vector<unsigned char> stat_po_skip(static_cast<size_t>(n_stat_po), 0);
  int max_rcs_nl = 0;
  for (R_xlen_t idx = 0; idx < rcs_stat_updates.size(); ++idx) {
    list item(rcs_stat_updates[idx]);
    RcsStatSpec sp;
    SEXP bt_sexp = item["basis_type"];
    sp.basis_type = (bt_sexp != R_NilValue && Rf_length(bt_sexp) >= 1)
      ? cpp11::as_cpp<int>(bt_sexp)
      : 0;
    if (sp.basis_type != 0 && sp.basis_type != 1) {
      cpp11::stop("Unsupported basis_type in rcs_stat_updates.");
    }
    doubles xv(item["x"]);
    doubles_matrix<> km(item["knots"]);
    integers pi(item["po_init_idx"]);
    integers ps(item["po_stat_idx"]);
    integers bj(item["basis_j"]);
    integers ms(item["mult_stat_idx"]);
    sp.x = REAL(static_cast<SEXP>(xv));
    sp.knots = REAL(static_cast<SEXP>(km));
    sp.nk = km.nrow();
    const int min_nk = (sp.basis_type == 1) ? 2 : 3;
    if (sp.nk < min_nk ||
        (sp.basis_type == 1 && sp.nk > NsBasisCtx::kMaxDf + 1) ||
        km.ncol() != D || xv.size() != U) {
      cpp11::stop("Invalid rcs_stat_updates dimensions.");
    }
    const int n_basis = (sp.basis_type == 1) ? (sp.nk - 1) : (sp.nk - 2);
    max_rcs_nl = std::max(max_rcs_nl, n_basis);
    const R_xlen_t nt = pi.size();
    sp.po_init_idx.resize(static_cast<size_t>(nt));
    sp.po_stat_idx.resize(static_cast<size_t>(nt));
    sp.basis_j.resize(static_cast<size_t>(nt));
    sp.mult_stat_idx.resize(static_cast<size_t>(nt));
    for (R_xlen_t t = 0; t < nt; ++t) {
      if (bj[t] < 1 || bj[t] > n_basis) {
        cpp11::stop("Invalid basis_j index in rcs_stat_updates.");
      }
      sp.po_init_idx[static_cast<size_t>(t)] = pi[t] - 1;
      sp.po_stat_idx[static_cast<size_t>(t)] = ps[t] - 1;
      sp.basis_j[static_cast<size_t>(t)] = bj[t] - 1;
      sp.mult_stat_idx[static_cast<size_t>(t)] = ms[t] - 1;
      if (pi[t] > 0) init_po_skip[static_cast<size_t>(pi[t] - 1)] = 1;
      if (ps[t] > 0) stat_po_skip[static_cast<size_t>(ps[t] - 1)] = 1;
    }
    rcs_stat.push_back(std::move(sp));
  }
  const bool has_rcs_stat = !rcs_stat.empty();

  // Parse optional time rcs() / ns() update specs.
  std::vector<RcsTimeSpec> rcs_time;
  for (R_xlen_t idx = 0; idx < rcs_time_updates.size(); ++idx) {
    list item(rcs_time_updates[idx]);
    RcsTimeSpec sp;
    SEXP bt_sexp = item["basis_type"];
    sp.basis_type = (bt_sexp != R_NilValue && Rf_length(bt_sexp) >= 1)
      ? cpp11::as_cpp<int>(bt_sexp)
      : 0;
    if (sp.basis_type != 0 && sp.basis_type != 1) {
      cpp11::stop("Unsupported basis_type in rcs_time_updates.");
    }
    doubles tv(item["times_val"]);
    doubles_matrix<> km(item["knots"]);
    integers pi(item["po_init_idx"]);
    integers pp(item["po_pat_idx"]);
    integers tc(item["time_col_idx"]);
    integers bj(item["basis_j"]);
    integers ms(item["mult_stat_idx"]);
    sp.times_val = REAL(static_cast<SEXP>(tv));
    sp.knots = REAL(static_cast<SEXP>(km));
    sp.nk = km.nrow();
    const int min_nk = (sp.basis_type == 1) ? 2 : 3;
    if (sp.nk < min_nk ||
        (sp.basis_type == 1 && sp.nk > NsBasisCtx::kMaxDf + 1) ||
        km.ncol() != D || tv.size() != T) {
      cpp11::stop("Invalid rcs_time_updates dimensions.");
    }
    const int n_basis = (sp.basis_type == 1) ? (sp.nk - 1) : (sp.nk - 2);
    max_rcs_nl = std::max(max_rcs_nl, n_basis);
    const R_xlen_t nt = bj.size();
    sp.po_init_idx.resize(static_cast<size_t>(nt));
    sp.po_pat_idx.resize(static_cast<size_t>(nt));
    sp.time_col_idx.resize(static_cast<size_t>(nt));
    sp.basis_j.resize(static_cast<size_t>(nt));
    sp.mult_stat_idx.resize(static_cast<size_t>(nt));
    for (R_xlen_t t = 0; t < nt; ++t) {
      if (bj[t] < 1 || bj[t] > n_basis) {
        cpp11::stop("Invalid basis_j index in rcs_time_updates.");
      }
      sp.po_init_idx[static_cast<size_t>(t)] = pi[t] - 1;
      sp.po_pat_idx[static_cast<size_t>(t)] = pp[t] - 1;
      sp.time_col_idx[static_cast<size_t>(t)] = tc[t] - 1;
      sp.basis_j[static_cast<size_t>(t)] = bj[t] - 1;
      sp.mult_stat_idx[static_cast<size_t>(t)] = ms[t] - 1;
      if (pi[t] > 0) init_po_skip[static_cast<size_t>(pi[t] - 1)] = 1;
    }
    rcs_time.push_back(std::move(sp));
  }
  const bool has_rcs_time = !rcs_time.empty();

  // Real-time interpolation setup for time_benefit (modes 2 & 3).
  bool use_tb_rt = false;
  int tb_k_all = K;
  int n_target = 0;
  std::vector<int> interp_left_0;
  std::vector<int> interp_right_0;
  std::vector<double> interp_w_vec;
  std::vector<double> trap_w_vec;
  std::vector<int> src_visit_0;
  std::vector<int> fitted_pos_0;
  std::vector<int> start_state_0;
  if ((output_mode == 2 || output_mode == 3) && tb_rt.size() > 0) {
    use_tb_rt = true;
    tb_k_all = cpp11::as_cpp<int>(tb_rt["k_all"]);
    integers il(tb_rt["interp_left"]);
    integers ir(tb_rt["interp_right"]);
    doubles iw(tb_rt["interp_weight"]);
    doubles tw(tb_rt["trap_weight"]);
    integers sv(tb_rt["src_visit"]);
    integers fp(tb_rt["fitted_pos"]);
    integers ss(tb_rt["start_state"]);
    n_target = static_cast<int>(il.size());
    interp_left_0 = to_zero_based(il);
    interp_right_0 = to_zero_based(ir);
    interp_w_vec.assign(iw.begin(), iw.end());
    trap_w_vec.assign(tw.begin(), tw.end());
    src_visit_0.resize(static_cast<size_t>(sv.size()));
    for (R_xlen_t i = 0; i < sv.size(); ++i) {
      src_visit_0[static_cast<size_t>(i)] = (sv[i] <= 0) ? -1 : (sv[i] - 1);
    }
    fitted_pos_0 = to_zero_based(fp);
    start_state_0.resize(static_cast<size_t>(ss.size()));
    for (R_xlen_t i = 0; i < ss.size(); ++i) {
      start_state_0[static_cast<size_t>(i)] = (ss[i] <= 0) ? -1 : (ss[i] - 1);
    }
  }

  // Output dimensions.
  R_xlen_t n_out_cols = 0;
  int G = 0;
  int U_base = 0;
  int n_comp = 0;
  const bool weights_per_draw = (row_weights.ncol() == D);
  const int* row_grp_ptr = (row_group.size() > 0)
    ? INTEGER(static_cast<SEXP>(row_group))
    : nullptr;
  const double* row_w_ptr = (row_weights.nrow() > 0 && row_weights.ncol() > 0)
    ? REAL(static_cast<SEXP>(row_weights))
    : nullptr;

  if (output_mode == 0) {
    G = n_groups;
    if (G < 1 || row_group.size() != U || row_weights.nrow() != U ||
        (row_weights.ncol() != 1 && row_weights.ncol() != D)) {
      cpp11::stop("Grouped SOP weight dimensions do not align.");
    }
    n_out_cols = checked_prod({G, T, K});
  } else if (output_mode == 1) {
    n_out_cols = checked_prod({U, T, K});
  } else if (output_mode == 2 || output_mode == 3) {
    if (n_cf < 2 || (U % n_cf) != 0) {
      cpp11::stop("Time-benefit profiles must be a multiple of n_cf >= 2.");
    }
    U_base = U / n_cf;
    n_comp = n_cf - 1;
    if (output_mode == 2) {
      G = n_groups;
      if (G < 1 || row_group.size() != U_base || row_weights.nrow() != U_base ||
          (row_weights.ncol() != 1 && row_weights.ncol() != D)) {
        cpp11::stop("Grouped time-benefit weight dimensions do not align.");
      }
      n_out_cols = checked_prod({G, n_comp});
    } else {
      n_out_cols = checked_prod({U_base, n_comp});
    }
  } else {
    cpp11::stop("Unsupported factorized SOP output_mode.");
  }

  if (n_out_cols > std::numeric_limits<int>::max()) {
    cpp11::stop("Output columns exceed R matrix dimension limit.");
  }

  writable::doubles out(checked_prod({D, static_cast<int>(n_out_cols)}));
  double* out_ptr = REAL(static_cast<SEXP>(out));
  std::fill(out_ptr, out_ptr + static_cast<R_xlen_t>(D) * n_out_cols, 0.0);
  out.attr("dim") = writable::integers({D, static_cast<int>(n_out_cols)});

  writable::integers error_code_out(D);
  writable::integers error_visit_out(D);
  writable::integers cross_visit_out(D);
  writable::integers cross_prof_out(D);
  writable::doubles cross_min_out(D);

  int* err_code_ptr = INTEGER(static_cast<SEXP>(error_code_out));
  int* err_visit_ptr = INTEGER(static_cast<SEXP>(error_visit_out));
  int* cross_visit_ptr = INTEGER(static_cast<SEXP>(cross_visit_out));
  int* cross_prof_ptr = INTEGER(static_cast<SEXP>(cross_prof_out));
  double* cross_min_ptr = REAL(static_cast<SEXP>(cross_min_out));

  std::fill(err_code_ptr, err_code_ptr + D, 0);
  std::fill(err_visit_ptr, err_visit_ptr + D, 0);
  std::fill(cross_visit_ptr, cross_visit_ptr + D, 0);
  std::fill(cross_prof_ptr, cross_prof_ptr + D, 0);
  std::fill(cross_min_ptr, cross_min_ptr + D, 0.0);

  const double* cut_ptr = REAL(static_cast<SEXP>(cutpoints));
  const double* po_coef_ptr = (n_po > 0) ? REAL(static_cast<SEXP>(po_coefs)) : nullptr;
  const double* npo_coef_ptr = (n_npo > 0) ? REAL(static_cast<SEXP>(npo_coefs)) : nullptr;
  const int* skip_ptr = LOGICAL(static_cast<SEXP>(skip_draws));
  const int* prof_cnt_ptr = INTEGER(static_cast<SEXP>(profile_counts));

  const int arm_u_base = (n_cf >= 2 && U > 0 && (U % n_cf) == 0) ? (U / n_cf) : 0;
  // Detect whether counterfactual arms differ by an identical additive covariate
  // shift across all base profiles (e.g., additive `tx = c(0, 1)` in `linear_age`,
  // `spline_age`, `interact_age`, `interact_yprev`). When true, we compute
  // `exp(-b_i)` ONCE per base profile and multiply by `exp(-delta_arm)` for
  // other arms, halving patient `exp()` calls with zero loss of accuracy.
  struct ArmDeltaEntry {
    int col;
    double dx;
  };
  bool can_share_arm_exp = false;
  std::vector<std::vector<ArmDeltaEntry>> arm_dx_init;
  std::vector<std::vector<ArmDeltaEntry>> arm_dx_stat;
  if (!has_mix_start && arm_u_base > 0 && !has_npo && !has_gen_vis && !has_gen_bp && T >= 2) {
    std::vector<unsigned char> stat_used_in_bilin(static_cast<size_t>(std::max(1, n_stat_po)), 0);
    for (int m = 0; m < n_bvis; ++m) {
      stat_used_in_bilin[static_cast<size_t>(bvis_sidx[static_cast<size_t>(m)])] = 1;
    }
    for (int m = 0; m < n_bprev; ++m) {
      stat_used_in_bilin[static_cast<size_t>(bprev_sidx[static_cast<size_t>(m)])] = 1;
    }
    bool ok_share = true;
    arm_dx_init.resize(static_cast<size_t>(n_cf));
    arm_dx_stat.resize(static_cast<size_t>(n_cf));
    for (int cf = 1; cf < n_cf && ok_share; ++cf) {
      const size_t base0_init = 0;
      const size_t basec_init = static_cast<size_t>(cf) * arm_u_base * n_po;
      for (int j = 0; j < n_po; ++j) {
        const double dx0 = init_po_rm[basec_init + j] - init_po_rm[base0_init + j];
        for (int ub = 1; ub < arm_u_base; ++ub) {
          const double dx =
            init_po_rm[(static_cast<size_t>(cf) * arm_u_base + ub) * n_po + j] -
            init_po_rm[static_cast<size_t>(ub) * n_po + j];
          if (dx != dx0) {
            ok_share = false;
            break;
          }
        }
        if (!ok_share) break;
        if (dx0 != 0.0) {
          if (init_po_skip[static_cast<size_t>(j)]) {
            ok_share = false;
            break;
          }
          arm_dx_init[static_cast<size_t>(cf)].push_back({j, dx0});
        }
      }
      if (!ok_share) break;
      const size_t base0_stat = 0;
      const size_t basec_stat = static_cast<size_t>(cf) * arm_u_base * n_stat_po;
      for (int j = 0; j < n_stat_po; ++j) {
        const double dx0 = stat_po_rm[basec_stat + j] - stat_po_rm[base0_stat + j];
        for (int ub = 1; ub < arm_u_base; ++ub) {
          const double dx =
            stat_po_rm[(static_cast<size_t>(cf) * arm_u_base + ub) * n_stat_po + j] -
            stat_po_rm[static_cast<size_t>(ub) * n_stat_po + j];
          if (dx != dx0) {
            ok_share = false;
            break;
          }
        }
        if (!ok_share) break;
        if (dx0 != 0.0) {
          if (stat_po_skip[static_cast<size_t>(j)] || stat_used_in_bilin[static_cast<size_t>(j)]) {
            ok_share = false;
            break;
          }
          arm_dx_stat[static_cast<size_t>(cf)].push_back({j, dx0});
        }
      }
      for (size_t rs = 0; rs < rcs_stat.size() && ok_share; ++rs) {
        const double* sx = rcs_stat[rs].x;
        for (int ub = 0; ub < arm_u_base; ++ub) {
          if (sx[cf * arm_u_base + ub] != sx[ub]) {
            ok_share = false;
            break;
          }
        }
      }
    }
    can_share_arm_exp = ok_share;
  }

  const R_xlen_t total_work =
    static_cast<R_xlen_t>(D) * U * std::max(1, n_trans) * std::max(1, O);
  // Stay single-threaded on tiny deduplicated workloads (e.g., U = 8, D = 1000
  // takes ~28 ms 1T; spawning 24 Windows OpenMP threads can spike OS wakeups).
  const int threads = resolve_sop_threads(n_threads, D, total_work, 4000000);
  (void)threads;

#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (threads > 1 && D > 1)
#endif
  {
    // Thread-local workspaces (allocated once per thread).
    std::vector<double> e_cut(static_cast<size_t>(M));
    std::vector<double> a_buf(static_cast<size_t>(std::max(1, n_trans)) * std::max(1, O) * M);
    std::vector<double> ea_buf(static_cast<size_t>(std::max(1, n_trans)) * std::max(1, O) * M);
    std::vector<unsigned char> visit_a_safe(static_cast<size_t>(std::max(1, n_trans)), 1);

    std::vector<double> cur_prob(static_cast<size_t>(K));
    std::vector<double> nxt_prob(static_cast<size_t>(K));
    std::vector<double> cat_prob(static_cast<size_t>(K));
    std::vector<double> cum(static_cast<size_t>(M));
    std::vector<double> cur4(static_cast<size_t>(K) * 4);
    std::vector<double> nxt4(static_cast<size_t>(K) * 4);

    std::vector<double> b_stat_vec(static_cast<size_t>(M));
    std::vector<double> eb_stat_vec(static_cast<size_t>(M));
    std::vector<double> b_cur_vec(static_cast<size_t>(M));
    std::vector<double> eb_cur_vec(static_cast<size_t>(M));

    // Per-draw copies of pat_po / time_rm ONLY when time rcs() knots shift.
    std::vector<double> pat_po_work;
    std::vector<double> time_work;
    std::vector<double> init_time_nl;
    if (has_rcs_time) {
      pat_po_work.resize(pat_po_rm.size());
      time_work.resize(time_rm.size());
      init_time_nl.resize(rcs_time.size() * static_cast<size_t>(std::max(1, max_rcs_nl)), 0.0);
    }

    // Per-draw effective bilinear weights:
    //   eff_vis[tv * n_stat_po + s]  = sum_{m: s_m==s} beta[c_m] * X_time[tv, t_m]
    //   eff_prev[o * n_stat_po + s]  = sum_{m: s_m==s} beta[c_m] * X_prev[o, p_m]
    std::vector<double> eff_vis;
    if (has_bilin_vis && n_trans > 0 && n_stat_po > 0) {
      eff_vis.resize(static_cast<size_t>(n_trans) * n_stat_po, 0.0);
    }
    std::vector<double> eff_prev;
    if (has_bilin_prev && O > 0 && n_stat_po > 0) {
      eff_prev.resize(static_cast<size_t>(O) * n_stat_po, 0.0);
    }

    // Per-patient scratch for updated static row (only when rcs_stat_updates active).
    std::vector<double> stat_u_buf(static_cast<size_t>(std::max(1, n_stat_po)));
    std::vector<double> stat4_buf;
    if (has_bilin_vis || has_bilin_prev) {
      stat4_buf.resize(static_cast<size_t>(std::max(1, n_stat_po)) * 4);
    }
    std::vector<double> eb4_o;
    if (has_bilin_prev && O > 0) {
      eb4_o.resize(static_cast<size_t>(O) * 4);
    }
    std::vector<double> eb4_vis;
    if (can_share_arm_exp && has_bilin_vis && n_trans > 0) {
      eb4_vis.resize(static_cast<size_t>(n_trans) * 4);
    }
    std::vector<double> arm_e_init(static_cast<size_t>(std::max(1, n_cf)), 1.0);
    std::vector<double> arm_e_stat(static_cast<size_t>(std::max(1, n_cf)), 1.0);
    std::vector<double> nl_buf(static_cast<size_t>(std::max(1, max_rcs_nl)));
    std::vector<double> stat_nl_buf;
    if (rcs_stat.size() > 1) {
      stat_nl_buf.resize(rcs_stat.size() * static_cast<size_t>(std::max(1, max_rcs_nl)), 0.0);
    }

    // Precomputed per-draw rcs() / ns() scaling constants & Householder contexts.
    std::vector<double> rcs_stat_inv_kd(rcs_stat.size(), 1.0);
    std::vector<double> rcs_stat_inv_gap(rcs_stat.size(), 1.0);
    std::vector<const double*> rcs_stat_kd_ptr(rcs_stat.size(), nullptr);
    std::vector<NsBasisCtx> ns_stat_ctx(rcs_stat.size());
    NsBasisCtx ns_time_ctx;

    // Active-profile index list for skipping zero-weight bootstrap profiles.
    std::vector<int> active_list;
    active_list.reserve(static_cast<size_t>((output_mode == 2 || output_mode == 3) ? U_base : U));

    // Grouped accumulation buffers.
    std::vector<double> group_acc;
    if (output_mode == 0) {
      group_acc.resize(static_cast<size_t>(G) * T * K, 0.0);
    } else if (output_mode == 2) {
      group_acc.resize(static_cast<size_t>(G) * n_comp, 0.0);
    }

    // Time-benefit per-profile scenario buffers.
    std::vector<double> p_scen;
    std::vector<double> p_scen4;
    std::vector<double> tb_vals;
    std::vector<double> p_ref_rt;
    std::vector<double> p_comp_rt;
    if (output_mode == 2 || output_mode == 3) {
      p_scen.resize(static_cast<size_t>(n_cf) * T * K);
      p_scen4.resize(static_cast<size_t>(n_cf) * T * K * 4);
      tb_vals.resize(static_cast<size_t>(n_comp));
      if (use_tb_rt) {
        p_ref_rt.resize(static_cast<size_t>(tb_k_all));
        p_comp_rt.resize(static_cast<size_t>(tb_k_all));
      }
    }

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int d = 0; d < D; ++d) {
      if (skip_ptr[d]) {
        continue;
      }

      const double* cut_d = cut_ptr + static_cast<R_xlen_t>(d) * M;
      const double* po_d = (n_po > 0) ? (po_coef_ptr + static_cast<R_xlen_t>(d) * n_po) : nullptr;
      const double* npo_d = (n_npo > 0)
        ? (npo_coef_ptr + static_cast<R_xlen_t>(d) * M * n_npo)
        : nullptr;

      bool all_cut_safe = true;
      bool po_cutpoints_monotone = !has_npo;
      for (int k = 0; k < M; ++k) {
        const double ck = cut_d[k];
        if (!std::isfinite(ck)) {
          all_cut_safe = false;
          po_cutpoints_monotone = false;
          e_cut[static_cast<size_t>(k)] = 0.0;
        } else if (std::abs(ck) <= kExpSplitLimitFast) {
          e_cut[static_cast<size_t>(k)] = std::exp(-ck);
        } else {
          all_cut_safe = false;
          e_cut[static_cast<size_t>(k)] = 0.0;
        }
      }
      if (po_cutpoints_monotone) {
        for (int k = 0; k < M - 1; ++k) {
          if (cut_d[k] < cut_d[k + 1]) {
            po_cutpoints_monotone = false;
            break;
          }
        }
      }

      // Prepare per-draw static rcs() / ns() constants and Householder contexts.
      bool bad_spline_draw = false;
      for (size_t rs = 0; rs < rcs_stat.size(); ++rs) {
        const double* kd_ptr = rcs_stat[rs].knots + static_cast<R_xlen_t>(d) * rcs_stat[rs].nk;
        rcs_stat_kd_ptr[rs] = kd_ptr;
        const int nk = rcs_stat[rs].nk;
        if (rcs_stat[rs].basis_type == 1) {
          if (!ns_stat_ctx[rs].init(kd_ptr, nk)) {
            bad_spline_draw = true;
            break;
          }
        } else {
          const double kd = std::pow(kd_ptr[nk - 1] - kd_ptr[0], 2.0 / 3.0);
          rcs_stat_inv_kd[rs] = 1.0 / kd;
          rcs_stat_inv_gap[rs] = 1.0 / (kd_ptr[nk - 1] - kd_ptr[nk - 2]);
        }
      }
      if (bad_spline_draw) {
        err_code_ptr[d] = 1;
        err_visit_ptr[d] = 1;
        continue;
      }

      // Prepare per-draw time rcs() / ns() updated design tables if needed.
      const double* cur_pat_po_rm = pat_po_rm.data();
      const double* cur_time_rm = time_rm.data();
      if (has_rcs_time) {
        std::copy(pat_po_rm.begin(), pat_po_rm.end(), pat_po_work.begin());
        std::copy(time_rm.begin(), time_rm.end(), time_work.begin());
        std::fill(init_time_nl.begin(), init_time_nl.end(), 0.0);
        for (size_t rt = 0; rt < rcs_time.size(); ++rt) {
          const RcsTimeSpec& sp = rcs_time[rt];
          const double* kd_ptr = sp.knots + static_cast<R_xlen_t>(d) * sp.nk;
          const int nk = sp.nk;
          double* init_dst =
            init_time_nl.data() + rt * static_cast<size_t>(std::max(1, max_rcs_nl));
          if (sp.basis_type == 1) {
            if (!ns_time_ctx.init(kd_ptr, nk)) {
              bad_spline_draw = true;
              break;
            }
            ns_time_ctx.eval(sp.times_val[0], init_dst);
            for (int tv = 0; tv < n_trans; ++tv) {
              ns_time_ctx.eval(sp.times_val[tv + 1], nl_buf.data());
              for (size_t m = 0; m < sp.basis_j.size(); ++m) {
                const double v = nl_buf[static_cast<size_t>(sp.basis_j[m])];
                if (sp.po_pat_idx[m] >= 0) {
                  for (int o = 0; o < O; ++o) {
                    pat_po_work[(static_cast<size_t>(tv) * O + o) * n_pat_po +
                                static_cast<size_t>(sp.po_pat_idx[m])] = v;
                  }
                }
                if (sp.time_col_idx[m] >= 0) {
                  time_work[static_cast<size_t>(tv) * n_time_cols +
                            static_cast<size_t>(sp.time_col_idx[m])] = v;
                }
              }
            }
          } else {
            const double kd = std::pow(kd_ptr[nk - 1] - kd_ptr[0], 2.0 / 3.0);
            const double inv_kd = 1.0 / kd;
            const double inv_gap = 1.0 / (kd_ptr[nk - 1] - kd_ptr[nk - 2]);
            // Visit t = 0 (initial): store raw nl basis values for direct + interaction cols.
            eval_rcspline_nl(sp.times_val[0], kd_ptr, nk, inv_kd, inv_gap, init_dst);
            // Visits t = 1..T-1.
            for (int tv = 0; tv < n_trans; ++tv) {
              eval_rcspline_nl(sp.times_val[tv + 1], kd_ptr, nk, inv_kd, inv_gap, nl_buf.data());
              for (size_t m = 0; m < sp.basis_j.size(); ++m) {
                const double v = nl_buf[static_cast<size_t>(sp.basis_j[m])];
                if (sp.po_pat_idx[m] >= 0) {
                  for (int o = 0; o < O; ++o) {
                    pat_po_work[(static_cast<size_t>(tv) * O + o) * n_pat_po +
                                static_cast<size_t>(sp.po_pat_idx[m])] = v;
                  }
                }
                if (sp.time_col_idx[m] >= 0) {
                  time_work[static_cast<size_t>(tv) * n_time_cols +
                            static_cast<size_t>(sp.time_col_idx[m])] = v;
                }
              }
            }
          }
        }
        if (bad_spline_draw) {
          err_code_ptr[d] = 1;
          err_visit_ptr[d] = 1;
          continue;
        }
        cur_pat_po_rm = pat_po_work.data();
        cur_time_rm = time_work.data();
      }

      // Precompute patient-invariant transition terms a[tv, o, k] and exp(-a).
      // For PO models (n_pat_npo == 0), exp(-(cut[k] + pat_po_sum)) =
      // e_cut[k] * exp(-pat_po_sum), cutting exp() calls by M (7x)!
      bool all_visits_a_safe = true;
      for (int tv = 0; tv < n_trans; ++tv) {
        unsigned char a_ok = 1;
        for (int o = 0; o < O; ++o) {
          double pat_po_sum = 0.0;
          if (n_pat_po > 0) {
            const double* xv = cur_pat_po_rm + (static_cast<size_t>(tv) * O + o) * n_pat_po;
            for (int j = 0; j < n_pat_po; ++j) {
              pat_po_sum += xv[j] * po_d[pat_po_cidx[static_cast<size_t>(j)]];
            }
          }
          const size_t base_idx = (static_cast<size_t>(tv) * O + o) * M;
          if (n_pat_npo == 0) {
            const bool pat_safe = all_cut_safe && std::isfinite(pat_po_sum) &&
              std::abs(pat_po_sum) <= kExpSplitLimitFast;
            if (pat_safe) {
              const double e_pat = std::exp(-pat_po_sum);
              bool all_k_safe = true;
              for (int k = 0; k < M; ++k) {
                const double val = cut_d[k] + pat_po_sum;
                a_buf[base_idx + k] = val;
                if (std::abs(val) <= kExpSplitLimitFast) {
                  ea_buf[base_idx + k] = e_cut[static_cast<size_t>(k)] * e_pat;
                } else {
                  ea_buf[base_idx + k] = 0.0;
                  all_k_safe = false;
                }
              }
              if (!all_k_safe) a_ok = 0;
            } else {
              for (int k = 0; k < M; ++k) {
                const double val = cut_d[k] + pat_po_sum;
                a_buf[base_idx + k] = val;
                if (std::isfinite(val) && std::abs(val) <= kExpSplitLimitFast) {
                  ea_buf[base_idx + k] = std::exp(-val);
                } else {
                  ea_buf[base_idx + k] = 0.0;
                  a_ok = 0;
                }
              }
            }
          } else {
            const double* xv_npo = pat_npo_rm.data() + (static_cast<size_t>(tv) * O + o) * n_pat_npo;
            for (int k = 0; k < M; ++k) {
              double val = cut_d[k] + pat_po_sum;
              for (int j = 0; j < n_pat_npo; ++j) {
                val += xv_npo[j] * npo_d[static_cast<R_xlen_t>(pat_npo_cidx[static_cast<size_t>(j)]) * M + k];
              }
              a_buf[base_idx + k] = val;
              if (std::isfinite(val) && std::abs(val) <= kExpSplitLimitFast) {
                ea_buf[base_idx + k] = std::exp(-val);
              } else {
                ea_buf[base_idx + k] = 0.0;
                a_ok = 0;
              }
            }
          }
        }
        visit_a_safe[static_cast<size_t>(tv)] = a_ok;
        if (!a_ok) all_visits_a_safe = false;
      }

      // Precompute bilinear effective coefficient tables for this draw.
      if (has_bilin_vis && n_trans > 0 && n_stat_po > 0) {
        std::fill(eff_vis.begin(), eff_vis.end(), 0.0);
        for (int tv = 0; tv < n_trans; ++tv) {
          const double* trow = cur_time_rm + static_cast<size_t>(tv) * n_time_cols;
          double* ev = eff_vis.data() + static_cast<size_t>(tv) * n_stat_po;
          for (int m = 0; m < n_bvis; ++m) {
            ev[bvis_sidx[static_cast<size_t>(m)]] +=
              po_d[bvis_cidx[static_cast<size_t>(m)]] * trow[bvis_tidx[static_cast<size_t>(m)]];
          }
        }
      }
      if (has_bilin_prev && O > 0 && n_stat_po > 0) {
        std::fill(eff_prev.begin(), eff_prev.end(), 0.0);
        for (int o = 0; o < O; ++o) {
          const double* prow = prev_rm.data() + static_cast<size_t>(o) * n_prev_cols;
          double* ep = eff_prev.data() + static_cast<size_t>(o) * n_stat_po;
          for (int m = 0; m < n_bprev; ++m) {
            ep[bprev_sidx[static_cast<size_t>(m)]] +=
              po_d[bprev_cidx[static_cast<size_t>(m)]] * prow[bprev_pidx[static_cast<size_t>(m)]];
          }
        }
      }

      // Helper to compute init_po, b_stat_po, and updated static row for profile u.
      // Static splines run BEFORE time splines so t=0 interactions such as
      // ns(age) * ns(time) read the freshly updated static spline columns.
      auto eval_profile_static = [&](const int u, double& init_po_out, double& b_stat_out, double* stat_dst) {
        double ip = 0.0;
        if (n_po > 0) {
          const double* xu = init_po_rm.data() + static_cast<size_t>(u) * n_po;
          if (!has_rcs_stat && !has_rcs_time) {
            for (int c = 0; c < n_po; ++c) {
              ip += xu[c] * po_d[c];
            }
          } else {
            for (int c = 0; c < n_po; ++c) {
              if (!init_po_skip[static_cast<size_t>(c)]) {
                ip += xu[c] * po_d[c];
              }
            }
          }
        }

        double bs = 0.0;
        double* stat_cur = stat_dst;
        if (stat_cur == nullptr && has_rcs_stat && (has_rcs_time || rcs_stat.size() > 1) && n_stat_po > 0) {
          stat_cur = stat_u_buf.data();
        }
        if (n_stat_po > 0) {
          const double* xs = stat_po_rm.data() + static_cast<size_t>(u) * n_stat_po;
          if (stat_cur != nullptr) {
            std::copy(xs, xs + n_stat_po, stat_cur);
          }
          if (!has_rcs_stat) {
            for (int j = 0; j < n_stat_po; ++j) {
              bs += xs[j] * po_d[stat_po_cidx[static_cast<size_t>(j)]];
            }
          } else {
            for (int j = 0; j < n_stat_po; ++j) {
              if (!stat_po_skip[static_cast<size_t>(j)]) {
                bs += xs[j] * po_d[stat_po_cidx[static_cast<size_t>(j)]];
              }
            }
            if (rcs_stat.size() == 1) {
              const RcsStatSpec& sp = rcs_stat[0];
              if (sp.basis_type == 1) {
                ns_stat_ctx[0].eval(sp.x[u], nl_buf.data());
              } else {
                eval_rcspline_nl(
                  sp.x[u], rcs_stat_kd_ptr[0], sp.nk,
                  rcs_stat_inv_kd[0], rcs_stat_inv_gap[0], nl_buf.data()
                );
              }
              for (size_t m = 0; m < sp.basis_j.size(); ++m) {
                double val = nl_buf[static_cast<size_t>(sp.basis_j[m])];
                const int mult_s = sp.mult_stat_idx[m];
                if (mult_s >= 0) {
                  val *= xs[mult_s];
                }
                const int ic = sp.po_init_idx[m];
                if (ic >= 0) {
                  ip += val * po_d[ic];
                }
                const int sc = sp.po_stat_idx[m];
                if (sc >= 0) {
                  bs += val * po_d[stat_po_cidx[static_cast<size_t>(sc)]];
                  if (stat_cur != nullptr) {
                    stat_cur[sc] = val;
                  }
                }
              }
            } else {
              // Multiple static splines: evaluate all bases and update direct
              // columns first, then interactions reading updated `stat_cur`.
              const size_t stride = static_cast<size_t>(std::max(1, max_rcs_nl));
              for (size_t rs = 0; rs < rcs_stat.size(); ++rs) {
                const RcsStatSpec& sp = rcs_stat[rs];
                double* dst_nl = stat_nl_buf.data() + rs * stride;
                if (sp.basis_type == 1) {
                  ns_stat_ctx[rs].eval(sp.x[u], dst_nl);
                } else {
                  eval_rcspline_nl(
                    sp.x[u], rcs_stat_kd_ptr[rs], sp.nk,
                    rcs_stat_inv_kd[rs], rcs_stat_inv_gap[rs], dst_nl
                  );
                }
                for (size_t m = 0; m < sp.basis_j.size(); ++m) {
                  if (sp.mult_stat_idx[m] >= 0) continue;
                  const double val = dst_nl[static_cast<size_t>(sp.basis_j[m])];
                  const int ic = sp.po_init_idx[m];
                  if (ic >= 0) ip += val * po_d[ic];
                  const int sc = sp.po_stat_idx[m];
                  if (sc >= 0) {
                    bs += val * po_d[stat_po_cidx[static_cast<size_t>(sc)]];
                    if (stat_cur != nullptr) stat_cur[sc] = val;
                  }
                }
              }
              const double* mult_src = (stat_cur != nullptr) ? stat_cur : xs;
              for (size_t rs = 0; rs < rcs_stat.size(); ++rs) {
                const RcsStatSpec& sp = rcs_stat[rs];
                const double* src_nl = stat_nl_buf.data() + rs * stride;
                for (size_t m = 0; m < sp.basis_j.size(); ++m) {
                  const int mult_s = sp.mult_stat_idx[m];
                  if (mult_s < 0) continue;
                  const double val = src_nl[static_cast<size_t>(sp.basis_j[m])] * mult_src[mult_s];
                  const int ic = sp.po_init_idx[m];
                  if (ic >= 0) ip += val * po_d[ic];
                  const int sc = sp.po_stat_idx[m];
                  if (sc >= 0) {
                    bs += val * po_d[stat_po_cidx[static_cast<size_t>(sc)]];
                    if (stat_cur != nullptr) stat_cur[sc] = val;
                  }
                }
              }
            }
          }
        }

        if (n_po > 0 && has_rcs_time) {
          const double* xs_time = (stat_cur != nullptr)
            ? stat_cur
            : ((n_stat_po > 0)
                ? (stat_po_rm.data() + static_cast<size_t>(u) * n_stat_po)
                : nullptr);
          for (size_t rt = 0; rt < rcs_time.size(); ++rt) {
            const RcsTimeSpec& sp = rcs_time[rt];
            const double* nl0 = init_time_nl.data() + rt * static_cast<size_t>(std::max(1, max_rcs_nl));
            for (size_t m = 0; m < sp.basis_j.size(); ++m) {
              const int ic = sp.po_init_idx[m];
              if (ic < 0) continue;
              double v = nl0[sp.basis_j[m]];
              const int ms = sp.mult_stat_idx[m];
              if (ms >= 0) v *= xs_time[ms];
              ip += v * po_d[ic];
            }
          }
        }

        init_po_out = ip;
        b_stat_out = bs;
      };

      const double* w_col = nullptr;
      if (output_mode == 0) {
        w_col = row_w_ptr + (weights_per_draw ? static_cast<R_xlen_t>(d) * U : 0);
        std::fill(group_acc.begin(), group_acc.end(), 0.0);
      } else if (output_mode == 2) {
        w_col = row_w_ptr + (weights_per_draw ? static_cast<R_xlen_t>(d) * U_base : 0);
        std::fill(group_acc.begin(), group_acc.end(), 0.0);
      }

      int earliest_err_visit = T;
      int earliest_cross_visit = T;
      int cross_prof_count = 0;
      double cross_min_prob = 0.0;

      const bool monotone_po_safe = (
        po_cutpoints_monotone &&
        all_cut_safe &&
        all_visits_a_safe &&
        !has_npo &&
        !has_gen_vis &&
        !has_gen_bp &&
        T >= 2
      );
      const bool can_fast_pure = (monotone_po_safe && !has_bilin_vis && !has_bilin_prev);
      const bool can_fast_bvis = (monotone_po_safe && has_bilin_vis && !has_bilin_prev);
      const bool can_fast_bprev = (monotone_po_safe && !has_bilin_vis && has_bilin_prev);
      const bool can_fast_tile4 = (can_fast_pure || can_fast_bvis || can_fast_bprev);

      bool draw_share_arms = false;
      constexpr double kArmDeltaCap = 50.0;
      constexpr double kBaseShareLimit = kExpSplitLimitFast - kArmDeltaCap;
      if (can_share_arm_exp && can_fast_tile4) {
        draw_share_arms = true;
        arm_e_init[0] = 1.0;
        arm_e_stat[0] = 1.0;
        for (int cf = 1; cf < n_cf; ++cf) {
          double d_init = 0.0;
          for (const auto& e : arm_dx_init[static_cast<size_t>(cf)]) {
            d_init += e.dx * po_d[e.col];
          }
          double d_stat = 0.0;
          for (const auto& e : arm_dx_stat[static_cast<size_t>(cf)]) {
            d_stat += e.dx * po_d[stat_po_cidx[static_cast<size_t>(e.col)]];
          }
          if (!std::isfinite(d_init) || std::abs(d_init) > kArmDeltaCap ||
              !std::isfinite(d_stat) || std::abs(d_stat) > kArmDeltaCap) {
            draw_share_arms = false;
            break;
          }
          arm_e_init[static_cast<size_t>(cf)] = std::exp(-d_init);
          arm_e_stat[static_cast<size_t>(cf)] = std::exp(-d_stat);
        }
      }

      // Helper: run scalar path for a single profile `u`, writing to callback
      // on_visit(t, cur_prob.data()). Returns false if aborted on error/crossing.
      auto run_scalar_profile = [&](const int u, auto&& on_visit) -> bool {
        const int visit_limit = std::min(earliest_err_visit, earliest_cross_visit);

        double init_po = 0.0;
        double b_stat_po = 0.0;
        double* stat_ptr = (has_bilin_vis || has_bilin_prev) ? stat_u_buf.data() : nullptr;
        eval_profile_static(u, init_po, b_stat_po, stat_ptr);

        const int im = has_mix_start ? u_to_miss[static_cast<size_t>(u)] : -1;
        if (im < 0) {
          if (!has_npo) {
            if (all_cut_safe && std::isfinite(init_po) &&
                std::abs(init_po) <= kExpSplitLimitFast) {
              const double es = std::exp(-init_po);
              for (int k = 0; k < M; ++k) {
                cum[static_cast<size_t>(k)] =
                  1.0 / (1.0 + e_cut[static_cast<size_t>(k)] * es);
              }
            } else {
              for (int k = 0; k < M; ++k) {
                cum[static_cast<size_t>(k)] = stable_logistic_fast(cut_d[k] + init_po);
              }
            }
          } else {
            const double* xu_npo = init_npo_rm.data() + static_cast<size_t>(u) * n_npo;
            for (int k = 0; k < M; ++k) {
              double eta = cut_d[k] + init_po;
              for (int c = 0; c < n_npo; ++c) {
                eta += xu_npo[c] * npo_d[static_cast<R_xlen_t>(c) * M + k];
              }
              cum[static_cast<size_t>(k)] = stable_logistic_fast(eta);
            }
          }

          bool any_nan_cum0 = false;
          for (int k = 0; k < M; ++k) {
            if (ISNAN(cum[static_cast<size_t>(k)])) {
              any_nan_cum0 = true;
              break;
            }
          }
          double total0 = 0.0;
          const double min_p0 = any_nan_cum0
            ? 0.0
            : cumulative_to_categories_fast(cum.data(), cur_prob.data(), K, total0);
          if (any_nan_cum0 || !std::isfinite(total0) || total0 <= 0.0) {
            if (0 < earliest_err_visit) earliest_err_visit = 0;
            return false;
          }
          if (min_p0 < -kCrossedToleranceFast) {
            if (0 < earliest_cross_visit) {
              earliest_cross_visit = 0;
              cross_prof_count = prof_cnt_ptr[u];
              cross_min_prob = min_p0;
            } else if (0 == earliest_cross_visit) {
              cross_prof_count += prof_cnt_ptr[u];
              if (min_p0 < cross_min_prob) cross_min_prob = min_p0;
            }
            return false;
          }
          const double inv_total0 = 1.0 / total0;
          for (int k = 0; k < K; ++k) cur_prob[static_cast<size_t>(k)] *= inv_total0;
        } else {
          // Zero-expansion t = 0 mixture over S_mix candidate starting states.
          double init_rcs_delta = 0.0;
          if ((has_rcs_stat || has_rcs_time) && n_po > 0) {
            const double* xu_base = init_po_rm.data() + static_cast<size_t>(u) * n_po;
            double base_nonskip = 0.0;
            for (int c = 0; c < n_po; ++c) {
              if (!init_po_skip[static_cast<size_t>(c)]) base_nonskip += xu_base[c] * po_d[c];
            }
            init_rcs_delta = init_po - base_nonskip;
          }
          std::fill(cur_prob.begin(), cur_prob.end(), 0.0);
          const double* pw = p0_ptr +
            (p0_per_draw ? static_cast<R_xlen_t>(d) * S_mix * U_miss : 0) +
            static_cast<R_xlen_t>(im) * S_mix;
          bool any_cross_mix = false;
          double min_cross_mix = 0.0;
          for (int s = 0; s < S_mix; ++s) {
            const double ws = pw[s];
            if (!std::isfinite(ws)) {
              if (0 < earliest_err_visit) earliest_err_visit = 0;
              return false;
            }
            if (ws == 0.0) continue;
            const size_t rmix = static_cast<size_t>(im) * S_mix + s;
            double init_po_s = init_rcs_delta;
            if (n_po > 0) {
              const double* xms = init_po_mix_rm.data() + rmix * n_po;
              if (!has_rcs_stat && !has_rcs_time) {
                for (int c = 0; c < n_po; ++c) init_po_s += xms[c] * po_d[c];
              } else {
                for (int c = 0; c < n_po; ++c) {
                  if (!init_po_skip[static_cast<size_t>(c)]) init_po_s += xms[c] * po_d[c];
                }
              }
            }
            if (!has_npo) {
              if (all_cut_safe && std::isfinite(init_po_s) &&
                  std::abs(init_po_s) <= kExpSplitLimitFast) {
                const double es = std::exp(-init_po_s);
                for (int k = 0; k < M; ++k) {
                  cum[static_cast<size_t>(k)] =
                    1.0 / (1.0 + e_cut[static_cast<size_t>(k)] * es);
                }
              } else {
                for (int k = 0; k < M; ++k) {
                  cum[static_cast<size_t>(k)] = stable_logistic_fast(cut_d[k] + init_po_s);
                }
              }
            } else {
              const double* xms_npo = init_npo_mix_rm.data() + rmix * n_npo;
              for (int k = 0; k < M; ++k) {
                double eta = cut_d[k] + init_po_s;
                for (int c = 0; c < n_npo; ++c) {
                  eta += xms_npo[c] * npo_d[static_cast<R_xlen_t>(c) * M + k];
                }
                cum[static_cast<size_t>(k)] = stable_logistic_fast(eta);
              }
            }
            bool any_nan_s = false;
            for (int k = 0; k < M; ++k) {
              if (ISNAN(cum[static_cast<size_t>(k)])) { any_nan_s = true; break; }
            }
            double total_s = 0.0;
            const double min_p_s = any_nan_s
              ? 0.0
              : cumulative_to_categories_fast(cum.data(), cat_prob.data(), K, total_s);
            if (any_nan_s || !std::isfinite(total_s) || total_s <= 0.0) {
              if (0 < earliest_err_visit) earliest_err_visit = 0;
              return false;
            }
            if (min_p_s < -kCrossedToleranceFast) {
              if (!any_cross_mix || min_p_s < min_cross_mix) min_cross_mix = min_p_s;
              any_cross_mix = true;
              continue;
            }
            const double scale_s = ws / total_s;
            for (int k = 0; k < K; ++k) cur_prob[static_cast<size_t>(k)] += cat_prob[static_cast<size_t>(k)] * scale_s;
          }
          if (any_cross_mix) {
            if (0 < earliest_cross_visit) {
              earliest_cross_visit = 0;
              cross_prof_count = prof_cnt_ptr[u];
              cross_min_prob = min_cross_mix;
            } else if (0 == earliest_cross_visit) {
              cross_prof_count += prof_cnt_ptr[u];
              if (min_cross_mix < cross_min_prob) cross_min_prob = min_cross_mix;
            }
            return false;
          }
        }
        on_visit(0, cur_prob.data());

        if (T < 2 || visit_limit < 1) {
          return true;
        }

        bool b_stat_scalar_safe = false;
        double eb_stat_scalar = 0.0;
        bool b_stat_vec_safe = false;
        if (!has_npo_orig) {
          if (!has_bilin_vis && !has_gen_vis && !has_bilin_prev && !has_gen_bp) {
            b_stat_scalar_safe = std::isfinite(b_stat_po) &&
              std::abs(b_stat_po) <= kExpSplitLimitFast;
            if (b_stat_scalar_safe) eb_stat_scalar = std::exp(-b_stat_po);
          }
        } else {
          const double* xu_npo = (n_stat_npo > 0)
            ? (stat_npo_rm.data() + static_cast<size_t>(u) * n_stat_npo)
            : nullptr;
          b_stat_vec_safe = true;
          for (int k = 0; k < M; ++k) {
            double bk = b_stat_po;
            for (int j = 0; j < n_stat_npo; ++j) {
              bk += xu_npo[j] * npo_d[static_cast<R_xlen_t>(stat_npo_cidx[static_cast<size_t>(j)]) * M + k];
            }
            b_stat_vec[static_cast<size_t>(k)] = bk;
            if (!has_bilin_vis && !has_gen_vis && !has_bilin_prev && !has_gen_bp) {
              if (std::isfinite(bk) && std::abs(bk) <= kExpSplitLimitFast) {
                eb_stat_vec[static_cast<size_t>(k)] = std::exp(-bk);
              } else {
                eb_stat_vec[static_cast<size_t>(k)] = 0.0;
                b_stat_vec_safe = false;
              }
            }
          }
        }

        const int max_t = std::min(T - 1, visit_limit);
        for (int t = 1; t <= max_t; ++t) {
          const int tv = t - 1;
          std::fill(nxt_prob.begin(), nxt_prob.end(), 0.0);
          for (int a_i = 0; a_i < n_abs; ++a_i) {
            const int st = absorb_0[static_cast<size_t>(a_i)];
            nxt_prob[static_cast<size_t>(st)] = cur_prob[static_cast<size_t>(st)];
          }

          double b_vis_po = 0.0;
          if (has_bilin_vis) {
            const double* ev = eff_vis.data() + static_cast<size_t>(tv) * n_stat_po;
            for (int s = 0; s < n_stat_po; ++s) {
              b_vis_po += stat_u_buf[static_cast<size_t>(s)] * ev[s];
            }
          }
          if (n_vis_po > 0) {
            const double* xv = vis_po_rm.data() + (static_cast<size_t>(tv) * U + u) * n_vis_po;
            for (int j = 0; j < n_vis_po; ++j) {
              b_vis_po += xv[j] * po_d[vis_po_cidx[static_cast<size_t>(j)]];
            }
          }
          const double b_orig_po = b_stat_po + b_vis_po;

          bool b_scalar_safe = false;
          double eb_scalar = 0.0;
          bool b_vec_safe = false;
          const double* eb_vec_ptr = nullptr;
          const double* b_vec_ptr = nullptr;

          if (!has_npo_orig && !has_bilin_prev && !has_gen_bp) {
            if (!has_bilin_vis && !has_gen_vis) {
              b_scalar_safe = b_stat_scalar_safe;
              eb_scalar = eb_stat_scalar;
            } else {
              b_scalar_safe = std::isfinite(b_orig_po) &&
                std::abs(b_orig_po) <= kExpSplitLimitFast;
              if (b_scalar_safe) eb_scalar = std::exp(-b_orig_po);
            }
          } else if (has_npo_orig) {
            if (!has_bilin_vis && !has_gen_vis) {
              b_vec_ptr = b_stat_vec.data();
              eb_vec_ptr = eb_stat_vec.data();
              b_vec_safe = b_stat_vec_safe;
            } else {
              const double* xv_npo = (n_vis_npo > 0)
                ? (vis_npo_rm.data() + (static_cast<size_t>(tv) * U + u) * n_vis_npo)
                : nullptr;
              b_vec_safe = true;
              for (int k = 0; k < M; ++k) {
                double bk = b_stat_vec[static_cast<size_t>(k)] + b_vis_po;
                for (int j = 0; j < n_vis_npo; ++j) {
                  bk += xv_npo[j] * npo_d[static_cast<R_xlen_t>(vis_npo_cidx[static_cast<size_t>(j)]) * M + k];
                }
                b_cur_vec[static_cast<size_t>(k)] = bk;
                if (!has_bilin_prev && !has_gen_bp) {
                  if (std::isfinite(bk) && std::abs(bk) <= kExpSplitLimitFast) {
                    eb_cur_vec[static_cast<size_t>(k)] = std::exp(-bk);
                  } else {
                    eb_cur_vec[static_cast<size_t>(k)] = 0.0;
                    b_vec_safe = false;
                  }
                }
              }
              b_vec_ptr = b_cur_vec.data();
              eb_vec_ptr = eb_cur_vec.data();
            }
          }

          const bool a_safe_visit = (visit_a_safe[static_cast<size_t>(tv)] != 0);
          bool u_crossed_visit = false;
          double u_min_prob = 0.0;
          bool u_hard_err = false;

          for (int o = 0; o < O; ++o) {
            const int origin_state = non_absorb_0[static_cast<size_t>(o)];
            const double mass = cur_prob[static_cast<size_t>(origin_state)];

            if (mass == 0.0 && po_cutpoints_monotone && !has_gen_bp && !has_bilin_prev &&
                std::isfinite(b_orig_po) && a_safe_visit) {
              continue;
            }

            const size_t ao_offset = (static_cast<size_t>(tv) * O + o) * M;
            const double* a_row = a_buf.data() + ao_offset;
            const double* ea_row = ea_buf.data() + ao_offset;

            if (!has_bilin_prev && !has_gen_bp && !has_npo_orig) {
              if (po_cutpoints_monotone && a_safe_visit && b_scalar_safe) {
                double prev_c = 1.0;
                for (int k = 0; k < M; ++k) {
                  const double c = 1.0 / (1.0 + ea_row[k] * eb_scalar);
                  nxt_prob[static_cast<size_t>(k)] += mass * (prev_c - c);
                  prev_c = c;
                }
                nxt_prob[static_cast<size_t>(M)] += mass * prev_c;
                continue;
              }
              if (a_safe_visit && b_scalar_safe) {
                for (int k = 0; k < M; ++k) {
                  cum[static_cast<size_t>(k)] = 1.0 / (1.0 + ea_row[k] * eb_scalar);
                }
              } else {
                for (int k = 0; k < M; ++k) {
                  cum[static_cast<size_t>(k)] = stable_logistic_fast(a_row[k] + b_orig_po);
                }
              }
            } else if (!has_bilin_prev && !has_gen_bp && has_npo_orig) {
              if (a_safe_visit && b_vec_safe) {
                for (int k = 0; k < M; ++k) {
                  cum[static_cast<size_t>(k)] = 1.0 / (1.0 + ea_row[k] * eb_vec_ptr[k]);
                }
              } else {
                for (int k = 0; k < M; ++k) {
                  cum[static_cast<size_t>(k)] = stable_logistic_fast(a_row[k] + b_vec_ptr[k]);
                }
              }
            } else {
              double bp_po = 0.0;
              if (has_bilin_prev) {
                const double* ep = eff_prev.data() + static_cast<size_t>(o) * n_stat_po;
                for (int s = 0; s < n_stat_po; ++s) {
                  bp_po += stat_u_buf[static_cast<size_t>(s)] * ep[s];
                }
              }
              const R_xlen_t uo_row = static_cast<R_xlen_t>(o) * U + u;
              if (n_bp_po > 0) {
                const double* xbp = bp_po_rm.data() + static_cast<size_t>(uo_row) * n_bp_po;
                for (int j = 0; j < n_bp_po; ++j) {
                  bp_po += xbp[j] * po_d[bp_po_cidx[static_cast<size_t>(j)]];
                }
              }
              if (n_bp_npo == 0 && !has_npo_orig) {
                const double b_tot = b_orig_po + bp_po;
                if (a_safe_visit && std::isfinite(b_tot) &&
                    std::abs(b_tot) <= kExpSplitLimitFast) {
                  const double eb = std::exp(-b_tot);
                  for (int k = 0; k < M; ++k) {
                    cum[static_cast<size_t>(k)] = 1.0 / (1.0 + ea_row[k] * eb);
                  }
                } else {
                  for (int k = 0; k < M; ++k) {
                    cum[static_cast<size_t>(k)] = stable_logistic_fast(a_row[k] + b_tot);
                  }
                }
              } else {
                const double* xbp_npo = (n_bp_npo > 0)
                  ? (bp_npo_rm.data() + static_cast<size_t>(uo_row) * n_bp_npo)
                  : nullptr;
                for (int k = 0; k < M; ++k) {
                  double eta = a_row[k] + (has_npo_orig ? b_vec_ptr[k] : b_orig_po) + bp_po;
                  for (int j = 0; j < n_bp_npo; ++j) {
                    eta += xbp_npo[j] * npo_d[static_cast<R_xlen_t>(bp_npo_cidx[static_cast<size_t>(j)]) * M + k];
                  }
                  cum[static_cast<size_t>(k)] = stable_logistic_fast(eta);
                }
              }
            }

            bool any_nan_cum = false;
            for (int k = 0; k < M; ++k) {
              if (ISNAN(cum[static_cast<size_t>(k)])) {
                any_nan_cum = true;
                break;
              }
            }
            if (any_nan_cum) {
              u_hard_err = true;
              break;
            }
            double total = 0.0;
            const double min_p =
              cumulative_to_categories_fast(cum.data(), cat_prob.data(), K, total);
            if (min_p < -kCrossedToleranceFast) {
              if (!u_crossed_visit || min_p < u_min_prob) u_min_prob = min_p;
              u_crossed_visit = true;
            }
            if (mass == 0.0) continue;
            if (!std::isfinite(total) || total <= 0.0) {
              u_hard_err = true;
              break;
            }
            const double scale = mass / total;
            for (int k = 0; k < K; ++k) {
              nxt_prob[static_cast<size_t>(k)] += cat_prob[static_cast<size_t>(k)] * scale;
            }
          }

          if (u_hard_err) {
            if (t < earliest_err_visit) earliest_err_visit = t;
            return false;
          }
          if (u_crossed_visit) {
            if (t < earliest_cross_visit) {
              earliest_cross_visit = t;
              cross_prof_count = prof_cnt_ptr[u];
              cross_min_prob = u_min_prob;
            } else if (t == earliest_cross_visit) {
              cross_prof_count += prof_cnt_ptr[u];
              if (u_min_prob < cross_min_prob) cross_min_prob = u_min_prob;
            }
            return false;
          }

          cur_prob.swap(nxt_prob);
          on_visit(t, cur_prob.data());
        }
        return true;
      };

      // Helper: try running a 4-patient vectorized tile for profiles u4[0..3],
      // invoking on_visit4(t, cur4.data()). Returns false if any patient falls
      // outside |eta| <= 300 (caller falls back to scalar path for those 4).
      auto try_run_tile4 = [&](const int u4[4], auto&& on_visit4) -> bool {
        int im4[4] = {-1, -1, -1, -1};
        bool any_mix4 = false;
        if (has_mix_start) {
          for (int p = 0; p < 4; ++p) {
            im4[p] = u_to_miss[static_cast<size_t>(u4[p])];
            if (im4[p] >= 0) any_mix4 = true;
          }
          if (any_mix4 && (has_rcs_stat || has_rcs_time)) {
            return false;
          }
        }
        alignas(16) double init_po4[4];
        alignas(16) double b4[4];
        for (int p = 0; p < 4; ++p) {
          double* sd = (can_fast_bvis || can_fast_bprev)
            ? (stat4_buf.data() + static_cast<size_t>(p) * n_stat_po)
            : nullptr;
          eval_profile_static(u4[p], init_po4[p], b4[p], sd);
          if (!std::isfinite(b4[p]) || std::abs(b4[p]) > kExpSplitLimitFast) {
            return false;
          }
          if (im4[p] < 0 && (!std::isfinite(init_po4[p]) || std::abs(init_po4[p]) > kExpSplitLimitFast)) {
            return false;
          }
        }

        if (can_fast_bprev) {
          for (int o = 0; o < O; ++o) {
            const double* ep = eff_prev.data() + static_cast<size_t>(o) * n_stat_po;
            for (int p = 0; p < 4; ++p) {
              const double* sd = stat4_buf.data() + static_cast<size_t>(p) * n_stat_po;
              double bp = b4[p];
              for (int s = 0; s < n_stat_po; ++s) bp += sd[s] * ep[s];
              if (!std::isfinite(bp) || std::abs(bp) > kExpSplitLimitFast) {
                return false;
              }
              eb4_o[static_cast<size_t>(o) * 4 + p] = std::exp(-bp);
            }
          }
        } else if (can_fast_bvis) {
          // Verify visit-varying sums stay within |eta| <= 300 before mutating output.
          for (int tv = 0; tv < n_trans; ++tv) {
            const double* ev = eff_vis.data() + static_cast<size_t>(tv) * n_stat_po;
            for (int p = 0; p < 4; ++p) {
              const double* sd = stat4_buf.data() + static_cast<size_t>(p) * n_stat_po;
              double bv = b4[p];
              for (int s = 0; s < n_stat_po; ++s) bv += sd[s] * ev[s];
              if (!std::isfinite(bv) || std::abs(bv) > kExpSplitLimitFast) {
                return false;
              }
            }
          }
        }

        alignas(16) double es4[4];
        alignas(16) double eb4[4];
        for (int p = 0; p < 4; ++p) {
          es4[p] = (im4[p] < 0) ? std::exp(-init_po4[p]) : 1.0;
          eb4[p] = can_fast_pure ? std::exp(-b4[p]) : 1.0;
        }

        // Visit t = 0.
        if (!any_mix4) {
          alignas(16) double prev_c4[4] = {1.0, 1.0, 1.0, 1.0};
          for (int k = 0; k < M; ++k) {
            const double ec = e_cut[static_cast<size_t>(k)];
            double* cur_k = cur4.data() + static_cast<size_t>(k) * 4;
            for (int p = 0; p < 4; ++p) {
              const double c = 1.0 / (1.0 + ec * es4[p]);
              cur_k[p] = prev_c4[p] - c;
              prev_c4[p] = c;
            }
          }
          {
            double* cur_m = cur4.data() + static_cast<size_t>(M) * 4;
            for (int p = 0; p < 4; ++p) cur_m[p] = prev_c4[p];
          }
        } else {
          // Verify all mixed-start rows stay within |eta| <= 300 before writing.
          for (int p = 0; p < 4; ++p) {
            if (im4[p] < 0) continue;
            const double* pw = p0_ptr +
              (p0_per_draw ? static_cast<R_xlen_t>(d) * S_mix * U_miss : 0) +
              static_cast<R_xlen_t>(im4[p]) * S_mix;
            for (int s = 0; s < S_mix; ++s) {
              if (!std::isfinite(pw[s])) return false;
              if (pw[s] == 0.0) continue;
              const size_t rmix = static_cast<size_t>(im4[p]) * S_mix + s;
              double ip_s = 0.0;
              if (n_po > 0) {
                const double* xms = init_po_mix_rm.data() + rmix * n_po;
                for (int c = 0; c < n_po; ++c) ip_s += xms[c] * po_d[c];
              }
              if (!std::isfinite(ip_s) || std::abs(ip_s) > kExpSplitLimitFast) return false;
            }
          }
          std::fill(cur4.begin(), cur4.end(), 0.0);
          for (int p = 0; p < 4; ++p) {
            if (im4[p] < 0) {
              double prev_c = 1.0;
              for (int k = 0; k < M; ++k) {
                const double c = 1.0 / (1.0 + e_cut[static_cast<size_t>(k)] * es4[p]);
                cur4[static_cast<size_t>(k) * 4 + p] = prev_c - c;
                prev_c = c;
              }
              cur4[static_cast<size_t>(M) * 4 + p] = prev_c;
            } else {
              const double* pw = p0_ptr +
                (p0_per_draw ? static_cast<R_xlen_t>(d) * S_mix * U_miss : 0) +
                static_cast<R_xlen_t>(im4[p]) * S_mix;
              for (int s = 0; s < S_mix; ++s) {
                const double ws = pw[s];
                if (ws == 0.0) continue;
                const size_t rmix = static_cast<size_t>(im4[p]) * S_mix + s;
                double ip_s = 0.0;
                if (n_po > 0) {
                  const double* xms = init_po_mix_rm.data() + rmix * n_po;
                  for (int c = 0; c < n_po; ++c) ip_s += xms[c] * po_d[c];
                }
                const double es_s = std::exp(-ip_s);
                double prev_c = 1.0;
                for (int k = 0; k < M; ++k) {
                  const double c = 1.0 / (1.0 + e_cut[static_cast<size_t>(k)] * es_s);
                  cur4[static_cast<size_t>(k) * 4 + p] += ws * (prev_c - c);
                  prev_c = c;
                }
                cur4[static_cast<size_t>(M) * 4 + p] += ws * prev_c;
              }
            }
          }
        }
        on_visit4(0, cur4.data());

        // Visits t = 1..T-1.
        for (int t = 1; t < T; ++t) {
          const int tv = t - 1;
          double* __restrict nxt_p = nxt4.data();
          const double* __restrict cur_p = cur4.data();
          std::memset(nxt_p, 0, static_cast<size_t>(K) * 4 * sizeof(double));
          for (int a_i = 0; a_i < n_abs; ++a_i) {
            const int st = absorb_0[static_cast<size_t>(a_i)];
            const double* src = cur_p + static_cast<size_t>(st) * 4;
            double* dst = nxt_p + static_cast<size_t>(st) * 4;
            dst[0] = src[0];
            dst[1] = src[1];
            dst[2] = src[2];
            dst[3] = src[3];
          }

          if (can_fast_bvis) {
            const double* ev = eff_vis.data() + static_cast<size_t>(tv) * n_stat_po;
            for (int p = 0; p < 4; ++p) {
              const double* sd = stat4_buf.data() + static_cast<size_t>(p) * n_stat_po;
              double bv = b4[p];
              for (int s = 0; s < n_stat_po; ++s) bv += sd[s] * ev[s];
              eb4[p] = std::exp(-bv);
            }
          }

          for (int o = 0; o < O; ++o) {
            const int origin_state = non_absorb_0[static_cast<size_t>(o)];
            const double* m4 = cur_p + static_cast<size_t>(origin_state) * 4;
            const double m0 = m4[0], m1 = m4[1], m2 = m4[2], m3 = m4[3];
            if (m0 == 0.0 && m1 == 0.0 && m2 == 0.0 && m3 == 0.0) {
              continue;
            }
            const double* __restrict ea_row =
              ea_buf.data() + (static_cast<size_t>(tv) * O + o) * M;
            const double* eb_use = can_fast_bprev
              ? (eb4_o.data() + static_cast<size_t>(o) * 4)
              : eb4;
            const double eb0 = eb_use[0], eb1 = eb_use[1], eb2 = eb_use[2], eb3 = eb_use[3];
            double prev0 = 1.0, prev1 = 1.0, prev2 = 1.0, prev3 = 1.0;
            for (int k = 0; k < M; ++k) {
              const double ea_k = ea_row[k];
              double* __restrict nxt_k = nxt_p + static_cast<size_t>(k) * 4;
              const double c0 = 1.0 / (1.0 + ea_k * eb0);
              const double c1 = 1.0 / (1.0 + ea_k * eb1);
              const double c2 = 1.0 / (1.0 + ea_k * eb2);
              const double c3 = 1.0 / (1.0 + ea_k * eb3);
              nxt_k[0] += m0 * (prev0 - c0);
              nxt_k[1] += m1 * (prev1 - c1);
              nxt_k[2] += m2 * (prev2 - c2);
              nxt_k[3] += m3 * (prev3 - c3);
              prev0 = c0;
              prev1 = c1;
              prev2 = c2;
              prev3 = c3;
            }
            double* __restrict nxt_m = nxt_p + static_cast<size_t>(M) * 4;
            nxt_m[0] += m0 * prev0;
            nxt_m[1] += m1 * prev1;
            nxt_m[2] += m2 * prev2;
            nxt_m[3] += m3 * prev3;
          }

          cur4.swap(nxt4);
          on_visit4(t, cur4.data());
        }
        return true;
      };

      // Shared-arm 4-patient vectorized tile: computes `exp(-b_i)` ONCE per base
      // profile across counterfactual arms and scales by `exp(-delta_arm)`,
      // halving patient `exp()` calls across pure PO, `bvis`, and `bprev`.
      auto try_run_tile4_shared_arms = [&](const int ub4[4], auto&& on_arm_visit4) -> bool {
        alignas(16) double init_po0[4];
        alignas(16) double b0[4];
        for (int p = 0; p < 4; ++p) {
          double* sd = (can_fast_bvis || can_fast_bprev)
            ? (stat4_buf.data() + static_cast<size_t>(p) * n_stat_po)
            : nullptr;
          eval_profile_static(ub4[p], init_po0[p], b0[p], sd);
          if (!std::isfinite(init_po0[p]) || std::abs(init_po0[p]) > kBaseShareLimit ||
              !std::isfinite(b0[p]) || std::abs(b0[p]) > kBaseShareLimit) {
            return false;
          }
        }

        if (can_fast_bprev) {
          for (int o = 0; o < O; ++o) {
            const double* ep = eff_prev.data() + static_cast<size_t>(o) * n_stat_po;
            for (int p = 0; p < 4; ++p) {
              const double* sd = stat4_buf.data() + static_cast<size_t>(p) * n_stat_po;
              double bp = b0[p];
              for (int s = 0; s < n_stat_po; ++s) bp += sd[s] * ep[s];
              if (!std::isfinite(bp) || std::abs(bp) > kBaseShareLimit) {
                return false;
              }
              eb4_o[static_cast<size_t>(o) * 4 + p] = std::exp(-bp);
            }
          }
        } else if (can_fast_bvis) {
          for (int tv = 0; tv < n_trans; ++tv) {
            const double* ev = eff_vis.data() + static_cast<size_t>(tv) * n_stat_po;
            for (int p = 0; p < 4; ++p) {
              const double* sd = stat4_buf.data() + static_cast<size_t>(p) * n_stat_po;
              double bv = b0[p];
              for (int s = 0; s < n_stat_po; ++s) bv += sd[s] * ev[s];
              if (!std::isfinite(bv) || std::abs(bv) > kBaseShareLimit) {
                return false;
              }
              eb4_vis[static_cast<size_t>(tv) * 4 + p] = std::exp(-bv);
            }
          }
        }

        alignas(16) double es0[4];
        alignas(16) double eb0_pure[4];
        for (int p = 0; p < 4; ++p) {
          es0[p] = std::exp(-init_po0[p]);
          eb0_pure[p] = can_fast_pure ? std::exp(-b0[p]) : 1.0;
        }

        for (int cf = 0; cf < n_cf; ++cf) {
          const double edi = arm_e_init[static_cast<size_t>(cf)];
          const double eds = arm_e_stat[static_cast<size_t>(cf)];
          const double es_c0 = es0[0] * edi;
          const double es_c1 = es0[1] * edi;
          const double es_c2 = es0[2] * edi;
          const double es_c3 = es0[3] * edi;

          // Visit t = 0.
          double prev0 = 1.0, prev1 = 1.0, prev2 = 1.0, prev3 = 1.0;
          for (int k = 0; k < M; ++k) {
            const double ec = e_cut[static_cast<size_t>(k)];
            double* __restrict cur_k = cur4.data() + static_cast<size_t>(k) * 4;
            const double c0 = 1.0 / (1.0 + ec * es_c0);
            const double c1 = 1.0 / (1.0 + ec * es_c1);
            const double c2 = 1.0 / (1.0 + ec * es_c2);
            const double c3 = 1.0 / (1.0 + ec * es_c3);
            cur_k[0] = prev0 - c0;
            cur_k[1] = prev1 - c1;
            cur_k[2] = prev2 - c2;
            cur_k[3] = prev3 - c3;
            prev0 = c0; prev1 = c1; prev2 = c2; prev3 = c3;
          }
          {
            double* __restrict cur_m = cur4.data() + static_cast<size_t>(M) * 4;
            cur_m[0] = prev0; cur_m[1] = prev1; cur_m[2] = prev2; cur_m[3] = prev3;
          }
          on_arm_visit4(cf, 0, cur4.data());

          const double eb_p0 = eb0_pure[0] * eds;
          const double eb_p1 = eb0_pure[1] * eds;
          const double eb_p2 = eb0_pure[2] * eds;
          const double eb_p3 = eb0_pure[3] * eds;

          for (int t = 1; t < T; ++t) {
            const int tv = t - 1;
            double* __restrict nxt_p = nxt4.data();
            const double* __restrict cur_p = cur4.data();
            std::memset(nxt_p, 0, static_cast<size_t>(K) * 4 * sizeof(double));
            for (int a_i = 0; a_i < n_abs; ++a_i) {
              const int st = absorb_0[static_cast<size_t>(a_i)];
              const double* src = cur_p + static_cast<size_t>(st) * 4;
              double* dst = nxt_p + static_cast<size_t>(st) * 4;
              dst[0] = src[0]; dst[1] = src[1]; dst[2] = src[2]; dst[3] = src[3];
            }

            double eb_v0 = eb_p0, eb_v1 = eb_p1, eb_v2 = eb_p2, eb_v3 = eb_p3;
            if (can_fast_bvis) {
              const double* ev4 = eb4_vis.data() + static_cast<size_t>(tv) * 4;
              eb_v0 = ev4[0] * eds;
              eb_v1 = ev4[1] * eds;
              eb_v2 = ev4[2] * eds;
              eb_v3 = ev4[3] * eds;
            }

            for (int o = 0; o < O; ++o) {
              const int origin_state = non_absorb_0[static_cast<size_t>(o)];
              const double* m4 = cur_p + static_cast<size_t>(origin_state) * 4;
              const double m0 = m4[0], m1 = m4[1], m2 = m4[2], m3 = m4[3];
              if (m0 == 0.0 && m1 == 0.0 && m2 == 0.0 && m3 == 0.0) {
                continue;
              }
              const double* __restrict ea_row =
                ea_buf.data() + (static_cast<size_t>(tv) * O + o) * M;
              double eb0 = eb_v0, eb1 = eb_v1, eb2 = eb_v2, eb3 = eb_v3;
              if (can_fast_bprev) {
                const double* eo4 = eb4_o.data() + static_cast<size_t>(o) * 4;
                eb0 = eo4[0] * eds;
                eb1 = eo4[1] * eds;
                eb2 = eo4[2] * eds;
                eb3 = eo4[3] * eds;
              }
              double p0 = 1.0, p1 = 1.0, p2 = 1.0, p3 = 1.0;
              for (int k = 0; k < M; ++k) {
                const double ea_k = ea_row[k];
                double* __restrict nxt_k = nxt_p + static_cast<size_t>(k) * 4;
                const double c0 = 1.0 / (1.0 + ea_k * eb0);
                const double c1 = 1.0 / (1.0 + ea_k * eb1);
                const double c2 = 1.0 / (1.0 + ea_k * eb2);
                const double c3 = 1.0 / (1.0 + ea_k * eb3);
                nxt_k[0] += m0 * (p0 - c0);
                nxt_k[1] += m1 * (p1 - c1);
                nxt_k[2] += m2 * (p2 - c2);
                nxt_k[3] += m3 * (p3 - c3);
                p0 = c0; p1 = c1; p2 = c2; p3 = c3;
              }
              double* __restrict nxt_m = nxt_p + static_cast<size_t>(M) * 4;
              nxt_m[0] += m0 * p0;
              nxt_m[1] += m1 * p1;
              nxt_m[2] += m2 * p2;
              nxt_m[3] += m3 * p3;
            }

            cur4.swap(nxt4);
            on_arm_visit4(cf, t, cur4.data());
          }
        }
        return true;
      };

      // --- Dispatch by output_mode ---
      if (output_mode == 0 || output_mode == 1) {
        if (output_mode == 0 && draw_share_arms && arm_u_base >= 4) {
          active_list.clear();
          for (int ub = 0; ub < arm_u_base; ++ub) {
            bool any_nz = false;
            for (int cf = 0; cf < n_cf; ++cf) {
              if (w_col[cf * arm_u_base + ub] != 0.0) {
                any_nz = true;
                break;
              }
            }
            if (any_nz) active_list.push_back(ub);
          }
          const int n_act_b = static_cast<int>(active_list.size());
          int idx = 0;
          while (idx < n_act_b) {
            if (idx + 4 <= n_act_b &&
                earliest_err_visit == T && earliest_cross_visit == T) {
              const int ub4[4] = {
                active_list[static_cast<size_t>(idx)],
                active_list[static_cast<size_t>(idx + 1)],
                active_list[static_cast<size_t>(idx + 2)],
                active_list[static_cast<size_t>(idx + 3)]
              };
              const bool ok4 = try_run_tile4_shared_arms(
                ub4,
                [&](const int cf, const int t, const double* c4) {
                  const int off = cf * arm_u_base;
                  const int g0 = row_grp_ptr[off + ub4[0]] - 1;
                  const int g1 = row_grp_ptr[off + ub4[1]] - 1;
                  const int g2 = row_grp_ptr[off + ub4[2]] - 1;
                  const int g3 = row_grp_ptr[off + ub4[3]] - 1;
                  const double w0 = w_col[off + ub4[0]];
                  const double w1 = w_col[off + ub4[1]];
                  const double w2 = w_col[off + ub4[2]];
                  const double w3 = w_col[off + ub4[3]];
                  for (int k = 0; k < K; ++k) {
                    const double* ck = c4 + static_cast<size_t>(k) * 4;
                    const size_t tk_base =
                      static_cast<size_t>(G) * (static_cast<size_t>(t) + static_cast<size_t>(T) * k);
                    group_acc[static_cast<size_t>(g0) + tk_base] += ck[0] * w0;
                    group_acc[static_cast<size_t>(g1) + tk_base] += ck[1] * w1;
                    group_acc[static_cast<size_t>(g2) + tk_base] += ck[2] * w2;
                    group_acc[static_cast<size_t>(g3) + tk_base] += ck[3] * w3;
                  }
                }
              );
              if (ok4) {
                idx += 4;
                continue;
              }
            }
            const int ub = active_list[static_cast<size_t>(idx++)];
            for (int cf = 0; cf < n_cf; ++cf) {
              const int u = cf * arm_u_base + ub;
              const double w = w_col[u];
              if (w == 0.0) continue;
              const int g = row_grp_ptr[u] - 1;
              run_scalar_profile(u, [&](const int t, const double* cp) {
                for (int k = 0; k < K; ++k) {
                  group_acc[static_cast<size_t>(g) +
                    static_cast<size_t>(G) * (static_cast<size_t>(t) + static_cast<size_t>(T) * k)] +=
                    cp[k] * w;
                }
              });
            }
          }
        } else {
        active_list.clear();
        if (output_mode == 0 && monotone_po_safe) {
          for (int u = 0; u < U; ++u) {
            if (w_col[u] != 0.0) active_list.push_back(u);
          }
        } else {
          for (int u = 0; u < U; ++u) active_list.push_back(u);
        }

        const int n_act = static_cast<int>(active_list.size());
        int idx = 0;
        while (idx < n_act) {
          if (can_fast_tile4 && idx + 4 <= n_act &&
              earliest_err_visit == T && earliest_cross_visit == T) {
            const int u4[4] = {
              active_list[static_cast<size_t>(idx)],
              active_list[static_cast<size_t>(idx + 1)],
              active_list[static_cast<size_t>(idx + 2)],
              active_list[static_cast<size_t>(idx + 3)]
            };
            bool ok4 = false;
            if (output_mode == 0) {
              const int g4[4] = {
                row_grp_ptr[u4[0]] - 1, row_grp_ptr[u4[1]] - 1,
                row_grp_ptr[u4[2]] - 1, row_grp_ptr[u4[3]] - 1
              };
              const double wt4[4] = {
                w_col[u4[0]], w_col[u4[1]], w_col[u4[2]], w_col[u4[3]]
              };
              ok4 = try_run_tile4(u4, [&](const int t, const double* c4) {
                for (int k = 0; k < K; ++k) {
                  const double* ck = c4 + static_cast<size_t>(k) * 4;
                  const size_t tk_base =
                    static_cast<size_t>(G) * (static_cast<size_t>(t) + static_cast<size_t>(T) * k);
                  group_acc[static_cast<size_t>(g4[0]) + tk_base] += ck[0] * wt4[0];
                  group_acc[static_cast<size_t>(g4[1]) + tk_base] += ck[1] * wt4[1];
                  group_acc[static_cast<size_t>(g4[2]) + tk_base] += ck[2] * wt4[2];
                  group_acc[static_cast<size_t>(g4[3]) + tk_base] += ck[3] * wt4[3];
                }
              });
            } else {
              ok4 = try_run_tile4(u4, [&](const int t, const double* c4) {
                for (int k = 0; k < K; ++k) {
                  const double* ck = c4 + static_cast<size_t>(k) * 4;
                  const R_xlen_t tk_base =
                    static_cast<R_xlen_t>(U) * (t + static_cast<R_xlen_t>(T) * k);
                  for (int p = 0; p < 4; ++p) {
                    const R_xlen_t col = static_cast<R_xlen_t>(u4[p]) + tk_base;
                    out_ptr[d + static_cast<R_xlen_t>(D) * col] = ck[p];
                  }
                }
              });
            }
            if (ok4) {
              idx += 4;
              continue;
            }
          }

          const int u = active_list[static_cast<size_t>(idx++)];
          if (output_mode == 0) {
            const int g = row_grp_ptr[u] - 1;
            const double w = w_col[u];
            run_scalar_profile(u, [&](const int t, const double* cp) {
              for (int k = 0; k < K; ++k) {
                group_acc[static_cast<size_t>(g) +
                  static_cast<size_t>(G) * (static_cast<size_t>(t) + static_cast<size_t>(T) * k)] +=
                  cp[k] * w;
              }
            });
          } else {
            run_scalar_profile(u, [&](const int t, const double* cp) {
              for (int k = 0; k < K; ++k) {
                const R_xlen_t col = static_cast<R_xlen_t>(u) +
                  static_cast<R_xlen_t>(U) * (t + static_cast<R_xlen_t>(T) * k);
                out_ptr[d + static_cast<R_xlen_t>(D) * col] = cp[k];
              }
            });
          }
        }
        }
      } else {
        // Modes 2 & 3: paired counterfactual time_benefit over U_base profiles.
        active_list.clear();
        if (output_mode == 2 && monotone_po_safe) {
          for (int ub = 0; ub < U_base; ++ub) {
            if (w_col[ub] != 0.0) active_list.push_back(ub);
          }
        } else {
          for (int ub = 0; ub < U_base; ++ub) active_list.push_back(ub);
        }

        auto accumulate_tb_single = [&](const int ub, const double* ps_data) {
          std::fill(tb_vals.begin(), tb_vals.end(), 0.0);
          if (!use_tb_rt) {
            for (int c = 1; c < n_cf; ++c) {
              double tb = 0.0;
              for (int t = 0; t < T; ++t) {
                const double* ref_t = ps_data + static_cast<size_t>(t) * K;
                const double* cmp_t = ps_data + (static_cast<size_t>(c) * T + t) * K;
                tb += ordinal_pairwise_benefit_fast(ref_t, cmp_t, K);
              }
              tb_vals[static_cast<size_t>(c - 1)] = tb;
            }
          } else {
            auto fill_rt = [&](const int cf, const int m, double* dst) {
              std::fill(dst, dst + tb_k_all, 0.0);
              const int l_src = interp_left_0[static_cast<size_t>(m)];
              const int r_src = interp_right_0[static_cast<size_t>(m)];
              const double w_r = interp_w_vec[static_cast<size_t>(m)];
              const double w_l = 1.0 - w_r;
              const int lv = src_visit_0[static_cast<size_t>(l_src)];
              if (lv < 0) {
                const int u_idx = cf * U_base + ub;
                const int st = start_state_0[static_cast<size_t>(u_idx)];
                if (st >= 0) {
                  dst[st] += w_l;
                } else if (has_mix_start) {
                  const int im = u_to_miss[static_cast<size_t>(u_idx)];
                  if (im >= 0) {
                    const double* pw = p0_ptr +
                      (p0_per_draw ? static_cast<R_xlen_t>(d) * S_mix * U_miss : 0) +
                      static_cast<R_xlen_t>(im) * S_mix;
                    for (int s = 0; s < S_mix; ++s) {
                      dst[fitted_pos_0[static_cast<size_t>(start_state_idx_0[static_cast<size_t>(s)])]] += w_l * pw[s];
                    }
                  }
                }
              } else {
                const double* src = ps_data + (static_cast<size_t>(cf) * T + lv) * K;
                for (int k = 0; k < K; ++k) dst[fitted_pos_0[static_cast<size_t>(k)]] += w_l * src[k];
              }
              const int rv = src_visit_0[static_cast<size_t>(r_src)];
              if (rv < 0) {
                const int u_idx = cf * U_base + ub;
                const int st = start_state_0[static_cast<size_t>(u_idx)];
                if (st >= 0) {
                  dst[st] += w_r;
                } else if (has_mix_start) {
                  const int im = u_to_miss[static_cast<size_t>(u_idx)];
                  if (im >= 0) {
                    const double* pw = p0_ptr +
                      (p0_per_draw ? static_cast<R_xlen_t>(d) * S_mix * U_miss : 0) +
                      static_cast<R_xlen_t>(im) * S_mix;
                    for (int s = 0; s < S_mix; ++s) {
                      dst[fitted_pos_0[static_cast<size_t>(start_state_idx_0[static_cast<size_t>(s)])]] += w_r * pw[s];
                    }
                  }
                }
              } else {
                const double* src = ps_data + (static_cast<size_t>(cf) * T + rv) * K;
                for (int k = 0; k < K; ++k) dst[fitted_pos_0[static_cast<size_t>(k)]] += w_r * src[k];
              }
              double sum = 0.0;
              for (int k = 0; k < tb_k_all; ++k) sum += dst[k];
              if (sum > 0.0) {
                const double inv = 1.0 / sum;
                for (int k = 0; k < tb_k_all; ++k) dst[k] *= inv;
              }
            };
            for (int m = 0; m < n_target; ++m) {
              const double tw = trap_w_vec[static_cast<size_t>(m)];
              if (tw == 0.0) continue;
              fill_rt(0, m, p_ref_rt.data());
              for (int c = 1; c < n_cf; ++c) {
                fill_rt(c, m, p_comp_rt.data());
                tb_vals[static_cast<size_t>(c - 1)] +=
                  tw * ordinal_pairwise_benefit_fast(p_ref_rt.data(), p_comp_rt.data(), tb_k_all);
              }
            }
          }
          if (output_mode == 2) {
            const int g = row_grp_ptr[ub] - 1;
            const double w = w_col[ub];
            for (int c = 0; c < n_comp; ++c) {
              group_acc[static_cast<size_t>(g) + static_cast<size_t>(G) * c] +=
                tb_vals[static_cast<size_t>(c)] * w;
            }
          } else {
            for (int c = 0; c < n_comp; ++c) {
              const R_xlen_t col = static_cast<R_xlen_t>(ub) + static_cast<R_xlen_t>(U_base) * c;
              out_ptr[d + static_cast<R_xlen_t>(D) * col] = tb_vals[static_cast<size_t>(c)];
            }
          }
        };

        const int n_act = static_cast<int>(active_list.size());
        int idx = 0;
        while (idx < n_act) {
          if (can_fast_tile4 && idx + 4 <= n_act &&
              earliest_err_visit == T && earliest_cross_visit == T) {
            const int ub4[4] = {
              active_list[static_cast<size_t>(idx)],
              active_list[static_cast<size_t>(idx + 1)],
              active_list[static_cast<size_t>(idx + 2)],
              active_list[static_cast<size_t>(idx + 3)]
            };
            bool all_cf_ok = false;
            if (draw_share_arms) {
              all_cf_ok = try_run_tile4_shared_arms(
                ub4,
                [&](const int cf, const int t, const double* c4) {
                  for (int p = 0; p < 4; ++p) {
                    double* dst = p_scen4.data() +
                      ((static_cast<size_t>(p) * n_cf + cf) * T + t) * K;
                    for (int k = 0; k < K; ++k) {
                      dst[k] = c4[static_cast<size_t>(k) * 4 + p];
                    }
                  }
                }
              );
            } else {
              all_cf_ok = true;
              for (int cf = 0; cf < n_cf; ++cf) {
                const int u4[4] = {
                  cf * U_base + ub4[0], cf * U_base + ub4[1],
                  cf * U_base + ub4[2], cf * U_base + ub4[3]
                };
                const bool ok_cf = try_run_tile4(u4, [&](const int t, const double* c4) {
                  for (int p = 0; p < 4; ++p) {
                    double* dst = p_scen4.data() +
                      ((static_cast<size_t>(p) * n_cf + cf) * T + t) * K;
                    for (int k = 0; k < K; ++k) {
                      dst[k] = c4[static_cast<size_t>(k) * 4 + p];
                    }
                  }
                });
                if (!ok_cf) {
                  all_cf_ok = false;
                  break;
                }
              }
            }
            if (all_cf_ok) {
              for (int p = 0; p < 4; ++p) {
                accumulate_tb_single(
                  ub4[p],
                  p_scen4.data() + static_cast<size_t>(p) * n_cf * T * K
                );
              }
              idx += 4;
              continue;
            }
          }

          const int ub = active_list[static_cast<size_t>(idx++)];
          bool ub_ok = true;
          for (int cf = 0; cf < n_cf; ++cf) {
            const int u = cf * U_base + ub;
            const bool ok_cf = run_scalar_profile(u, [&](const int t, const double* cp) {
              std::copy(
                cp, cp + K,
                p_scen.data() + (static_cast<size_t>(cf) * T + t) * K
              );
            });
            if (!ok_cf) {
              ub_ok = false;
            }
          }
          if (ub_ok && earliest_err_visit == T && earliest_cross_visit == T) {
            accumulate_tb_single(ub, p_scen.data());
          }
        }
      }

      if (earliest_err_visit <= earliest_cross_visit && earliest_err_visit < T) {
        err_code_ptr[d] = 1;
        err_visit_ptr[d] = earliest_err_visit + 1;
      } else if (earliest_cross_visit < T) {
        cross_visit_ptr[d] = earliest_cross_visit + 1;
        cross_prof_ptr[d] = cross_prof_count;
        cross_min_ptr[d] = cross_min_prob;
      } else if (output_mode == 0 || output_mode == 2) {
        const size_t n_cells = group_acc.size();
        for (size_t col = 0; col < n_cells; ++col) {
          out_ptr[d + static_cast<R_xlen_t>(D) * static_cast<R_xlen_t>(col)] =
            group_acc[col];
        }
      }
    }
  }

  return writable::list({
    "values"_nm = out,
    "error_code"_nm = error_code_out,
    "error_visit"_nm = error_visit_out,
    "cross_visit"_nm = cross_visit_out,
    "cross_profiles"_nm = cross_prof_out,
    "cross_min_prob"_nm = cross_min_out
  });
}

// Guaranteed non-crossing log-spacing non-PO batched SOP / time-benefit engine.
// Evaluates D parameter draws in theta_draws [P_tot x D] using exact
// eta_mid + cumulative exp(u_{i,g}) outward from kmid, so thresholds can never
// cross and probabilities are always in [0, 1] summing to 1.
// Output column layouts match cpp_run_sop_factorized_batch() for modes 0..3:
//   * 0: grouped weighted SOPs [D, G_grp * T * K], col = g + G_grp * (t + T * k)
//   * 1: individual SOPs       [D, U * T * K],     col = u + U * (t + T * k)
//   * 2: grouped time_benefit  [D, G_by * n_comp], col = g + G_by * c
//   * 3: indiv time_benefit    [D, U_base * n_comp], col = u_b + U_base * c
[[cpp11::register]] list cpp_run_sop_nonpo_batch(
    doubles_matrix<> X_loc_init,
    doubles_matrix<> Z_npo_init,
    list X_loc_trans,
    list Z_npo_trans,
    doubles_matrix<> theta_draws,
    integers term_z_start,
    integers term_z_len,
    list term_B_list,
    int K,
    int kmid,
    logicals skip_draws,
    integers non_absorb,
    integers absorb,
    int n_times,
    integers profile_counts,
    int output_mode,
    int n_groups,
    integers row_group,
    doubles_matrix<> row_weights,
    int n_cf,
    list tb_rt,
    integers miss_u_idx,
    doubles_matrix<> X_loc_init_mix,
    doubles_matrix<> Z_npo_init_mix,
    doubles_matrix<> p0_weights,
    integers start_state_idx,
    int n_threads) {
  const int U = X_loc_init.nrow();
  const int p_loc = X_loc_init.ncol();
  const int q_tot = Z_npo_init.ncol();
  const int T = n_times;
  const int M = K - 1;
  const int G_gap = K - 2;
  const int k0 = kmid - 1;
  const int D = theta_draws.ncol();
  const int P_in = theta_draws.nrow();
  const int O = static_cast<int>(non_absorb.size());
  const int n_abs = static_cast<int>(absorb.size());
  const int n_trans = std::max(0, T - 1);

  if (U < 1 || T < 1 || K < 2 || D < 1) {
    cpp11::stop("Non-PO SOP dimensions must be positive (K >= 2).");
  }
  if (kmid < 1 || kmid > M) {
    cpp11::stop("kmid must be in 1..(K - 1).");
  }
  if (q_tot > 0 && Z_npo_init.nrow() != U) {
    cpp11::stop("Z_npo_init nrow must equal nrow(X_loc_init).");
  }
  if (static_cast<int>(X_loc_trans.size()) != n_trans ||
      static_cast<int>(Z_npo_trans.size()) != n_trans) {
    cpp11::stop("X_loc_trans and Z_npo_trans must have length n_times - 1.");
  }
  if (skip_draws.size() != D) {
    cpp11::stop("skip_draws length must equal number of draws.");
  }
  if (profile_counts.size() > 0 && profile_counts.size() != U) {
    cpp11::stop("profile_counts length must equal nrow(X_loc_init).");
  }

  const int n_terms = static_cast<int>(term_z_start.size());
  if (static_cast<int>(term_z_len.size()) != n_terms ||
      static_cast<int>(term_B_list.size()) != n_terms) {
    cpp11::stop("term_z_start, term_z_len, and term_B_list must have equal length.");
  }

  std::vector<int> z_start(static_cast<size_t>(n_terms));
  std::vector<int> z_len(static_cast<size_t>(n_terms));
  std::vector<int> ks_vec(static_cast<size_t>(n_terms));
  std::vector<int> g_start(static_cast<size_t>(n_terms));
  std::vector<std::vector<double>> B_rm(static_cast<size_t>(n_terms));
  int p_npo = 0;
  for (int t = 0; t < n_terms; ++t) {
    const int zs = term_z_start[t];
    const int ql = term_z_len[t];
    if (zs < 0 || ql < 0 || zs + ql > q_tot) {
      cpp11::stop("Non-PO term column range exceeds Z_npo width.");
    }
    doubles_matrix<> Bt(term_B_list[t]);
    if (Bt.nrow() != G_gap) {
      cpp11::stop("Each term_B_list matrix must have nrow == K - 2.");
    }
    const int ks = Bt.ncol();
    z_start[static_cast<size_t>(t)] = zs;
    z_len[static_cast<size_t>(t)] = ql;
    ks_vec[static_cast<size_t>(t)] = ks;
    g_start[static_cast<size_t>(t)] = p_npo;
    p_npo += ql * ks;

    auto& dst = B_rm[static_cast<size_t>(t)];
    dst.assign(static_cast<size_t>(G_gap) * ks, 0.0);
    if (G_gap > 0 && ks > 0) {
      const double* src = REAL(static_cast<SEXP>(Bt));
      for (int b = 0; b < ks; ++b) {
        const double* col = src + static_cast<R_xlen_t>(b) * G_gap;
        for (int g = 0; g < G_gap; ++g) {
          dst[static_cast<size_t>(g) * ks + b] = col[g];
        }
      }
    }
  }

  const int P_tot = 1 + p_loc + G_gap + p_npo;
  if (P_in != P_tot) {
    cpp11::stop("theta_draws nrow does not match P_tot = 1 + p_loc + (K - 2) + p_npo.");
  }

  std::vector<int> non_absorb_0(static_cast<size_t>(O));
  for (int o = 0; o < O; ++o) non_absorb_0[static_cast<size_t>(o)] = non_absorb[o] - 1;
  std::vector<int> absorb_0(static_cast<size_t>(n_abs));
  for (int a = 0; a < n_abs; ++a) absorb_0[static_cast<size_t>(a)] = absorb[a] - 1;

  auto to_row_major = [](const doubles_matrix<>& mat) {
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
  };

  const std::vector<double> X_init_rm = to_row_major(X_loc_init);
  const std::vector<double> Z_init_rm = to_row_major(Z_npo_init);

  std::vector<std::vector<double>> X_trans_rm(static_cast<size_t>(n_trans));
  std::vector<std::vector<double>> Z_trans_rm(static_cast<size_t>(n_trans));
  const int OU = O * U;
  for (int t = 0; t < n_trans; ++t) {
    doubles_matrix<> Xt(X_loc_trans[t]);
    doubles_matrix<> Zt(Z_npo_trans[t]);
    if (p_loc > 0 && (Xt.nrow() != OU || Xt.ncol() != p_loc)) {
      cpp11::stop("Each X_loc_trans matrix must have dim [O * U, p_loc].");
    }
    if (q_tot > 0 && (Zt.nrow() != OU || Zt.ncol() != q_tot)) {
      cpp11::stop("Each Z_npo_trans matrix must have dim [O * U, q_tot].");
    }
    X_trans_rm[static_cast<size_t>(t)] = to_row_major(Xt);
    Z_trans_rm[static_cast<size_t>(t)] = to_row_major(Zt);
  }

  auto to_zero_based = [](const integers& v) {
    std::vector<int> out(static_cast<size_t>(v.size()));
    for (R_xlen_t i = 0; i < v.size(); ++i) out[static_cast<size_t>(i)] = v[i] - 1;
    return out;
  };

  // Optional real-time interpolation setup for time_benefit (modes 2 & 3).
  bool use_tb_rt = false;
  int tb_k_all = K;
  int n_target = 0;
  std::vector<int> interp_left_0;
  std::vector<int> interp_right_0;
  std::vector<double> interp_w_vec;
  std::vector<double> trap_w_vec;
  std::vector<int> src_visit_0;
  std::vector<int> fitted_pos_0;
  std::vector<int> start_state_0;
  if ((output_mode == 2 || output_mode == 3) && tb_rt.size() > 0) {
    use_tb_rt = true;
    tb_k_all = cpp11::as_cpp<int>(tb_rt["k_all"]);
    integers il(tb_rt["interp_left"]);
    integers ir(tb_rt["interp_right"]);
    doubles iw(tb_rt["interp_weight"]);
    doubles tw(tb_rt["trap_weight"]);
    integers sv(tb_rt["src_visit"]);
    integers fp(tb_rt["fitted_pos"]);
    integers ss(tb_rt["start_state"]);
    n_target = static_cast<int>(il.size());
    interp_left_0 = to_zero_based(il);
    interp_right_0 = to_zero_based(ir);
    interp_w_vec.assign(iw.begin(), iw.end());
    trap_w_vec.assign(tw.begin(), tw.end());
    src_visit_0.resize(static_cast<size_t>(sv.size()));
    for (R_xlen_t i = 0; i < sv.size(); ++i) {
      src_visit_0[static_cast<size_t>(i)] = (sv[i] <= 0) ? -1 : (sv[i] - 1);
    }
    fitted_pos_0 = to_zero_based(fp);
    start_state_0.resize(static_cast<size_t>(ss.size()));
    for (R_xlen_t i = 0; i < ss.size(); ++i) {
      start_state_0[static_cast<size_t>(i)] = (ss[i] <= 0) ? -1 : (ss[i] - 1);
    }
  }

  R_xlen_t n_out_cols = 0;
  int G_grp = 0;
  int U_base = 0;
  int n_comp = 0;
  const bool weights_per_draw = (row_weights.ncol() == D);
  const int* row_grp_ptr = (row_group.size() > 0)
      ? INTEGER(static_cast<SEXP>(row_group))
      : nullptr;
  const double* row_w_ptr = (row_weights.nrow() > 0 && row_weights.ncol() > 0)
      ? REAL(static_cast<SEXP>(row_weights))
      : nullptr;

  if (output_mode == 0) {
    G_grp = n_groups;
    if (G_grp < 1 || row_group.size() != U || row_weights.nrow() != U ||
        (row_weights.ncol() != 1 && row_weights.ncol() != D)) {
      cpp11::stop("Grouped SOP weight dimensions do not align.");
    }
    n_out_cols = checked_prod({G_grp, T, K});
  } else if (output_mode == 1) {
    n_out_cols = checked_prod({U, T, K});
  } else if (output_mode == 2 || output_mode == 3) {
    if (n_cf < 2 || (U % n_cf) != 0) {
      cpp11::stop("Time-benefit profiles must be a multiple of n_cf >= 2.");
    }
    U_base = U / n_cf;
    n_comp = n_cf - 1;
    if (output_mode == 2) {
      G_grp = n_groups;
      if (G_grp < 1 || row_group.size() != U_base || row_weights.nrow() != U_base ||
          (row_weights.ncol() != 1 && row_weights.ncol() != D)) {
        cpp11::stop("Grouped time-benefit weight dimensions do not align.");
      }
      n_out_cols = checked_prod({G_grp, n_comp});
    } else {
      n_out_cols = checked_prod({U_base, n_comp});
    }
  } else {
    cpp11::stop("Unsupported non-PO SOP output_mode.");
  }

  if (n_out_cols > std::numeric_limits<int>::max()) {
    cpp11::stop("Output columns exceed R matrix dimension limit.");
  }

  writable::doubles out(checked_prod({D, static_cast<int>(n_out_cols)}));
  double* out_ptr = REAL(static_cast<SEXP>(out));
  std::fill(out_ptr, out_ptr + static_cast<R_xlen_t>(D) * n_out_cols, 0.0);
  out.attr("dim") = writable::integers({D, static_cast<int>(n_out_cols)});

  writable::integers error_code_out(D);
  int* err_code_ptr = INTEGER(static_cast<SEXP>(error_code_out));
  std::fill(err_code_ptr, err_code_ptr + D, 0);

  const double* theta_ptr = REAL(static_cast<SEXP>(theta_draws));
  const int* skip_ptr = LOGICAL(static_cast<SEXP>(skip_draws));

  const int off_d = 1 + p_loc;
  const int off_g = 1 + p_loc + G_gap;
  const bool has_npo = (q_tot > 0 && G_gap > 0 && p_npo > 0);
  const int eff_threads = (n_threads > 1) ? n_threads : 1;

  // Deduplicate identical rows of Z_npo per visit once before the D-draw loop.
  // On typical clinical models (e.g., non_po = ~ tx + s(time)), Z_npo has only
  // 2-12 unique rows per visit across O * U rows, eliminating 10x-100x exp() calls
  // and enabling the exact plogis(eta + shift) = 1 / (1 + exp(-eta) * exp(-shift))
  // identity inside the inner (o, u) loop.
  struct ZDedupTable {
    int n_uniq = 0;
    bool use_cache = false;
    std::vector<double> z_uniq;  // [n_uniq x q_tot] row-major
    std::vector<int> row_map;    // [n_rows] -> 0..n_uniq-1
  };
  auto dedup_z_rows = [&](const std::vector<double>& Z_rm, const int n_rows) -> ZDedupTable {
    ZDedupTable tbl;
    if (!has_npo || n_rows <= 0) return tbl;
    tbl.row_map.resize(static_cast<size_t>(n_rows));
    auto hash_row = [&](const double* row) -> uint64_t {
      uint64_t h = 1469598103934665603ULL;
      for (int q = 0; q < q_tot; ++q) {
        double v = row[q];
        if (v == 0.0) v = 0.0;  // normalize -0.0
        uint64_t bits = 0;
        std::memcpy(&bits, &v, sizeof(uint64_t));
        h ^= bits;
        h *= 1099511628211ULL;
      }
      return h;
    };
    std::unordered_map<uint64_t, std::vector<int>> buckets;
    buckets.reserve(static_cast<size_t>(std::min(n_rows, 256)));
    for (int r = 0; r < n_rows; ++r) {
      const double* zr = Z_rm.data() + static_cast<size_t>(r) * q_tot;
      const uint64_t h = hash_row(zr);
      auto& vec = buckets[h];
      int found = -1;
      for (const int u_id : vec) {
        const double* zu = tbl.z_uniq.data() + static_cast<size_t>(u_id) * q_tot;
        bool eq = true;
        for (int q = 0; q < q_tot; ++q) {
          if (zr[q] != zu[q]) {
            eq = false;
            break;
          }
        }
        if (eq) {
          found = u_id;
          break;
        }
      }
      if (found < 0) {
        found = tbl.n_uniq++;
        tbl.z_uniq.insert(tbl.z_uniq.end(), zr, zr + q_tot);
        vec.push_back(found);
      }
      tbl.row_map[static_cast<size_t>(r)] = found;
    }
    // Cache exp(-shift) per unique Z row whenever deduplication saves exp() calls.
    tbl.use_cache = (tbl.n_uniq < n_rows);
    return tbl;
  };

  // Optional zero-expansion mixed-start inputs (empty when U_miss == 0 -> zero overhead).
  const int U_miss = static_cast<int>(miss_u_idx.size());
  const bool has_mix_start = (U_miss > 0);
  int S_mix = 0;
  bool p0_per_draw = false;
  const double* p0_ptr = nullptr;
  std::vector<int> miss_u_0;
  std::vector<int> u_to_miss;
  std::vector<int> start_state_idx_0;
  std::vector<double> X_init_mix_rm;
  std::vector<double> Z_init_mix_rm;
  if (has_mix_start) {
    S_mix = static_cast<int>(start_state_idx.size());
    if (S_mix < 1) {
      cpp11::stop("start_state_idx must have length >= 1 when miss_u_idx is non-empty.");
    }
    const int SU = S_mix * U_miss;
    if (p_loc > 0 && (X_loc_init_mix.nrow() != SU || X_loc_init_mix.ncol() != p_loc)) {
      cpp11::stop("X_loc_init_mix must have dim [S * U_miss, p_loc].");
    }
    if (q_tot > 0 && (Z_npo_init_mix.nrow() != SU || Z_npo_init_mix.ncol() != q_tot)) {
      cpp11::stop("Z_npo_init_mix must have dim [S * U_miss, q_tot].");
    }
    if (p0_weights.nrow() != SU || (p0_weights.ncol() != 1 && p0_weights.ncol() != D)) {
      cpp11::stop("p0_weights must have dim [S * U_miss, 1] or [S * U_miss, D].");
    }
    p0_per_draw = (p0_weights.ncol() == D);
    p0_ptr = REAL(static_cast<SEXP>(p0_weights));
    start_state_idx_0.resize(static_cast<size_t>(S_mix));
    for (int s = 0; s < S_mix; ++s) {
      const int st = start_state_idx[s];
      if (st == NA_INTEGER || st < 1 || st > K) {
        cpp11::stop("start_state_idx entries must lie in 1..K.");
      }
      start_state_idx_0[static_cast<size_t>(s)] = st - 1;
    }
    miss_u_0.resize(static_cast<size_t>(U_miss));
    u_to_miss.assign(static_cast<size_t>(U), -1);
    for (int im = 0; im < U_miss; ++im) {
      const int u1 = miss_u_idx[im];
      if (u1 == NA_INTEGER || u1 < 1 || u1 > U) {
        cpp11::stop("miss_u_idx entries must lie in 1..U.");
      }
      if (u_to_miss[static_cast<size_t>(u1 - 1)] >= 0) {
        cpp11::stop("miss_u_idx entries must be unique.");
      }
      miss_u_0[static_cast<size_t>(im)] = u1 - 1;
      u_to_miss[static_cast<size_t>(u1 - 1)] = im;
    }
    X_init_mix_rm = to_row_major(X_loc_init_mix);
    Z_init_mix_rm = to_row_major(Z_npo_init_mix);
  }

  const ZDedupTable z_init_dedup = dedup_z_rows(Z_init_rm, U);
  const ZDedupTable z_init_mix_dedup =
      has_mix_start ? dedup_z_rows(Z_init_mix_rm, S_mix * U_miss) : ZDedupTable{};
  std::vector<ZDedupTable> z_trans_dedup(static_cast<size_t>(n_trans));
  for (int t = 0; t < n_trans; ++t) {
    z_trans_dedup[static_cast<size_t>(t)] = dedup_z_rows(Z_trans_rm[static_cast<size_t>(t)], OU);
  }
  int max_z_uniq = std::max(z_init_dedup.n_uniq, z_init_mix_dedup.n_uniq);
  for (int t = 0; t < n_trans; ++t) {
    if (z_trans_dedup[static_cast<size_t>(t)].n_uniq > max_z_uniq) {
      max_z_uniq = z_trans_dedup[static_cast<size_t>(t)].n_uniq;
    }
  }

  auto run_draw = [&](const int d) {
    if (skip_ptr[d] == TRUE) {
      return;
    }

    const double* th = theta_ptr + static_cast<R_xlen_t>(d) * P_tot;
    for (int j = 0; j < P_tot; ++j) {
      if (!std::isfinite(th[j])) {
        err_code_ptr[d] = 1;
        return;
      }
    }

    const double alpha_mid = th[0];
    const double* beta = th + 1;
    const double* delta = th + off_d;
    const double* gamma = th + off_g;

    // Pre-collapse A_d [q_tot x G_gap] row-major once per draw, or static
    // threshold shifts + exp(-shift) when q_tot == 0.
    std::vector<double> A_rm;
    std::vector<double> static_shift;
    std::vector<double> static_eshift;
    bool static_split_ok = false;
    if (has_npo) {
      A_rm.assign(static_cast<size_t>(q_tot) * G_gap, 0.0);
      for (int tm = 0; tm < n_terms; ++tm) {
        const int zs = z_start[static_cast<size_t>(tm)];
        const int qt = z_len[static_cast<size_t>(tm)];
        const int ks = ks_vec[static_cast<size_t>(tm)];
        const double* Wt = gamma + g_start[static_cast<size_t>(tm)];
        const double* Bt = B_rm[static_cast<size_t>(tm)].data();
        for (int r = 0; r < qt; ++r) {
          double* A_row = A_rm.data() + static_cast<size_t>(zs + r) * G_gap;
          for (int g = 0; g < G_gap; ++g) {
            const double* Bg = Bt + static_cast<size_t>(g) * ks;
            double s = 0.0;
            for (int b = 0; b < ks; ++b) {
              s += Wt[static_cast<size_t>(b) * qt + r] * Bg[b];
            }
            A_row[g] = s;
          }
        }
      }
    } else if (G_gap > 0) {
      static_shift.assign(static_cast<size_t>(M), 0.0);
      for (int m = k0 - 1; m >= 0; --m) {
        const double ug = std::max(-500.0, std::min(500.0, delta[m]));
        static_shift[static_cast<size_t>(m)] =
            static_shift[static_cast<size_t>(m + 1)] + std::exp(ug);
      }
      for (int m = k0 + 1; m < M; ++m) {
        const double ug = std::max(-500.0, std::min(500.0, delta[m - 1]));
        static_shift[static_cast<size_t>(m)] =
            static_shift[static_cast<size_t>(m - 1)] - std::exp(ug);
      }
      static_split_ok = true;
      static_eshift.resize(static_cast<size_t>(M));
      for (int m = 0; m < M; ++m) {
        if (std::fabs(static_shift[static_cast<size_t>(m)]) > kExpSplitLimitFast) {
          static_split_ok = false;
          break;
        }
        static_eshift[static_cast<size_t>(m)] = std::exp(-static_shift[static_cast<size_t>(m)]);
      }
    }

    const double* w_col = nullptr;
    if (output_mode == 0) {
      w_col = row_w_ptr + (weights_per_draw ? static_cast<R_xlen_t>(d) * U : 0);
    } else if (output_mode == 2) {
      w_col = row_w_ptr + (weights_per_draw ? static_cast<R_xlen_t>(d) * U_base : 0);
    }

    // Active profile mask (skip zero-weight profiles in grouped modes).
    std::vector<unsigned char> active_u(static_cast<size_t>(U), 1);
    if (output_mode == 0) {
      for (int u = 0; u < U; ++u) {
        if (w_col[u] == 0.0) active_u[static_cast<size_t>(u)] = 0;
      }
    } else if (output_mode == 2) {
      for (int ub = 0; ub < U_base; ++ub) {
        if (w_col[ub] == 0.0) {
          for (int cf = 0; cf < n_cf; ++cf) {
            active_u[static_cast<size_t>(cf * U_base + ub)] = 0;
          }
        }
      }
    }

    // Scratch buffers per draw.
    std::vector<double> p_cur(static_cast<size_t>(U) * K, 0.0);
    std::vector<double> p_nxt(static_cast<size_t>(U) * K, 0.0);
    std::vector<double> eta_buf(static_cast<size_t>(M), 0.0);
    std::vector<double> gap_buf(static_cast<size_t>(std::max(G_gap, 1)), 0.0);
    std::vector<double> z_shift_cache(has_npo ? static_cast<size_t>(max_z_uniq) * M : 0, 0.0);
    std::vector<double> z_eshift_cache(has_npo ? static_cast<size_t>(max_z_uniq) * M : 0, 0.0);
    std::vector<unsigned char> z_split_ok(has_npo ? static_cast<size_t>(max_z_uniq) : 0, 0);

    std::vector<double> group_acc;
    if (output_mode == 0) {
      group_acc.assign(static_cast<size_t>(G_grp) * T * K, 0.0);
    } else if (output_mode == 2) {
      group_acc.assign(static_cast<size_t>(G_grp) * n_comp, 0.0);
    }
    // For time_benefit modes 2 & 3, store full [U x T x K] for this draw.
    std::vector<double> p_all;
    if (output_mode == 2 || output_mode == 3) {
      p_all.assign(static_cast<size_t>(U) * T * K, 0.0);
    }

    auto fill_z_cache = [&](const ZDedupTable& tbl) -> bool {
      for (int uz = 0; uz < tbl.n_uniq; ++uz) {
        const double* z_row = tbl.z_uniq.data() + static_cast<size_t>(uz) * q_tot;
        for (int g = 0; g < G_gap; ++g) {
          double ug = delta[g];
          for (int q = 0; q < q_tot; ++q) {
            ug += z_row[q] * A_rm[static_cast<size_t>(q) * G_gap + g];
          }
          if (!std::isfinite(ug)) return false;
          const double ug_c = std::max(-500.0, std::min(500.0, ug));
          gap_buf[static_cast<size_t>(g)] = std::exp(ug_c);
        }
        double* sh = z_shift_cache.data() + static_cast<size_t>(uz) * M;
        sh[k0] = 0.0;
        for (int m = k0 - 1; m >= 0; --m) {
          sh[m] = sh[m + 1] + gap_buf[static_cast<size_t>(m)];
        }
        for (int m = k0 + 1; m < M; ++m) {
          sh[m] = sh[m - 1] - gap_buf[static_cast<size_t>(m - 1)];
        }
        bool ok_sp = true;
        double* esh = z_eshift_cache.data() + static_cast<size_t>(uz) * M;
        for (int m = 0; m < M; ++m) {
          if (std::fabs(sh[m]) > kExpSplitLimitFast) {
            ok_sp = false;
            break;
          }
          esh[m] = std::exp(-sh[m]);
        }
        z_split_ok[static_cast<size_t>(uz)] = ok_sp ? 1 : 0;
      }
      return true;
    };

    auto eval_from_shift = [&](const double eta_mid,
                               const double* sh,
                               const double* esh,
                               const bool split_ok,
                               double* p_out,
                               const double scale) {
      if (split_ok && std::fabs(eta_mid) <= kExpSplitLimitFast) {
        const double em = std::exp(-eta_mid);
        double prev_c = 1.0;
        for (int m = 0; m < M; ++m) {
          const double cm = 1.0 / (1.0 + em * esh[m]);
          const double pk = (prev_c > cm) ? (prev_c - cm) : 0.0;
          p_out[m] += scale * pk;
          prev_c = cm;
        }
        p_out[M] += scale * prev_c;
      } else {
        double prev_c = 1.0;
        for (int m = 0; m < M; ++m) {
          const double cm = stable_logistic_fast(eta_mid + sh[m]);
          const double pk = (prev_c > cm) ? (prev_c - cm) : 0.0;
          p_out[m] += scale * pk;
          prev_c = cm;
        }
        p_out[M] += scale * prev_c;
      }
    };

    auto eval_row_probs = [&](const double* x_row,
                              const double* z_row,
                              const int z_uid,
                              const bool use_z_cache,
                              double* p_out,
                              const double scale) -> bool {
      double eta_mid = alpha_mid;
      for (int j = 0; j < p_loc; ++j) eta_mid += x_row[j] * beta[j];
      if (!std::isfinite(eta_mid)) return false;

      if (M == 1) {
        const double c0 = stable_logistic_fast(eta_mid);
        p_out[0] += scale * (1.0 - c0);
        p_out[1] += scale * c0;
        return true;
      }

      if (!has_npo) {
        eval_from_shift(eta_mid, static_shift.data(), static_eshift.data(),
                        static_split_ok, p_out, scale);
        return true;
      }

      if (use_z_cache) {
        eval_from_shift(
            eta_mid,
            z_shift_cache.data() + static_cast<size_t>(z_uid) * M,
            z_eshift_cache.data() + static_cast<size_t>(z_uid) * M,
            z_split_ok[static_cast<size_t>(z_uid)] != 0,
            p_out, scale);
        return true;
      }

      for (int g = 0; g < G_gap; ++g) {
        double ug = delta[g];
        for (int q = 0; q < q_tot; ++q) {
          ug += z_row[q] * A_rm[static_cast<size_t>(q) * G_gap + g];
        }
        if (!std::isfinite(ug)) return false;
        const double ug_c = std::max(-500.0, std::min(500.0, ug));
        gap_buf[static_cast<size_t>(g)] = std::exp(ug_c);
      }
      eta_buf[static_cast<size_t>(k0)] = eta_mid;
      for (int m = k0 - 1; m >= 0; --m) {
        eta_buf[static_cast<size_t>(m)] =
            eta_buf[static_cast<size_t>(m + 1)] + gap_buf[static_cast<size_t>(m)];
      }
      for (int m = k0 + 1; m < M; ++m) {
        eta_buf[static_cast<size_t>(m)] =
            eta_buf[static_cast<size_t>(m - 1)] - gap_buf[static_cast<size_t>(m - 1)];
      }

      double prev_c = 1.0;
      for (int m = 0; m < M; ++m) {
        const double cm = stable_logistic_fast(eta_buf[static_cast<size_t>(m)]);
        const double pk = (prev_c > cm) ? (prev_c - cm) : 0.0;
        p_out[m] += scale * pk;
        prev_c = cm;
      }
      p_out[M] += scale * prev_c;
      return true;
    };

    auto record_visit = [&](const int t) {
      if (output_mode == 0) {
        for (int u = 0; u < U; ++u) {
          if (!active_u[static_cast<size_t>(u)]) continue;
          const int g = row_grp_ptr[u] - 1;
          const double wt = w_col[u];
          const double* pu = p_cur.data() + static_cast<size_t>(u) * K;
          for (int k = 0; k < K; ++k) {
            group_acc[static_cast<size_t>(g) +
                      static_cast<size_t>(G_grp) * (static_cast<size_t>(t) + static_cast<size_t>(T) * k)] +=
                pu[k] * wt;
          }
        }
      } else if (output_mode == 1) {
        for (int u = 0; u < U; ++u) {
          const double* pu = p_cur.data() + static_cast<size_t>(u) * K;
          for (int k = 0; k < K; ++k) {
            const R_xlen_t col = static_cast<R_xlen_t>(u) +
                static_cast<R_xlen_t>(U) * (t + static_cast<R_xlen_t>(T) * k);
            out_ptr[d + static_cast<R_xlen_t>(D) * col] = pu[k];
          }
        }
      } else {
        for (int u = 0; u < U; ++u) {
          if (!active_u[static_cast<size_t>(u)]) continue;
          std::memcpy(
              p_all.data() + (static_cast<size_t>(u) * T + t) * K,
              p_cur.data() + static_cast<size_t>(u) * K,
              static_cast<size_t>(K) * sizeof(double));
        }
      }
    };

    // Visit t = 0: initial transition.
    if (has_npo && z_init_dedup.use_cache) {
      if (!fill_z_cache(z_init_dedup)) {
        err_code_ptr[d] = 1;
        return;
      }
    }
    for (int u = 0; u < U; ++u) {
      if (!active_u[static_cast<size_t>(u)]) continue;
      if (has_mix_start && u_to_miss[static_cast<size_t>(u)] >= 0) continue;
      const double* xr = (p_loc > 0) ? (X_init_rm.data() + static_cast<size_t>(u) * p_loc) : nullptr;
      const double* zr = has_npo ? (Z_init_rm.data() + static_cast<size_t>(u) * q_tot) : nullptr;
      const int z_uid = (has_npo && z_init_dedup.use_cache) ? z_init_dedup.row_map[static_cast<size_t>(u)] : 0;
      double* pu = p_cur.data() + static_cast<size_t>(u) * K;
      if (!eval_row_probs(xr, zr, z_uid, z_init_dedup.use_cache, pu, 1.0)) {
        err_code_ptr[d] = 1;
        return;
      }
    }
    if (has_mix_start) {
      if (has_npo && z_init_mix_dedup.use_cache) {
        if (!fill_z_cache(z_init_mix_dedup)) {
          err_code_ptr[d] = 1;
          return;
        }
      }
      const double* pw_draw = p0_ptr + (p0_per_draw ? static_cast<R_xlen_t>(d) * S_mix * U_miss : 0);
      for (int im = 0; im < U_miss; ++im) {
        const int u = miss_u_0[static_cast<size_t>(im)];
        if (!active_u[static_cast<size_t>(u)]) continue;
        double* pu = p_cur.data() + static_cast<size_t>(u) * K;
        const double* pw = pw_draw + static_cast<R_xlen_t>(im) * S_mix;
        for (int s = 0; s < S_mix; ++s) {
          const double ws = pw[s];
          if (!std::isfinite(ws)) {
            err_code_ptr[d] = 1;
            return;
          }
          if (ws == 0.0) continue;
          const size_t rmix = static_cast<size_t>(im) * S_mix + s;
          const double* xr = (p_loc > 0) ? (X_init_mix_rm.data() + rmix * p_loc) : nullptr;
          const double* zr = has_npo ? (Z_init_mix_rm.data() + rmix * q_tot) : nullptr;
          const int z_uid = (has_npo && z_init_mix_dedup.use_cache) ? z_init_mix_dedup.row_map[rmix] : 0;
          if (!eval_row_probs(xr, zr, z_uid, z_init_mix_dedup.use_cache, pu, ws)) {
            err_code_ptr[d] = 1;
            return;
          }
        }
      }
    }
    record_visit(0);

    // Visits t = 1 .. T - 1: Markov transition recursion.
    for (int t = 1; t < T; ++t) {
      std::fill(p_nxt.begin(), p_nxt.end(), 0.0);
      // Carry absorbing state probability mass forward unchanged.
      for (int u = 0; u < U; ++u) {
        if (!active_u[static_cast<size_t>(u)]) continue;
        const double* cur_u = p_cur.data() + static_cast<size_t>(u) * K;
        double* nxt_u = p_nxt.data() + static_cast<size_t>(u) * K;
        for (int a = 0; a < n_abs; ++a) {
          const int st = absorb_0[static_cast<size_t>(a)];
          nxt_u[st] = cur_u[st];
        }
      }

      const double* Xt_rm = (p_loc > 0) ? X_trans_rm[static_cast<size_t>(t - 1)].data() : nullptr;
      const double* Zt_rm = has_npo ? Z_trans_rm[static_cast<size_t>(t - 1)].data() : nullptr;
      const auto& z_tbl = z_trans_dedup[static_cast<size_t>(t - 1)];
      if (has_npo && z_tbl.use_cache) {
        if (!fill_z_cache(z_tbl)) {
          err_code_ptr[d] = 1;
          return;
        }
      }

      for (int o = 0; o < O; ++o) {
        const int orig_st = non_absorb_0[static_cast<size_t>(o)];
        const size_t row_off = static_cast<size_t>(o) * U;
        for (int u = 0; u < U; ++u) {
          if (!active_u[static_cast<size_t>(u)]) continue;
          const double mass = p_cur[static_cast<size_t>(u) * K + orig_st];
          if (mass == 0.0) continue;
          const size_t row = row_off + static_cast<size_t>(u);
          const double* xr = (p_loc > 0) ? (Xt_rm + row * p_loc) : nullptr;
          const double* zr = has_npo ? (Zt_rm + row * q_tot) : nullptr;
          const int z_uid = (has_npo && z_tbl.use_cache) ? z_tbl.row_map[row] : 0;
          double* nxt_u = p_nxt.data() + static_cast<size_t>(u) * K;
          if (!eval_row_probs(xr, zr, z_uid, z_tbl.use_cache, nxt_u, mass)) {
            err_code_ptr[d] = 1;
            return;
          }
        }
      }

      p_cur.swap(p_nxt);
      record_visit(t);
    }

    if (output_mode == 0) {
      const size_t n_cells = group_acc.size();
      for (size_t col = 0; col < n_cells; ++col) {
        out_ptr[d + static_cast<R_xlen_t>(D) * static_cast<R_xlen_t>(col)] = group_acc[col];
      }
    } else if (output_mode == 2 || output_mode == 3) {
      std::vector<double> tb_vals(static_cast<size_t>(n_comp), 0.0);
      std::vector<double> p_ref_rt(use_tb_rt ? static_cast<size_t>(tb_k_all) : 0, 0.0);
      std::vector<double> p_comp_rt(use_tb_rt ? static_cast<size_t>(tb_k_all) : 0, 0.0);

      for (int ub = 0; ub < U_base; ++ub) {
        if (output_mode == 2 && w_col[ub] == 0.0) continue;
        std::fill(tb_vals.begin(), tb_vals.end(), 0.0);
        if (!use_tb_rt) {
          const double* ref_u = p_all.data() + static_cast<size_t>(ub) * T * K;
          for (int c = 1; c < n_cf; ++c) {
            const double* cmp_u = p_all.data() + static_cast<size_t>(c * U_base + ub) * T * K;
            double tb = 0.0;
            for (int t = 0; t < T; ++t) {
              tb += ordinal_pairwise_benefit_fast(
                  ref_u + static_cast<size_t>(t) * K,
                  cmp_u + static_cast<size_t>(t) * K,
                  K);
            }
            tb_vals[static_cast<size_t>(c - 1)] = tb;
          }
        } else {
          auto fill_rt = [&](const int cf, const int m, double* dst) {
            std::fill(dst, dst + tb_k_all, 0.0);
            const int u_idx = cf * U_base + ub;
            const int l_src = interp_left_0[static_cast<size_t>(m)];
            const int r_src = interp_right_0[static_cast<size_t>(m)];
            const double w_r = interp_w_vec[static_cast<size_t>(m)];
            const double w_l = 1.0 - w_r;
            const int lv = src_visit_0[static_cast<size_t>(l_src)];
            if (lv < 0) {
              const int st = start_state_0[static_cast<size_t>(u_idx)];
              if (st >= 0) {
                dst[st] += w_l;
              } else if (has_mix_start) {
                const int im = u_to_miss[static_cast<size_t>(u_idx)];
                if (im >= 0) {
                  const double* pw = p0_ptr +
                    (p0_per_draw ? static_cast<R_xlen_t>(d) * S_mix * U_miss : 0) +
                    static_cast<R_xlen_t>(im) * S_mix;
                  for (int s = 0; s < S_mix; ++s) {
                    dst[fitted_pos_0[static_cast<size_t>(start_state_idx_0[static_cast<size_t>(s)])]] += w_l * pw[s];
                  }
                }
              }
            } else {
              const double* src = p_all.data() + (static_cast<size_t>(u_idx) * T + lv) * K;
              for (int k = 0; k < K; ++k) dst[fitted_pos_0[static_cast<size_t>(k)]] += w_l * src[k];
            }
            const int rv = src_visit_0[static_cast<size_t>(r_src)];
            if (rv < 0) {
              const int st = start_state_0[static_cast<size_t>(u_idx)];
              if (st >= 0) {
                dst[st] += w_r;
              } else if (has_mix_start) {
                const int im = u_to_miss[static_cast<size_t>(u_idx)];
                if (im >= 0) {
                  const double* pw = p0_ptr +
                    (p0_per_draw ? static_cast<R_xlen_t>(d) * S_mix * U_miss : 0) +
                    static_cast<R_xlen_t>(im) * S_mix;
                  for (int s = 0; s < S_mix; ++s) {
                    dst[fitted_pos_0[static_cast<size_t>(start_state_idx_0[static_cast<size_t>(s)])]] += w_r * pw[s];
                  }
                }
              }
            } else {
              const double* src = p_all.data() + (static_cast<size_t>(u_idx) * T + rv) * K;
              for (int k = 0; k < K; ++k) dst[fitted_pos_0[static_cast<size_t>(k)]] += w_r * src[k];
            }
            double sum = 0.0;
            for (int k = 0; k < tb_k_all; ++k) sum += dst[k];
            if (sum > 0.0) {
              const double inv = 1.0 / sum;
              for (int k = 0; k < tb_k_all; ++k) dst[k] *= inv;
            }
          };
          for (int m = 0; m < n_target; ++m) {
            const double tw = trap_w_vec[static_cast<size_t>(m)];
            if (tw == 0.0) continue;
            fill_rt(0, m, p_ref_rt.data());
            for (int c = 1; c < n_cf; ++c) {
              fill_rt(c, m, p_comp_rt.data());
              tb_vals[static_cast<size_t>(c - 1)] +=
                  tw * ordinal_pairwise_benefit_fast(p_ref_rt.data(), p_comp_rt.data(), tb_k_all);
            }
          }
        }
        if (output_mode == 2) {
          const int g = row_grp_ptr[ub] - 1;
          const double wt = w_col[ub];
          for (int c = 0; c < n_comp; ++c) {
            group_acc[static_cast<size_t>(g) + static_cast<size_t>(G_grp) * c] +=
                tb_vals[static_cast<size_t>(c)] * wt;
          }
        } else {
          for (int c = 0; c < n_comp; ++c) {
            const R_xlen_t col = static_cast<R_xlen_t>(ub) + static_cast<R_xlen_t>(U_base) * c;
            out_ptr[d + static_cast<R_xlen_t>(D) * col] = tb_vals[static_cast<size_t>(c)];
          }
        }
      }
      if (output_mode == 2) {
        const size_t n_cells = group_acc.size();
        for (size_t col = 0; col < n_cells; ++col) {
          out_ptr[d + static_cast<R_xlen_t>(D) * static_cast<R_xlen_t>(col)] = group_acc[col];
        }
      }
    }
  };

  if (eff_threads > 1 && D > 1) {
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 1) num_threads(eff_threads)
    for (int d = 0; d < D; ++d) {
      run_draw(d);
    }
#else
    for (int d = 0; d < D; ++d) run_draw(d);
#endif
  } else {
    for (int d = 0; d < D; ++d) {
      run_draw(d);
    }
  }

  return writable::list({
    "values"_nm = out,
    "error_code"_nm = error_code_out
  });
}
