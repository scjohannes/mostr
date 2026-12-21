#include <cpp11.hpp>
#include <R_ext/Arith.h>
#include <R_ext/Utils.h>
#include <R_ext/Random.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace cpp11;

namespace {

R_xlen_t checked_product(std::initializer_list<int> dimensions) {
  R_xlen_t result = 1;
  for (const int dimension : dimensions) {
    if (dimension < 0) {
      cpp11::stop("Native SOP dimensions must be non-negative.");
    }
    if (dimension != 0 &&
        result > R_XLEN_T_MAX / static_cast<R_xlen_t>(dimension)) {
      cpp11::stop("Native SOP dimensions exceed R's vector-size limit.");
    }
    result *= static_cast<R_xlen_t>(dimension);
  }
  return result;
}

void validate_state_partition(
    const integers& non_absorb,
    const integers& absorb,
    const int states) {
  std::vector<bool> seen(states, false);
  for (R_xlen_t pos = 0; pos < non_absorb.size(); ++pos) {
    const int state = non_absorb[pos];
    if (state == NA_INTEGER || state < 1 || state > states || seen[state - 1]) {
      cpp11::stop("Invalid or duplicate non-absorbing state index.");
    }
    seen[state - 1] = true;
  }
  for (R_xlen_t pos = 0; pos < absorb.size(); ++pos) {
    const int state = absorb[pos];
    if (state == NA_INTEGER || state < 1 || state > states || seen[state - 1]) {
      cpp11::stop("Invalid, duplicate, or overlapping absorbing state index.");
    }
    seen[state - 1] = true;
  }
  if (std::find(seen.begin(), seen.end(), false) != seen.end()) {
    cpp11::stop("Native SOP state indices must form a complete partition.");
  }
}

double stable_logistic(const double value) {
  if (ISNAN(value)) {
    return NA_REAL;
  }
  if (value >= 0.0) {
    return 1.0 / (1.0 + std::exp(-value));
  }
  const double exponent = std::exp(value);
  return exponent / (1.0 + exponent);
}

// Crossed cut-points in partial proportional-odds models (see
// R/sops-crossed-thresholds.R). A category probability below
// -kCrossedTolerance means the cut-points cross: SOPs are not defined, and the
// kernels report it instead of clipping. Smaller negative values are rounding
// and are set to zero, after which the row is rescaled. Keep this equal to
// crossed_threshold_tolerance() in R.
constexpr double kCrossedTolerance = 1e-10;

// Upper bound on |a| and |b| for the algebraic split identity
// plogis(a + b) = 1 / (1 + exp(-a) * exp(-b)). exp(+/-300) ~= 1.94e130 /
// 5.15e-131, so their product stays strictly within IEEE-754 normal doubles
// with zero overflow, underflow-to-zero, or NaN.
constexpr double kExpSplitLimit = 300.0;

int resolve_sop_threads(
    const int n_threads,
    const int work_units,
    const R_xlen_t total_work,
    const R_xlen_t min_work = 40000) {
#ifdef _OPENMP
  // Strict single-threaded execution whenever n_threads <= 1 so parallel R
  // workers (for example via future) never spawn nested OpenMP threads.
  if (n_threads <= 1 || work_units <= 1) {
    return 1;
  }
  const int max_t = omp_get_max_threads();
  const int target = std::min(n_threads, max_t);
  if (target <= 1 || total_work < min_work) {
    return 1;
  }
  return std::min(target, work_units);
#else
  (void)n_threads;
  (void)work_units;
  (void)total_work;
  (void)min_work;
  return 1;
#endif
}

inline double cumulative_to_categories_ptr(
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

struct DedupColRef {
  int kind = 0;  // 0 = int/lgl/factor, 1 = double, 2 = char
  const int* iptr = nullptr;
  const double* dptr = nullptr;
  SEXP sexp = R_NilValue;
};

inline uint64_t canonical_double_bits(const double v) {
  if (v == 0.0) {
    return 0ULL;  // Canonicalize -0.0 to +0.0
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

// Records which profiles have crossed cut-points and the lowest probability.
struct CrossedThresholds {
  explicit CrossedThresholds(const int profiles) : crossed(profiles, false) {}

  void record(const int profile, const double probability) {
    if (!crossed[profile]) {
      crossed[profile] = true;
      ++count;
    }
    minimum = std::min(minimum, probability);
  }

  // Marks `out` with the 1-based profiles and the lowest probability, which
  // the R wrappers in R/sops-native.R turn into an error.
  void mark(writable::doubles& out) const {
    if (count == 0) {
      return;
    }
    writable::integers profiles(count);
    int position = 0;
    for (int i = 0; i < static_cast<int>(crossed.size()); ++i) {
      if (crossed[i]) {
        profiles[position++] = i + 1;
      }
    }
    out.attr("crossed_profiles") = profiles;
    out.attr("minimum_probability") = writable::doubles({minimum});
  }

  std::vector<bool> crossed;
  int count = 0;
  double minimum = 0.0;
};

// Category probabilities from reverse cumulative probabilities
// cumulative[k] = P(Y >= k + 2), k = 0..states - 2. Returns the lowest raw
// probability, then clips rounding negatives to zero. `total` receives the
// clipped row sum.
double cumulative_to_categories(
    const std::vector<double>& cumulative,
    std::vector<double>& probabilities,
    double& total) {
  const int states = static_cast<int>(probabilities.size());
  const int thresholds = states - 1;
  probabilities[0] = 1.0 - cumulative[0];
  for (int state = 1; state < thresholds; ++state) {
    probabilities[state] = cumulative[state - 1] - cumulative[state];
  }
  probabilities[states - 1] = cumulative[thresholds - 1];
  double minimum = probabilities[0];
  total = 0.0;
  for (int state = 0; state < states; ++state) {
    minimum = std::min(minimum, probabilities[state]);
    probabilities[state] = std::max(0.0, probabilities[state]);
    total += probabilities[state];
  }
  return minimum;
}

}  // namespace

[[cpp11::register]] doubles cpp_markov_update_logits(
    doubles_matrix<> previous,
    doubles_matrix<> logits,
    integers non_absorb,
    integers absorb) {
  const int n = previous.nrow();
  const int states = previous.ncol();
  const int thresholds = states - 1;
  const int origins = non_absorb.size();
  validate_state_partition(non_absorb, absorb, states);
  if (logits.nrow() != n * origins || logits.ncol() != thresholds) {
    cpp11::stop("Logit workspace dimensions do not match the SOP state plan.");
  }

  writable::doubles out(checked_product({n, states}));
  std::fill(out.begin(), out.end(), 0.0);
  out.attr("dim") = writable::integers({n, states});
  auto output_index = [n](const int i, const int state) -> R_xlen_t {
    return static_cast<R_xlen_t>(i) + static_cast<R_xlen_t>(n) * state;
  };
  std::vector<double> probabilities(states, 0.0);
  std::vector<double> cumulative(thresholds, 0.0);
  CrossedThresholds crossed(n);

  for (int origin_pos = 0; origin_pos < origins; ++origin_pos) {
    const int origin = non_absorb[origin_pos] - 1;
    const int row_offset = origin_pos * n;
    for (int i = 0; i < n; ++i) {
      // Every row is checked for crossed cut-points, including previous
      // states the patient cannot be in at this visit, as the reference
      // engine does.
      const int row = row_offset + i;
      for (int threshold = 0; threshold < thresholds; ++threshold) {
        cumulative[threshold] = stable_logistic(logits(row, threshold));
      }
      double total = 0.0;
      const double minimum =
        cumulative_to_categories(cumulative, probabilities, total);
      if (minimum < -kCrossedTolerance) {
        crossed.record(i, minimum);
      }
      const double mass = previous(i, origin);
      if (mass == 0.0) {
        continue;
      }
      if (!std::isfinite(total) || total <= 0.0) {
        cpp11::stop("Invalid transition probabilities in native SOP propagation.");
      }
      const double scale = mass / total;
      for (int target = 0; target < states; ++target) {
        out[output_index(i, target)] += probabilities[target] * scale;
      }
    }
    if ((origin_pos & 7) == 0) {
      cpp11::check_user_interrupt();
    }
  }

  for (R_xlen_t a_pos = 0; a_pos < absorb.size(); ++a_pos) {
    const int state = absorb[a_pos] - 1;
    for (int i = 0; i < n; ++i) {
      out[output_index(i, state)] += previous(i, state);
    }
  }
  crossed.mark(out);
  return out;
}

[[cpp11::register]] doubles cpp_markov_update_po(
    doubles_matrix<> previous,
    doubles scalar_predictor,
    doubles cutpoints,
    integers non_absorb,
    integers absorb) {
  const int n = previous.nrow();
  const int states = previous.ncol();
  const int thresholds = states - 1;
  const int origins = non_absorb.size();
  validate_state_partition(non_absorb, absorb, states);
  if (scalar_predictor.size() != checked_product({n, origins}) ||
      cutpoints.size() != thresholds) {
    cpp11::stop("PO predictor dimensions do not match the SOP state plan.");
  }

  writable::doubles out(checked_product({n, states}));
  std::fill(out.begin(), out.end(), 0.0);
  out.attr("dim") = writable::integers({n, states});
  auto output_index = [n](const int i, const int state) -> R_xlen_t {
    return static_cast<R_xlen_t>(i) + static_cast<R_xlen_t>(n) * state;
  };
  std::vector<double> probabilities(states, 0.0);
  std::vector<double> cumulative(thresholds, 0.0);
  CrossedThresholds crossed(n);

  for (int origin_pos = 0; origin_pos < origins; ++origin_pos) {
    const int origin = non_absorb[origin_pos] - 1;
    const R_xlen_t row_offset = static_cast<R_xlen_t>(origin_pos) * n;
    for (int i = 0; i < n; ++i) {
      // With one slope for all cut-points they cross only when the cut-points
      // themselves are out of order; rows are checked like the logit kernel.
      const double scalar = scalar_predictor[row_offset + i];
      for (int threshold = 0; threshold < thresholds; ++threshold) {
        cumulative[threshold] = stable_logistic(cutpoints[threshold] + scalar);
      }
      double total = 0.0;
      const double minimum =
        cumulative_to_categories(cumulative, probabilities, total);
      if (minimum < -kCrossedTolerance) {
        crossed.record(i, minimum);
      }
      const double mass = previous(i, origin);
      if (mass == 0.0) {
        continue;
      }
      if (!std::isfinite(total) || total <= 0.0) {
        cpp11::stop("Invalid transition probabilities in native PO propagation.");
      }
      const double scale = mass / total;
      for (int target = 0; target < states; ++target) {
        out[output_index(i, target)] += probabilities[target] * scale;
      }
    }
    if ((origin_pos & 7) == 0) {
      cpp11::check_user_interrupt();
    }
  }

  for (R_xlen_t a_pos = 0; a_pos < absorb.size(); ++a_pos) {
    const int state = absorb[a_pos] - 1;
    for (int i = 0; i < n; ++i) {
      out[output_index(i, state)] += previous(i, state);
    }
  }
  crossed.mark(out);
  return out;
}

namespace {

enum class DeltaFailureCode : int {
  none = 0,
  nonfinite_probability = 1,
  crossed_probability = 2,
  probability_mass = 3,
  derivative_mass = 4,
  sop_probability_mass = 5,
  sop_derivative_mass = 6
};

struct DeltaFailure {
  DeltaFailureCode code = DeltaFailureCode::none;
  int visit = 0;
  int origin = 0;
  double value = 0.0;
};

bool delta_category_probabilities(
    const doubles_matrix<>& design,
    const int row,
    const doubles_matrix<>& gamma,
    const doubles_matrix<>& coefficient_map,
    const int intercept,
    std::vector<double>& probabilities,
    std::vector<double>& derivatives,
    std::vector<double>& cumulative,
    std::vector<double>& cumulative_derivatives,
    std::vector<double>& slope_derivatives,
    DeltaFailure& failure) {
  const int thresholds = gamma.nrow();
  const int columns = gamma.ncol();
  const int states = thresholds + 1;
  const int coefficients = coefficient_map.ncol();

  const double intercept_value = design(row, intercept);
  double scalar_predictor = 0.0;
  std::fill(slope_derivatives.begin(), slope_derivatives.end(), 0.0);
  for (int column = 0; column < columns; ++column) {
    if (column == intercept) {
      continue;
    }
    const double design_value = design(row, column);
    scalar_predictor += design_value * gamma(0, column);
    const int map_row = thresholds * column;
    for (int coefficient = 0; coefficient < coefficients; ++coefficient) {
      slope_derivatives[coefficient] +=
        design_value * coefficient_map(map_row, coefficient);
    }
  }

  for (int threshold = 0; threshold < thresholds; ++threshold) {
    const double eta = scalar_predictor +
      intercept_value * gamma(threshold, intercept);
    const double cumulative_probability = stable_logistic(eta);
    if (!std::isfinite(cumulative_probability)) {
      failure.code = DeltaFailureCode::nonfinite_probability;
      failure.value = cumulative_probability;
      return false;
    }
    cumulative[threshold] = cumulative_probability;
    const double logistic_derivative =
      cumulative_probability * (1.0 - cumulative_probability);
    for (int coefficient = 0; coefficient < coefficients; ++coefficient) {
      const int map_row = threshold + thresholds * intercept;
      const double eta_derivative = slope_derivatives[coefficient] +
        intercept_value * coefficient_map(map_row, coefficient);
      cumulative_derivatives[threshold + thresholds * coefficient] =
        logistic_derivative * eta_derivative;
    }
  }

  probabilities[0] = 1.0 - cumulative[0];
  for (int state = 1; state < thresholds; ++state) {
    probabilities[state] = cumulative[state - 1] - cumulative[state];
  }
  probabilities[states - 1] = cumulative[thresholds - 1];

  double minimum_probability = probabilities[0];
  double probability_sum = probabilities[0];
  for (int state = 1; state < states; ++state) {
    if (!std::isfinite(probabilities[state])) {
      failure.code = DeltaFailureCode::nonfinite_probability;
      failure.value = probabilities[state];
      return false;
    }
    minimum_probability = std::min(minimum_probability, probabilities[state]);
    probability_sum += probabilities[state];
  }
  if (minimum_probability < -kCrossedTolerance) {
    failure.code = DeltaFailureCode::crossed_probability;
    failure.value = minimum_probability;
    return false;
  }
  if (std::abs(probability_sum - 1.0) > 1e-12) {
    failure.code = DeltaFailureCode::probability_mass;
    failure.value = probability_sum - 1.0;
    return false;
  }

  for (int coefficient = 0; coefficient < coefficients; ++coefficient) {
    const int derivative_offset = states * coefficient;
    const int cumulative_offset = thresholds * coefficient;
    derivatives[derivative_offset] =
      -cumulative_derivatives[cumulative_offset];
    for (int state = 1; state < thresholds; ++state) {
      derivatives[derivative_offset + state] =
        cumulative_derivatives[cumulative_offset + state - 1] -
        cumulative_derivatives[cumulative_offset + state];
    }
    derivatives[derivative_offset + states - 1] =
      cumulative_derivatives[cumulative_offset + thresholds - 1];

    double derivative_sum = 0.0;
    double derivative_scale = 0.0;
    for (int state = 0; state < states; ++state) {
      derivative_sum += derivatives[derivative_offset + state];
      derivative_scale += std::abs(derivatives[derivative_offset + state]);
    }
    if (std::abs(derivative_sum) > 1e-12 + 1e-12 * derivative_scale) {
      failure.code = DeltaFailureCode::derivative_mass;
      failure.value = derivative_sum;
      return false;
    }
  }
  return true;
}

}  // namespace

// Contract with run_sop_delta_plan() and the test-only R oracle:
// - Matrices/arrays use R column-major order: patient, visit, state, coefficient.
// - State and origin indices are one-based; origin_positions selects patient
//   blocks in transition rows. The first visit uses only initial_design.
// - Absorbing states carry probability AND derivatives unchanged; other states
//   propagate both product-rule terms. No clipping or renormalization is allowed.
// - Groups are contiguous equal-sized patient blocks, averaged at every visit;
//   retained individual probabilities preserve the original patient order.
// Recursion changes must update helper-sops-delta-oracle.R and parity tests.
[[cpp11::register]] list cpp_run_sop_delta(
    doubles_matrix<> initial_design,
    list transition_designs,
    doubles_matrix<> gamma,
    doubles_matrix<> coefficient_map,
    integers origin_positions,
    integers non_absorb,
    integers absorb,
    int intercept,
    int group_size,
    bool retain_individual_probabilities) {
  const int observations = initial_design.nrow();
  const int columns = initial_design.ncol();
  const int thresholds = gamma.nrow();
  const int states = thresholds + 1;
  const int coefficients = coefficient_map.ncol();
  const int times = transition_designs.size();
  const bool grouped = group_size > 0;

  if (observations < 1 || columns < 1 || thresholds < 1 ||
      coefficients < 1 || times < 1) {
    cpp11::stop("Native analytical SOP dimensions must be positive.");
  }
  if (gamma.ncol() != columns ||
      coefficient_map.nrow() != thresholds * columns) {
    cpp11::stop("Native analytical SOP coefficient dimensions do not align.");
  }
  if (intercept < 1 || intercept > columns) {
    cpp11::stop("Native analytical SOP intercept position is invalid.");
  }
  const int intercept_index = intercept - 1;
  validate_state_partition(non_absorb, absorb, states);
  if (origin_positions.size() != non_absorb.size()) {
    cpp11::stop("Native analytical SOP origin positions do not align.");
  }
  if (group_size < 0 ||
      (grouped && observations % group_size != 0) ||
      (!grouped && retain_individual_probabilities)) {
    cpp11::stop("Native analytical SOP grouping is invalid.");
  }

  const int output_observations = grouped ? observations / group_size : observations;
  writable::doubles output_probabilities(
    checked_product({output_observations, times, states})
  );
  writable::doubles output_jacobian(
    checked_product({output_observations, times, states, coefficients})
  );
  std::fill(output_probabilities.begin(), output_probabilities.end(), 0.0);
  std::fill(output_jacobian.begin(), output_jacobian.end(), 0.0);
  output_probabilities.attr("dim") =
    writable::integers({output_observations, times, states});
  output_jacobian.attr("dim") = writable::integers(
    {output_observations, times, states, coefficients}
  );

  writable::doubles individual_probabilities(
    retain_individual_probabilities
      ? checked_product({observations, times, states})
      : 0
  );
  if (retain_individual_probabilities) {
    std::fill(
      individual_probabilities.begin(),
      individual_probabilities.end(),
      0.0
    );
    individual_probabilities.attr("dim") =
      writable::integers({observations, times, states});
  }

  const R_xlen_t probability_workspace_size =
    checked_product({observations, states});
  const R_xlen_t jacobian_workspace_size =
    checked_product({observations, states, coefficients});
  std::vector<double> current_probability(probability_workspace_size, 0.0);
  std::vector<double> next_probability(probability_workspace_size, 0.0);
  std::vector<double> current_jacobian(jacobian_workspace_size, 0.0);
  std::vector<double> next_jacobian(jacobian_workspace_size, 0.0);
  std::vector<double> category_probability(states, 0.0);
  std::vector<double> category_derivative(states * coefficients, 0.0);
  std::vector<double> cumulative(thresholds, 0.0);
  std::vector<double> cumulative_derivative(thresholds * coefficients, 0.0);
  std::vector<double> slope_derivative(coefficients, 0.0);
  DeltaFailure failure;

  auto probability_index = [observations](
      const int observation,
      const int state) -> R_xlen_t {
    return static_cast<R_xlen_t>(observation) +
      static_cast<R_xlen_t>(observations) * state;
  };
  auto jacobian_index = [observations, states](
      const int observation,
      const int state,
      const int coefficient) -> R_xlen_t {
    return static_cast<R_xlen_t>(observation) +
      static_cast<R_xlen_t>(observations) * state +
      static_cast<R_xlen_t>(observations) * states * coefficient;
  };
  auto output_probability_index = [output_observations, times](
      const int observation,
      const int visit,
      const int state) -> R_xlen_t {
    return static_cast<R_xlen_t>(observation) +
      static_cast<R_xlen_t>(output_observations) * visit +
      static_cast<R_xlen_t>(output_observations) * times * state;
  };
  auto output_jacobian_index = [output_observations, times, states](
      const int observation,
      const int visit,
      const int state,
      const int coefficient) -> R_xlen_t {
    return static_cast<R_xlen_t>(observation) +
      static_cast<R_xlen_t>(output_observations) * visit +
      static_cast<R_xlen_t>(output_observations) * times * state +
      static_cast<R_xlen_t>(output_observations) * times * states * coefficient;
  };
  auto individual_probability_index = [observations, times](
      const int observation,
      const int visit,
      const int state) -> R_xlen_t {
    return static_cast<R_xlen_t>(observation) +
      static_cast<R_xlen_t>(observations) * visit +
      static_cast<R_xlen_t>(observations) * times * state;
  };

  auto retain_visit = [&](const int visit) {
    const double scale = grouped ? 1.0 / group_size : 1.0;
    for (int observation = 0; observation < observations; ++observation) {
      const int output_observation = grouped
        ? observation / group_size
        : observation;
      for (int state = 0; state < states; ++state) {
        const double probability =
          current_probability[probability_index(observation, state)];
        output_probabilities[output_probability_index(
          output_observation,
          visit,
          state
        )] += probability * scale;
        if (retain_individual_probabilities) {
          individual_probabilities[individual_probability_index(
            observation,
            visit,
            state
          )] = probability;
        }
        for (int coefficient = 0; coefficient < coefficients; ++coefficient) {
          output_jacobian[output_jacobian_index(
            output_observation,
            visit,
            state,
            coefficient
          )] += current_jacobian[jacobian_index(
            observation,
            state,
            coefficient
          )] * scale;
        }
      }
    }
  };

  for (int observation = 0; observation < observations; ++observation) {
    DeltaFailure row_failure;
    if (!delta_category_probabilities(
          initial_design,
          observation,
          gamma,
          coefficient_map,
          intercept_index,
          category_probability,
          category_derivative,
          cumulative,
          cumulative_derivative,
          slope_derivative,
          row_failure)) {
      row_failure.visit = 1;
      if (row_failure.code == DeltaFailureCode::crossed_probability) {
        if (failure.code == DeltaFailureCode::none ||
            row_failure.value < failure.value) {
          failure = row_failure;
        }
        continue;
      }
      failure = row_failure;
      break;
    }
    if (failure.code == DeltaFailureCode::crossed_probability) {
      continue;
    }
    for (int state = 0; state < states; ++state) {
      current_probability[probability_index(observation, state)] =
        category_probability[state];
      for (int coefficient = 0; coefficient < coefficients; ++coefficient) {
        current_jacobian[jacobian_index(observation, state, coefficient)] =
          category_derivative[state + states * coefficient];
      }
    }
  }
  if (failure.code == DeltaFailureCode::none) {
    retain_visit(0);
  }

  for (int visit = 1;
       visit < times && failure.code == DeltaFailureCode::none;
       ++visit) {
    SEXP design_sexp = transition_designs[visit];
    if (design_sexp == R_NilValue) {
      cpp11::stop("Native analytical SOP transition design is missing.");
    }
    doubles_matrix<> transition_design(design_sexp);
    if (transition_design.ncol() != columns) {
      cpp11::stop("Native analytical SOP transition columns do not align.");
    }
    std::fill(next_probability.begin(), next_probability.end(), 0.0);
    std::fill(next_jacobian.begin(), next_jacobian.end(), 0.0);

    for (R_xlen_t absorb_position = 0;
         absorb_position < absorb.size();
         ++absorb_position) {
      const int state = absorb[absorb_position] - 1;
      for (int observation = 0; observation < observations; ++observation) {
        next_probability[probability_index(observation, state)] +=
          current_probability[probability_index(observation, state)];
        for (int coefficient = 0; coefficient < coefficients; ++coefficient) {
          next_jacobian[jacobian_index(observation, state, coefficient)] +=
            current_jacobian[jacobian_index(observation, state, coefficient)];
        }
      }
    }

    for (R_xlen_t origin_position = 0;
         origin_position < non_absorb.size() &&
           failure.code == DeltaFailureCode::none;
         ++origin_position) {
      const int origin = non_absorb[origin_position] - 1;
      const int design_origin = origin_positions[origin_position] - 1;
      if (design_origin < 0) {
        cpp11::stop("Native analytical SOP origin position is invalid.");
      }
      const R_xlen_t row_offset =
        static_cast<R_xlen_t>(design_origin) * observations;
      if (row_offset + observations > transition_design.nrow()) {
        cpp11::stop("Native analytical SOP transition rows do not align.");
      }

      DeltaFailure origin_failure;
      for (int observation = 0; observation < observations; ++observation) {
        DeltaFailure row_failure;
        if (!delta_category_probabilities(
              transition_design,
              row_offset + observation,
              gamma,
              coefficient_map,
              intercept_index,
              category_probability,
              category_derivative,
              cumulative,
              cumulative_derivative,
              slope_derivative,
              row_failure)) {
          row_failure.visit = visit + 1;
          row_failure.origin = origin + 1;
          if (row_failure.code == DeltaFailureCode::crossed_probability) {
            if (origin_failure.code == DeltaFailureCode::none ||
                row_failure.value < origin_failure.value) {
              origin_failure = row_failure;
            }
            continue;
          }
          origin_failure = row_failure;
          break;
        }
        if (origin_failure.code == DeltaFailureCode::crossed_probability) {
          continue;
        }

        const double origin_probability =
          current_probability[probability_index(observation, origin)];
        for (int destination = 0; destination < states; ++destination) {
          const double transition_probability =
            category_probability[destination];
          next_probability[probability_index(observation, destination)] +=
            origin_probability * transition_probability;
          for (int coefficient = 0;
               coefficient < coefficients;
               ++coefficient) {
            next_jacobian[jacobian_index(
              observation,
              destination,
              coefficient
            )] +=
              current_jacobian[jacobian_index(
                observation,
                origin,
                coefficient
              )] * transition_probability +
              origin_probability * category_derivative[
                destination + states * coefficient
              ];
          }
        }
      }
      if (origin_failure.code != DeltaFailureCode::none) {
        failure = origin_failure;
        break;
      }
      if ((origin_position & 7) == 0) {
        cpp11::check_user_interrupt();
      }
    }

    for (int observation = 0;
         observation < observations &&
           failure.code == DeltaFailureCode::none;
         ++observation) {
      double probability_sum = 0.0;
      for (int state = 0; state < states; ++state) {
        probability_sum +=
          next_probability[probability_index(observation, state)];
      }
      if (std::abs(probability_sum - 1.0) > 1e-10) {
        failure.code = DeltaFailureCode::sop_probability_mass;
        failure.visit = visit + 1;
        failure.value = probability_sum - 1.0;
        break;
      }
      for (int coefficient = 0; coefficient < coefficients; ++coefficient) {
        double derivative_sum = 0.0;
        double derivative_scale = 0.0;
        for (int state = 0; state < states; ++state) {
          const double derivative = next_jacobian[jacobian_index(
            observation,
            state,
            coefficient
          )];
          derivative_sum += derivative;
          derivative_scale += std::abs(derivative);
        }
        if (std::abs(derivative_sum) > 1e-10 + 1e-12 * derivative_scale) {
          failure.code = DeltaFailureCode::sop_derivative_mass;
          failure.visit = visit + 1;
          failure.value = derivative_sum;
          break;
        }
      }
    }

    if (failure.code == DeltaFailureCode::none) {
      current_probability.swap(next_probability);
      current_jacobian.swap(next_jacobian);
      retain_visit(visit);
    }
  }

  writable::integers status({
    static_cast<int>(failure.code),
    failure.visit,
    failure.origin
  });
  return writable::list({
    "probabilities"_nm = output_probabilities,
    "jacobian"_nm = output_jacobian,
    "individual_probabilities"_nm = individual_probabilities,
    "status"_nm = status,
    "value"_nm = writable::doubles({failure.value})
  });
}

[[cpp11::register]] integers cpp_sample_categorical_rows(
    doubles_matrix<> probabilities) {
  const int observations = probabilities.nrow();
  const int categories = probabilities.ncol();
  if (categories < 1) {
    cpp11::stop("Categorical sampling requires at least one category.");
  }
  std::vector<double> totals(observations, 0.0);
  for (int i = 0; i < observations; ++i) {
    double total = 0.0;
    for (int category = 0; category < categories; ++category) {
      const double probability = probabilities(i, category);
      if (!std::isfinite(probability) || probability < 0.0) {
        cpp11::stop("Categorical probabilities must be finite and non-negative.");
      }
      total += probability;
    }
    if (!std::isfinite(total) || total <= 0.0) {
      cpp11::stop("Categorical probability rows must have positive mass.");
    }
    totals[i] = total;
  }

  writable::integers out(observations);
  GetRNGstate();
  for (int i = 0; i < observations; ++i) {
    const double draw = unif_rand() * totals[i];
    double cumulative = 0.0;
    int selected = categories;
    for (int category = 0; category < categories; ++category) {
      cumulative += probabilities(i, category);
      if (draw <= cumulative) {
        selected = category + 1;
        break;
      }
    }
    out[i] = selected;
  }
  PutRNGstate();
  return out;
}

[[cpp11::register]] doubles cpp_reduce_sops_draws(
    doubles values,
    int draws,
    int observations,
    int times,
    int states,
    integers groups,
    int group_count,
    int n_threads) {
  const R_xlen_t expected = checked_product({draws, observations, times, states});
  if (values.size() != expected || groups.size() != observations || group_count < 1) {
    cpp11::stop("Posterior SOP dimensions and grouping indices are not aligned.");
  }
  const R_xlen_t out_size = checked_product({draws, group_count, times, states});
  writable::doubles out(out_size);
  std::fill(out.begin(), out.end(), 0.0);
  std::vector<int> counts(static_cast<size_t>(group_count), 0);
  std::vector<int> group_idx(static_cast<size_t>(observations), 0);
  for (int i = 0; i < observations; ++i) {
    const int group = groups[i];
    if (group == NA_INTEGER || group < 1 || group > group_count) {
      cpp11::stop("Invalid or missing SOP grouping index.");
    }
    const int g = group - 1;
    group_idx[static_cast<size_t>(i)] = g;
    counts[static_cast<size_t>(g)] += 1;
  }

  const double* val_ptr = (expected > 0) ? REAL(static_cast<SEXP>(values)) : nullptr;
  double* out_ptr = (out_size > 0) ? REAL(static_cast<SEXP>(out)) : nullptr;
  const int* grp_ptr = (observations > 0) ? group_idx.data() : nullptr;
  const int* cnt_ptr = counts.data();
  auto input_index = [draws, observations, times](
      const int d, const int i, const int t, const int k) -> R_xlen_t {
    return static_cast<R_xlen_t>(d) +
      static_cast<R_xlen_t>(draws) * i +
      static_cast<R_xlen_t>(draws) * observations * t +
      static_cast<R_xlen_t>(draws) * observations * times * k;
  };
  auto output_index = [draws, group_count, times](
      const int d, const int g, const int t, const int k) -> R_xlen_t {
    return static_cast<R_xlen_t>(d) +
      static_cast<R_xlen_t>(draws) * g +
      static_cast<R_xlen_t>(draws) * group_count * t +
      static_cast<R_xlen_t>(draws) * group_count * times * k;
  };

  const int threads = resolve_sop_threads(n_threads, draws, expected);
  (void)threads;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (threads > 1)
#endif
  {
#ifdef _OPENMP
    const int tid = omp_get_thread_num();
    const int nt = omp_get_num_threads();
#else
    const int tid = 0;
    const int nt = 1;
#endif
    const int d_begin = static_cast<int>((static_cast<R_xlen_t>(draws) * tid) / nt);
    const int d_end = static_cast<int>((static_cast<R_xlen_t>(draws) * (tid + 1)) / nt);
    for (int i = 0; i < observations; ++i) {
      const int g = grp_ptr[i];
      for (int k = 0; k < states; ++k) {
        for (int t = 0; t < times; ++t) {
          const R_xlen_t in_base = input_index(0, i, t, k);
          const R_xlen_t out_base = output_index(0, g, t, k);
          for (int d = d_begin; d < d_end; ++d) {
            out_ptr[out_base + d] += val_ptr[in_base + d];
          }
        }
      }
    }
    for (int g = 0; g < group_count; ++g) {
      if (cnt_ptr[g] == 0) {
        continue;
      }
      const double scale = 1.0 / static_cast<double>(cnt_ptr[g]);
      for (int k = 0; k < states; ++k) {
        for (int t = 0; t < times; ++t) {
          const R_xlen_t out_base = output_index(0, g, t, k);
          for (int d = d_begin; d < d_end; ++d) {
            out_ptr[out_base + d] *= scale;
          }
        }
      }
    }
  }
  out.attr("dim") = writable::integers({draws, group_count, times, states});
  return out;
}

[[cpp11::register]] doubles cpp_markov_update_draws(
    doubles previous,
    doubles transition,
    int draws,
    int observations,
    int states,
    integers non_absorb,
    integers absorb,
    int n_threads) {
  const R_xlen_t state_size = checked_product({draws, observations, states});
  const int origins = non_absorb.size();
  const R_xlen_t transition_size =
    checked_product({draws, observations, origins, states});
  if (previous.size() != state_size || transition.size() != transition_size) {
    cpp11::stop("Posterior transition dimensions do not match the SOP state plan.");
  }
  validate_state_partition(non_absorb, absorb, states);
  writable::doubles out(state_size);
  std::fill(out.begin(), out.end(), 0.0);

  const double* prev_ptr = (state_size > 0) ? REAL(static_cast<SEXP>(previous)) : nullptr;
  const double* trans_ptr = (transition_size > 0) ? REAL(static_cast<SEXP>(transition)) : nullptr;
  double* out_ptr = (state_size > 0) ? REAL(static_cast<SEXP>(out)) : nullptr;
  const int n_absorb = static_cast<int>(absorb.size());
  const int* non_abs_ptr = (origins > 0) ? INTEGER(static_cast<SEXP>(non_absorb)) : nullptr;
  const int* abs_ptr = (n_absorb > 0) ? INTEGER(static_cast<SEXP>(absorb)) : nullptr;
  auto state_index = [draws, observations](
      const int d, const int i, const int k) -> R_xlen_t {
    return static_cast<R_xlen_t>(d) +
      static_cast<R_xlen_t>(draws) * i +
      static_cast<R_xlen_t>(draws) * observations * k;
  };
  auto trans_index = [draws, observations, origins](
      const int d, const int i, const int origin_pos, const int target) -> R_xlen_t {
    const R_xlen_t rows = static_cast<R_xlen_t>(observations) * origins;
    return static_cast<R_xlen_t>(d) +
      static_cast<R_xlen_t>(draws) * (origin_pos * observations + i) +
      static_cast<R_xlen_t>(draws) * rows * target;
  };

  const int threads = resolve_sop_threads(n_threads, draws, transition_size);
  (void)threads;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (threads > 1)
#endif
  {
#ifdef _OPENMP
    const int tid = omp_get_thread_num();
    const int nt = omp_get_num_threads();
#else
    const int tid = 0;
    const int nt = 1;
#endif
    const int d_begin = static_cast<int>((static_cast<R_xlen_t>(draws) * tid) / nt);
    const int d_end = static_cast<int>((static_cast<R_xlen_t>(draws) * (tid + 1)) / nt);
    for (int origin_pos = 0; origin_pos < origins; ++origin_pos) {
      const int origin = non_abs_ptr[origin_pos] - 1;
      for (int target = 0; target < states; ++target) {
        for (int i = 0; i < observations; ++i) {
          const R_xlen_t out_base = state_index(0, i, target);
          const R_xlen_t prev_base = state_index(0, i, origin);
          const R_xlen_t trans_base = trans_index(0, i, origin_pos, target);
          for (int d = d_begin; d < d_end; ++d) {
            out_ptr[out_base + d] += prev_ptr[prev_base + d] * trans_ptr[trans_base + d];
          }
        }
      }
    }
    for (int a_pos = 0; a_pos < n_absorb; ++a_pos) {
      const int state = abs_ptr[a_pos] - 1;
      for (int i = 0; i < observations; ++i) {
        const R_xlen_t base = state_index(0, i, state);
        for (int d = d_begin; d < d_end; ++d) {
          out_ptr[base + d] += prev_ptr[base + d];
        }
      }
    }
  }
  out.attr("dim") = writable::integers({draws, observations, states});
  return out;
}

[[cpp11::register]] doubles cpp_markov_update_second_order(
    doubles previous,
    doubles transition,
    int observations,
    int states,
    integers older,
    integers current,
    integers absorb) {
  const int pairs = older.size();
  if (current.size() != pairs) {
    cpp11::stop("Second-order state-pair indices are not aligned.");
  }
  const R_xlen_t joint_size = checked_product({observations, states, states});
  const R_xlen_t transition_size =
    checked_product({observations, pairs, states});
  if (previous.size() != joint_size || transition.size() != transition_size) {
    cpp11::stop("Second-order transition dimensions do not match the state plan.");
  }
  for (int pair = 0; pair < pairs; ++pair) {
    if (older[pair] < 1 || older[pair] > states ||
        current[pair] < 1 || current[pair] > states) {
      cpp11::stop("Second-order state-pair index is out of range.");
    }
  }
  for (R_xlen_t pos = 0; pos < absorb.size(); ++pos) {
    if (absorb[pos] < 1 || absorb[pos] > states) {
      cpp11::stop("Absorbing state index is out of range.");
    }
  }

  writable::doubles out(joint_size);
  std::fill(out.begin(), out.end(), 0.0);
  auto joint_index = [observations, states](
      const int i, const int older_state, const int current_state) -> R_xlen_t {
    return static_cast<R_xlen_t>(i) +
      static_cast<R_xlen_t>(observations) * older_state +
      static_cast<R_xlen_t>(observations) * states * current_state;
  };
  auto transition_index = [observations, pairs](
      const int i, const int pair, const int target) -> R_xlen_t {
    return static_cast<R_xlen_t>(i) +
      static_cast<R_xlen_t>(observations) * pair +
      static_cast<R_xlen_t>(observations) * pairs * target;
  };

  for (int pair = 0; pair < pairs; ++pair) {
    const int h = older[pair] - 1;
    const int j = current[pair] - 1;
    for (int target = 0; target < states; ++target) {
      for (int i = 0; i < observations; ++i) {
        out[joint_index(i, j, target)] +=
          previous[joint_index(i, h, j)] *
          transition[transition_index(i, pair, target)];
      }
    }
    if ((pair & 7) == 0) {
      cpp11::check_user_interrupt();
    }
  }

  for (R_xlen_t pos = 0; pos < absorb.size(); ++pos) {
    const int j = absorb[pos] - 1;
    for (int h = 0; h < states; ++h) {
      for (int i = 0; i < observations; ++i) {
        out[joint_index(i, j, j)] += previous[joint_index(i, h, j)];
      }
    }
  }
  out.attr("dim") = writable::integers({observations, states, states});
  return out;
}

[[cpp11::register]] doubles cpp_blrm_probabilities(
    doubles base_eta,
    doubles intercepts,
    doubles threshold_eta,
    doubles threshold_scale,
    int draws,
    int observations,
    int thresholds,
    int n_threads) {
  const R_xlen_t eta_size = checked_product({draws, observations});
  const R_xlen_t intercept_size = checked_product({draws, thresholds});
  if (base_eta.size() != eta_size || intercepts.size() != intercept_size) {
    cpp11::stop("BLRM predictor dimensions do not match the posterior plan.");
  }
  const bool partial = threshold_eta.size() != 0 || threshold_scale.size() != 0;
  if (partial &&
      (threshold_eta.size() != eta_size || threshold_scale.size() != thresholds)) {
    cpp11::stop("BLRM partial-PO dimensions do not match the posterior plan.");
  }
  const int states = thresholds + 1;
  const R_xlen_t out_size = checked_product({draws, observations, states});
  writable::doubles out(out_size);
  const double* base_ptr = (eta_size > 0) ? REAL(static_cast<SEXP>(base_eta)) : nullptr;
  const double* int_ptr = (intercept_size > 0) ? REAL(static_cast<SEXP>(intercepts)) : nullptr;
  const double* thr_eta_ptr = (partial && eta_size > 0)
    ? REAL(static_cast<SEXP>(threshold_eta))
    : nullptr;
  const double* thr_scale_ptr = (partial && thresholds > 0)
    ? REAL(static_cast<SEXP>(threshold_scale))
    : nullptr;
  double* out_ptr = (out_size > 0) ? REAL(static_cast<SEXP>(out)) : nullptr;

  auto matrix_index = [draws](const int d, const int i) -> R_xlen_t {
    return static_cast<R_xlen_t>(d) + static_cast<R_xlen_t>(draws) * i;
  };
  auto output_index = [draws, observations](
      const int d, const int i, const int state) -> R_xlen_t {
    return static_cast<R_xlen_t>(d) +
      static_cast<R_xlen_t>(draws) * i +
      static_cast<R_xlen_t>(draws) * observations * state;
  };
  auto logistic = [](const double value) -> double {
    if (value >= 0.0) {
      const double z = std::exp(-value);
      return 1.0 / (1.0 + z);
    }
    const double z = std::exp(value);
    return z / (1.0 + z);
  };

  const int threads = resolve_sop_threads(n_threads, draws, out_size);
  std::vector<int> thread_err(static_cast<size_t>(threads), 0);
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (threads > 1)
#endif
  {
#ifdef _OPENMP
    const int tid = omp_get_thread_num();
    const int nt = omp_get_num_threads();
#else
    const int tid = 0;
    const int nt = 1;
#endif
    const int d_begin = static_cast<int>((static_cast<R_xlen_t>(draws) * tid) / nt);
    const int d_end = static_cast<int>((static_cast<R_xlen_t>(draws) * (tid + 1)) / nt);
    std::vector<double> cumulative(static_cast<size_t>(std::max(1, thresholds)));
    std::vector<double> raw(static_cast<size_t>(states));
    for (int i = 0; i < observations; ++i) {
      for (int d = d_begin; d < d_end; ++d) {
        const R_xlen_t eta_pos = matrix_index(d, i);
        for (int k = 0; k < thresholds; ++k) {
          double value = base_ptr[eta_pos] + int_ptr[matrix_index(d, k)];
          if (partial) {
            value += thr_scale_ptr[k] * thr_eta_ptr[eta_pos];
          }
          cumulative[static_cast<size_t>(k)] = logistic(value);
        }
        double total = 0.0;
        bool crossed = false;
        for (int state = 0; state < states; ++state) {
          double probability;
          if (state == 0) {
            probability = 1.0 - cumulative[0];
          } else if (state == states - 1) {
            probability = cumulative[static_cast<size_t>(thresholds - 1)];
          } else {
            probability = cumulative[static_cast<size_t>(state - 1)] -
              cumulative[static_cast<size_t>(state)];
          }
          if (probability < -kCrossedTolerance) {
            crossed = true;
          }
          raw[static_cast<size_t>(state)] = probability;
          probability = std::max(0.0, probability);
          out_ptr[output_index(d, i, state)] = probability;
          total += probability;
        }
        if (crossed) {
          // Crossed cut-points (partial proportional odds): return the raw
          // probabilities, negative values included, so that the R caller
          // reports them (check_crossed_thresholds()).
          for (int state = 0; state < states; ++state) {
            out_ptr[output_index(d, i, state)] = raw[static_cast<size_t>(state)];
          }
          continue;
        }
        if (!std::isfinite(total) || total <= 0.0) {
          thread_err[static_cast<size_t>(tid)] = 1;
          continue;
        }
        for (int state = 0; state < states; ++state) {
          out_ptr[output_index(d, i, state)] /= total;
        }
      }
    }
  }
  for (int err : thread_err) {
    if (err != 0) {
      cpp11::stop("BLRM prediction produced invalid probability mass.");
    }
  }
  out.attr("dim") = writable::integers({draws, observations, states});
  return out;
}

[[cpp11::register]] doubles cpp_markov_update_second_order_po(
    doubles previous,
    doubles scalar_predictor,
    doubles cutpoints,
    int observations,
    int states,
    integers older,
    integers current,
    integers absorb) {
  const int pairs = older.size();
  const int thresholds = states - 1;
  if (current.size() != pairs || cutpoints.size() != thresholds) {
    cpp11::stop("Second-order PO metadata does not match the state plan.");
  }
  if (previous.size() != checked_product({observations, states, states}) ||
      scalar_predictor.size() != checked_product({observations, pairs})) {
    cpp11::stop("Second-order PO dimensions do not match the state plan.");
  }
  for (int pair = 0; pair < pairs; ++pair) {
    if (older[pair] < 1 || older[pair] > states ||
        current[pair] < 1 || current[pair] > states) {
      cpp11::stop("Second-order PO state-pair index is out of range.");
    }
  }
  for (R_xlen_t pos = 0; pos < absorb.size(); ++pos) {
    if (absorb[pos] < 1 || absorb[pos] > states) {
      cpp11::stop("Second-order PO absorbing index is out of range.");
    }
  }

  writable::doubles out(checked_product({observations, states, states}));
  std::fill(out.begin(), out.end(), 0.0);
  auto joint_index = [observations, states](
      const int i, const int older_state, const int current_state) -> R_xlen_t {
    return static_cast<R_xlen_t>(i) +
      static_cast<R_xlen_t>(observations) * older_state +
      static_cast<R_xlen_t>(observations) * states * current_state;
  };
  auto scalar_index = [observations](const int i, const int pair) -> R_xlen_t {
    return static_cast<R_xlen_t>(i) +
      static_cast<R_xlen_t>(observations) * pair;
  };
  auto logistic = [](const double value) -> double {
    if (value >= 0.0) {
      const double z = std::exp(-value);
      return 1.0 / (1.0 + z);
    }
    const double z = std::exp(value);
    return z / (1.0 + z);
  };

  std::vector<double> probabilities(static_cast<size_t>(states));
  std::vector<double> cumulative(static_cast<size_t>(thresholds));
  CrossedThresholds crossed(observations);
  for (int pair = 0; pair < pairs; ++pair) {
    const int h = older[pair] - 1;
    const int j = current[pair] - 1;
    for (int i = 0; i < observations; ++i) {
      // Every history is checked for crossed cut-points, as in the
      // first-order kernels.
      const double scalar = scalar_predictor[scalar_index(i, pair)];
      for (int target = 0; target < thresholds; ++target) {
        cumulative[static_cast<size_t>(target)] =
          logistic(scalar + cutpoints[target]);
      }
      double total = 0.0;
      const double minimum =
        cumulative_to_categories(cumulative, probabilities, total);
      if (minimum < -kCrossedTolerance) {
        crossed.record(i, minimum);
      }
      const double mass = previous[joint_index(i, h, j)];
      if (mass == 0.0) {
        continue;
      }
      if (!std::isfinite(total) || total <= 0.0) {
        cpp11::stop("Second-order PO prediction produced invalid probability mass.");
      }
      for (int target = 0; target < states; ++target) {
        out[joint_index(i, j, target)] += mass *
          probabilities[static_cast<size_t>(target)] / total;
      }
    }
    if ((pair & 7) == 0) {
      cpp11::check_user_interrupt();
    }
  }
  for (R_xlen_t pos = 0; pos < absorb.size(); ++pos) {
    const int j = absorb[pos] - 1;
    for (int h = 0; h < states; ++h) {
      for (int i = 0; i < observations; ++i) {
        out[joint_index(i, j, j)] += previous[joint_index(i, h, j)];
      }
    }
  }
  out.attr("dim") = writable::integers({observations, states, states});
  crossed.mark(out);
  return out;
}

namespace {

doubles logits_to_probs_draws_impl(
    const doubles& logits,
    const int draws,
    const int observations,
    const int thresholds,
    const int n_threads) {
  if (thresholds < 1) {
    cpp11::stop("Draw logit array requires at least one threshold.");
  }
  const R_xlen_t logit_size = checked_product({draws, observations, thresholds});
  if (logits.size() != logit_size) {
    cpp11::stop("Draw logit dimensions do not match the probability plan.");
  }
  const int states = thresholds + 1;
  const R_xlen_t out_size = checked_product({draws, observations, states});
  writable::doubles out(out_size);
  const double* logit_ptr = (logit_size > 0) ? REAL(static_cast<SEXP>(logits)) : nullptr;
  double* out_ptr = (out_size > 0) ? REAL(static_cast<SEXP>(out)) : nullptr;
  const R_xlen_t draw_obs = static_cast<R_xlen_t>(draws) * observations;
  auto logit_index = [draws, draw_obs](
      const int d, const int i, const int k) -> R_xlen_t {
    return static_cast<R_xlen_t>(d) +
      static_cast<R_xlen_t>(draws) * i +
      draw_obs * k;
  };
  auto output_index = [draws, draw_obs](
      const int d, const int i, const int state) -> R_xlen_t {
    return static_cast<R_xlen_t>(d) +
      static_cast<R_xlen_t>(draws) * i +
      draw_obs * state;
  };

  const int threads = resolve_sop_threads(n_threads, draws, out_size);
  std::vector<int> thread_err(static_cast<size_t>(threads), 0);
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (threads > 1)
#endif
  {
#ifdef _OPENMP
    const int tid = omp_get_thread_num();
    const int nt = omp_get_num_threads();
#else
    const int tid = 0;
    const int nt = 1;
#endif
    const int d_begin = static_cast<int>((static_cast<R_xlen_t>(draws) * tid) / nt);
    const int d_end = static_cast<int>((static_cast<R_xlen_t>(draws) * (tid + 1)) / nt);
    std::vector<double> cumulative(static_cast<size_t>(thresholds));
    std::vector<double> raw(static_cast<size_t>(states));
    for (int i = 0; i < observations; ++i) {
      for (int d = d_begin; d < d_end; ++d) {
        bool has_nonfinite = false;
        for (int k = 0; k < thresholds; ++k) {
          const double prob = stable_logistic(logit_ptr[logit_index(d, i, k)]);
          if (!std::isfinite(prob)) {
            has_nonfinite = true;
          }
          cumulative[static_cast<size_t>(k)] = prob;
        }
        if (has_nonfinite) {
          if (thread_err[static_cast<size_t>(tid)] == 0) {
            thread_err[static_cast<size_t>(tid)] = 1;
          }
          continue;
        }
        double total = 0.0;
        bool crossed = false;
        for (int state = 0; state < states; ++state) {
          double probability;
          if (state == 0) {
            probability = 1.0 - cumulative[0];
          } else if (state == states - 1) {
            probability = cumulative[static_cast<size_t>(thresholds - 1)];
          } else {
            probability = cumulative[static_cast<size_t>(state - 1)] -
              cumulative[static_cast<size_t>(state)];
          }
          if (probability < -kCrossedTolerance) {
            crossed = true;
          }
          raw[static_cast<size_t>(state)] = probability;
          probability = std::max(0.0, probability);
          out_ptr[output_index(d, i, state)] = probability;
          total += probability;
        }
        if (crossed) {
          // Crossed cut-points (partial proportional odds): return the raw
          // probabilities, negative values included, so that the R caller
          // reports them (check_crossed_thresholds()).
          for (int state = 0; state < states; ++state) {
            out_ptr[output_index(d, i, state)] = raw[static_cast<size_t>(state)];
          }
          continue;
        }
        if (!std::isfinite(total) || total <= 0.0) {
          if (thread_err[static_cast<size_t>(tid)] == 0) {
            thread_err[static_cast<size_t>(tid)] = 2;
          }
          continue;
        }
        for (int state = 0; state < states; ++state) {
          out_ptr[output_index(d, i, state)] /= total;
        }
      }
    }
  }
  int err_code = 0;
  for (int err : thread_err) {
    if (err == 1) {
      err_code = 1;
      break;
    }
    if (err == 2 && err_code == 0) {
      err_code = 2;
    }
  }
  if (err_code == 1) {
    cpp11::stop("Draw logit prediction produced non-finite probability mass.");
  }
  if (err_code == 2) {
    cpp11::stop("Draw logit prediction produced invalid probability mass.");
  }
  out.attr("dim") = writable::integers({draws, observations, states});
  return out;
}

}  // namespace

[[cpp11::register]] doubles cpp_logits_to_probs_draws(
    doubles logits,
    int draws,
    int observations,
    int thresholds) {
  return logits_to_probs_draws_impl(logits, draws, observations, thresholds, 1);
}

[[cpp11::register]] doubles cpp_logits_to_probs_draws_mt(
    doubles logits,
    int draws,
    int observations,
    int thresholds,
    int n_threads) {
  return logits_to_probs_draws_impl(
    logits, draws, observations, thresholds, n_threads
  );
}

[[cpp11::register]] doubles cpp_markov_update_second_order_draws(
    doubles previous,
    doubles transition,
    int draws,
    int observations,
    int states,
    integers older,
    integers current,
    integers absorb,
    int n_threads) {
  const int pairs = older.size();
  if (current.size() != pairs) {
    cpp11::stop("Second-order draw state-pair indices are not aligned.");
  }
  const R_xlen_t joint_size =
    checked_product({draws, observations, states, states});
  const R_xlen_t transition_size =
    checked_product({draws, observations, pairs, states});
  if (previous.size() != joint_size || transition.size() != transition_size) {
    cpp11::stop("Second-order draw transition dimensions do not match the state plan.");
  }
  std::vector<bool> seen_absorb(static_cast<size_t>(states), false);
  for (R_xlen_t pos = 0; pos < absorb.size(); ++pos) {
    const int state = absorb[pos];
    if (state == NA_INTEGER || state < 1 || state > states ||
        seen_absorb[static_cast<size_t>(state - 1)]) {
      cpp11::stop("Second-order draw absorbing state index is invalid or duplicate.");
    }
    seen_absorb[static_cast<size_t>(state - 1)] = true;
  }
  for (int pair = 0; pair < pairs; ++pair) {
    const int h = older[pair];
    const int j = current[pair];
    if (h == NA_INTEGER || h < 1 || h > states ||
        j == NA_INTEGER || j < 1 || j > states) {
      cpp11::stop("Second-order draw state-pair index is out of range.");
    }
    if (seen_absorb[static_cast<size_t>(j - 1)]) {
      cpp11::stop("Second-order draw transition pair cannot have an absorbing current state.");
    }
  }

  writable::doubles out(joint_size);
  std::fill(out.begin(), out.end(), 0.0);
  const double* prev_ptr = (joint_size > 0) ? REAL(static_cast<SEXP>(previous)) : nullptr;
  const double* trans_ptr = (transition_size > 0) ? REAL(static_cast<SEXP>(transition)) : nullptr;
  double* out_ptr = (joint_size > 0) ? REAL(static_cast<SEXP>(out)) : nullptr;
  const int* older_ptr = (pairs > 0) ? INTEGER(static_cast<SEXP>(older)) : nullptr;
  const int* current_ptr = (pairs > 0) ? INTEGER(static_cast<SEXP>(current)) : nullptr;
  const int n_absorb = static_cast<int>(absorb.size());
  const int* absorb_ptr = (n_absorb > 0) ? INTEGER(static_cast<SEXP>(absorb)) : nullptr;
  const R_xlen_t draw_obs = static_cast<R_xlen_t>(draws) * observations;
  const R_xlen_t draw_obs_states = draw_obs * states;
  const R_xlen_t draw_obs_pairs = draw_obs * pairs;

  const int threads = resolve_sop_threads(n_threads, draws, transition_size);
  (void)threads;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (threads > 1)
#endif
  {
#ifdef _OPENMP
    const int tid = omp_get_thread_num();
    const int nt = omp_get_num_threads();
#else
    const int tid = 0;
    const int nt = 1;
#endif
    const int d_begin = static_cast<int>((static_cast<R_xlen_t>(draws) * tid) / nt);
    const int d_end = static_cast<int>((static_cast<R_xlen_t>(draws) * (tid + 1)) / nt);
    for (int pair = 0; pair < pairs; ++pair) {
      const int h = older_ptr[pair] - 1;
      const int j = current_ptr[pair] - 1;
      const R_xlen_t prev_offset = draw_obs * h + draw_obs_states * j;
      const R_xlen_t trans_pair_offset = draw_obs * pair;
      for (int target = 0; target < states; ++target) {
        const R_xlen_t out_offset = draw_obs * j + draw_obs_states * target;
        const R_xlen_t trans_offset =
          trans_pair_offset + draw_obs_pairs * target;
        for (int i = 0; i < observations; ++i) {
          const R_xlen_t row_off = static_cast<R_xlen_t>(draws) * i;
          for (int d = d_begin; d < d_end; ++d) {
            out_ptr[out_offset + row_off + d] +=
              prev_ptr[prev_offset + row_off + d] *
              trans_ptr[trans_offset + row_off + d];
          }
        }
      }
    }

    for (int pos = 0; pos < n_absorb; ++pos) {
      const int j = absorb_ptr[pos] - 1;
      const R_xlen_t out_offset = draw_obs * j + draw_obs_states * j;
      for (int h = 0; h < states; ++h) {
        const R_xlen_t prev_offset = draw_obs * h + draw_obs_states * j;
        for (int i = 0; i < observations; ++i) {
          const R_xlen_t row_off = static_cast<R_xlen_t>(draws) * i;
          for (int d = d_begin; d < d_end; ++d) {
            out_ptr[out_offset + row_off + d] += prev_ptr[prev_offset + row_off + d];
          }
        }
      }
    }
  }
  out.attr("dim") = writable::integers({draws, observations, states, states});
  return out;
}

// Exact IEEE-754 bit-level deduplication of prediction profiles across
// integer/logical/factor, double (canonicalizing -0.0 to +0.0 and separating
// NA_REAL from NaN), and character columns. O(N) open-addressing hash table
// preserving first-occurrence order; returns 1-based first_idx, map, counts.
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
        if (ref.iptr[a] != ref.iptr[b]) {
          return false;
        }
      } else if (ref.kind == 1) {
        if (canonical_double_bits(ref.dptr[a]) != canonical_double_bits(ref.dptr[b])) {
          return false;
        }
      } else {
        if (STRING_ELT(ref.sexp, a) != STRING_ELT(ref.sexp, b)) {
          return false;
        }
      }
    }
    return true;
  };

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

// Column-major [D x n_cols] draw matrix summarizer matching R's type-7
// quantiles, two-pass unbiased SD (NA_REAL when any Inf/-Inf is present or
// fewer than 2 non-NA draws), and per-column NaN counts (excluding NA_REAL).
// summary_mode: 0 = no estimate (returns numeric(0)), 1 = mean, 2 = median.
[[cpp11::register]] list cpp_summarize_draw_matrix(
    doubles_matrix<> draw_values,
    double alpha,
    bool is_perc,
    double critical,
    doubles point_estimates,
    int n_threads,
    int summary_mode) {
  const int n_draws = draw_values.nrow();
  const int n_cols = draw_values.ncol();
  if (summary_mode < 0 || summary_mode > 2) {
    cpp11::stop("`summary_mode` must be 0, 1, or 2.");
  }
  if (is_perc && (!std::isfinite(alpha) || alpha < 0.0 || alpha > 1.0)) {
    cpp11::stop("`alpha` must be a finite number in [0, 1].");
  }
  if (!is_perc && point_estimates.size() != n_cols) {
    cpp11::stop("Point estimates length does not match draw matrix columns.");
  }

  writable::doubles estimate(
    summary_mode == 0 ? static_cast<R_xlen_t>(0) : static_cast<R_xlen_t>(n_cols)
  );
  writable::doubles conf_low(n_cols);
  writable::doubles conf_high(n_cols);
  writable::doubles std_error(n_cols);
  writable::integers n_nan(n_cols);

  const double* data_ptr = (n_draws > 0 && n_cols > 0)
    ? REAL(static_cast<SEXP>(draw_values))
    : nullptr;
  const double* pt_ptr = (!is_perc && n_cols > 0)
    ? REAL(static_cast<SEXP>(point_estimates))
    : nullptr;
  double* est_out = (summary_mode != 0 && n_cols > 0)
    ? REAL(static_cast<SEXP>(estimate))
    : nullptr;
  double* lo_out = (n_cols > 0) ? REAL(static_cast<SEXP>(conf_low)) : nullptr;
  double* hi_out = (n_cols > 0) ? REAL(static_cast<SEXP>(conf_high)) : nullptr;
  double* se_out = (n_cols > 0) ? REAL(static_cast<SEXP>(std_error)) : nullptr;
  int* nan_out = (n_cols > 0) ? INTEGER(static_cast<SEXP>(n_nan)) : nullptr;

  const double p_lo = alpha * 0.5;
  const double p_hi = 1.0 - p_lo;
  const int threads = resolve_sop_threads(
    n_threads, n_cols, static_cast<R_xlen_t>(n_draws) * n_cols, 1024
  );
  (void)threads;

#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (threads > 1 && n_cols >= 16)
#endif
  {
    std::vector<double> buf(static_cast<size_t>(std::max(1, n_draws)));
    auto type7_quantile = [&](const int m, const double p, const int start_idx, int& out_lo) -> double {
      const double h = static_cast<double>(m - 1) * p;
      int lo = static_cast<int>(std::floor(h));
      int hi = static_cast<int>(std::ceil(h));
      if (lo < 0) lo = 0;
      if (lo >= m) lo = m - 1;
      if (hi < 0) hi = 0;
      if (hi >= m) hi = m - 1;
      const double f = h - static_cast<double>(lo);
      const int begin_pos = (lo >= start_idx) ? start_idx : 0;
      std::nth_element(buf.begin() + begin_pos, buf.begin() + lo, buf.begin() + m);
      const double vlo = buf[static_cast<size_t>(lo)];
      out_lo = lo;
      if (hi > lo && f > 0.0) {
        const double vhi =
          *std::min_element(buf.begin() + lo + 1, buf.begin() + m);
        return (vlo == vhi) ? vlo : ((1.0 - f) * vlo + f * vhi);
      }
      return vlo;
    };

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int j = 0; j < n_cols; ++j) {
      const double* col = data_ptr + static_cast<R_xlen_t>(j) * n_draws;
      int m = 0;
      int nan_cnt = 0;
      bool has_inf = false;
      double sum_all = 0.0;
      for (int d = 0; d < n_draws; ++d) {
        const double v = col[d];
        if (ISNAN(v)) {
          if (R_IsNaN(v)) {
            ++nan_cnt;
          }
          continue;
        }
        if (!std::isfinite(v)) {
          has_inf = true;
        }
        sum_all += v;
        buf[static_cast<size_t>(m++)] = v;
      }
      nan_out[j] = nan_cnt;

      double se = NA_REAL;
      if (!has_inf && m >= 2) {
        const double mean = sum_all / static_cast<double>(m);
        double ss = 0.0;
        for (int k = 0; k < m; ++k) {
          const double diff = buf[static_cast<size_t>(k)] - mean;
          ss += diff * diff;
        }
        se = std::sqrt(ss / static_cast<double>(m - 1));
      }
      se_out[j] = se;

      if (summary_mode == 1) {
        est_out[j] = (m == 0) ? R_NaN : (sum_all / static_cast<double>(m));
      }

      if (is_perc) {
        if (m == 0) {
          lo_out[j] = NA_REAL;
          hi_out[j] = NA_REAL;
          if (summary_mode == 2) {
            est_out[j] = NA_REAL;
          }
        } else if (m == 1) {
          lo_out[j] = buf[0];
          hi_out[j] = buf[0];
          if (summary_mode == 2) {
            est_out[j] = buf[0];
          }
        } else {
          int lo1 = 0;
          lo_out[j] = type7_quantile(m, p_lo, 0, lo1);
          int start_next = lo1;
          if (summary_mode == 2) {
            int lo_med = 0;
            est_out[j] = type7_quantile(m, 0.5, start_next, lo_med);
            if (lo_med > start_next) {
              start_next = lo_med;
            }
          }
          int lo2 = 0;
          hi_out[j] = type7_quantile(m, p_hi, start_next, lo2);
        }
      } else {
        if (summary_mode == 2) {
          if (m == 0) {
            est_out[j] = NA_REAL;
          } else if (m == 1) {
            est_out[j] = buf[0];
          } else {
            int lo_med = 0;
            est_out[j] = type7_quantile(m, 0.5, 0, lo_med);
          }
        }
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
    "estimate"_nm = estimate,
    "conf.low"_nm = conf_low,
    "conf.high"_nm = conf_high,
    "std.error"_nm = std_error,
    "n_nan"_nm = n_nan
  });
}

// Unified first-order split-design SOP kernel for point (D = 1) and multi-draw
// (D >= 1) PO and NPO/yde predictions, with optional borm random-effect
// offsets, post-visit-1 starting-state collapse, and direct weighted group
// output.
//
// Matrix row layouts (0-based):
// - X_init_po [U_init x p_po], X_init_npo [U_init x p_npo]: row = u_i.
// - X_pat_po [((T - 1) * O) x p_pat_po], X_pat_npo [((T - 1) * O) x p_pat_npo]:
//   origin `o` fastest within transition `tv`: row = o + O * tv,
//   for o = 0..O - 1 (matching non_absorb[o]) and tv = 0..T - 2 (visit tv + 2).
// - X_stat_po [U_chain x p_stat_po], X_stat_npo [U_chain x p_stat_npo]: row = c.
// - X_vis_po [(U_chain * (T - 1)) x p_vis_po],
//   X_vis_npo [(U_chain * (T - 1)) x p_vis_npo]:
//   transition `tv` fastest within chain `c`: row = tv + (T - 1) * c,
//   for tv = 0..T - 2 and c = 0..U_chain - 1.
// - Coefficient matrices (column-major):
//   cutpoints [M x D], po_coefs [p_po x D],
//   npo_coefs [(M * p_npo) x D] with threshold `m` fastest: row = m + M * j.
// - Output `values`: [D, n_out, T, K] column-major where n_out = n_groups if
//   n_groups > 0 else U_chain.
[[cpp11::register]] list cpp_run_sop_split_draws(
    doubles_matrix<> X_init_po,
    doubles_matrix<> X_init_npo,
    doubles_matrix<> X_pat_po,
    doubles_matrix<> X_pat_npo,
    doubles_matrix<> X_stat_po,
    doubles_matrix<> X_stat_npo,
    doubles_matrix<> X_vis_po,
    doubles_matrix<> X_vis_npo,
    integers pat_po_idx,
    integers pat_npo_idx,
    integers stat_po_idx,
    integers stat_npo_idx,
    integers vis_po_idx,
    integers vis_npo_idx,
    doubles_matrix<> cutpoints,
    doubles_matrix<> po_coefs,
    doubles_matrix<> npo_coefs,
    doubles_matrix<> re_offset_init,
    doubles_matrix<> re_offset_chain,
    integers non_absorb,
    integers absorb,
    int n_times,
    integers init_to_chain,
    doubles init_weights,
    int n_groups,
    integers chain_group,
    doubles chain_weights,
    int n_threads) {
  const int M = cutpoints.nrow();
  const int D = cutpoints.ncol();
  const int K = M + 1;
  const int T = n_times;
  if (M < 1 || D < 1 || T < 1) {
    cpp11::stop("Split SOP kernel requires positive thresholds, draws, and times.");
  }
  validate_state_partition(non_absorb, absorb, K);
  const int O = static_cast<int>(non_absorb.size());
  const int n_absorb = static_cast<int>(absorb.size());
  const int T_tr = T - 1;

  const int U_init = X_init_po.nrow();
  const int p_po = X_init_po.ncol();
  const int p_npo = X_init_npo.ncol();
  if (U_init < 1) {
    cpp11::stop("Split SOP kernel requires at least one initial profile.");
  }
  if (p_npo > 0 && X_init_npo.nrow() != U_init) {
    cpp11::stop("`X_init_npo` row count does not match `X_init_po`.");
  }
  if (p_po > 0 && (po_coefs.nrow() != p_po || po_coefs.ncol() != D)) {
    cpp11::stop("`po_coefs` dimensions do not match `X_init_po` and `cutpoints`.");
  }
  if (p_npo > 0 && (npo_coefs.nrow() != M * p_npo || npo_coefs.ncol() != D)) {
    cpp11::stop("`npo_coefs` dimensions do not match `X_init_npo` and `cutpoints`.");
  }

  const bool do_collapse = init_to_chain.size() > 0;
  const int U_chain = (X_stat_po.nrow() > 0)
    ? X_stat_po.nrow()
    : (do_collapse ? 0 : U_init);
  if (U_chain < 1) {
    cpp11::stop("Split SOP kernel requires at least one chain profile.");
  }
  if (do_collapse) {
    if (init_to_chain.size() != U_init || init_weights.size() != U_init) {
      cpp11::stop("`init_to_chain` and `init_weights` must have length `U_init`.");
    }
    for (int u = 0; u < U_init; ++u) {
      const int c = init_to_chain[u];
      if (c == NA_INTEGER || c < 1 || c > U_chain) {
        cpp11::stop("`init_to_chain` index is missing or out of range.");
      }
    }
  } else {
    if (init_weights.size() != 0 || U_chain != U_init) {
      cpp11::stop("Non-collapsing split SOP requires `U_chain == U_init` and empty `init_weights`.");
    }
  }

  const int p_pat_po = X_pat_po.ncol();
  const int p_pat_npo = X_pat_npo.ncol();
  const int p_stat_po = X_stat_po.ncol();
  const int p_stat_npo = X_stat_npo.ncol();
  const int p_vis_po = X_vis_po.ncol();
  const int p_vis_npo = X_vis_npo.ncol();
  const int n_pat_rows = T_tr * O;
  const int n_vis_rows = U_chain * T_tr;

  if (p_pat_po > 0 && X_pat_po.nrow() != n_pat_rows) {
    cpp11::stop("`X_pat_po` row count does not match `(n_times - 1) * length(non_absorb)`.");
  }
  if (p_pat_npo > 0 && X_pat_npo.nrow() != n_pat_rows) {
    cpp11::stop("`X_pat_npo` row count does not match `(n_times - 1) * length(non_absorb)`.");
  }
  if (p_stat_po > 0 && X_stat_po.nrow() != U_chain) {
    cpp11::stop("`X_stat_po` row count does not match `U_chain`.");
  }
  if (p_stat_npo > 0 && X_stat_npo.nrow() != U_chain) {
    cpp11::stop("`X_stat_npo` row count does not match `U_chain`.");
  }
  if (p_vis_po > 0 && X_vis_po.nrow() != n_vis_rows) {
    cpp11::stop("`X_vis_po` row count does not match `U_chain * (n_times - 1)`.");
  }
  if (p_vis_npo > 0 && X_vis_npo.nrow() != n_vis_rows) {
    cpp11::stop("`X_vis_npo` row count does not match `U_chain * (n_times - 1)`.");
  }

  auto validate_idx = [](const integers& idx, const int expected_len, const int max_col) {
    if (idx.size() != expected_len) {
      cpp11::stop("Split SOP coefficient index length does not match design columns.");
    }
    std::vector<int> out_idx(static_cast<size_t>(expected_len));
    for (int j = 0; j < expected_len; ++j) {
      const int v = idx[j];
      if (v == NA_INTEGER || v < 1 || v > max_col) {
        cpp11::stop("Split SOP coefficient index is missing or out of range.");
      }
      out_idx[static_cast<size_t>(j)] = v - 1;
    }
    return out_idx;
  };

  const std::vector<int> pat_po_0 = validate_idx(pat_po_idx, p_pat_po, p_po);
  const std::vector<int> pat_npo_0 = validate_idx(pat_npo_idx, p_pat_npo, p_npo);
  const std::vector<int> stat_po_0 = validate_idx(stat_po_idx, p_stat_po, p_po);
  const std::vector<int> stat_npo_0 = validate_idx(stat_npo_idx, p_stat_npo, p_npo);
  const std::vector<int> vis_po_0 = validate_idx(vis_po_idx, p_vis_po, p_po);
  const std::vector<int> vis_npo_0 = validate_idx(vis_npo_idx, p_vis_npo, p_npo);

  const bool use_re_init = re_offset_init.nrow() > 0 || re_offset_init.ncol() > 0;
  const bool use_re_chain = re_offset_chain.nrow() > 0 || re_offset_chain.ncol() > 0;
  if (use_re_init && (re_offset_init.nrow() != U_init || re_offset_init.ncol() != D)) {
    cpp11::stop("`re_offset_init` dimensions must be `[U_init, D]`.");
  }
  if (use_re_chain && (re_offset_chain.nrow() != U_chain || re_offset_chain.ncol() != D)) {
    cpp11::stop("`re_offset_chain` dimensions must be `[U_chain, D]`.");
  }

  if (n_groups < 0) {
    cpp11::stop("`n_groups` must be non-negative.");
  }
  const bool grouped = n_groups > 0;
  if (grouped) {
    if (chain_group.size() != U_chain || chain_weights.size() != U_chain) {
      cpp11::stop("`chain_group` and `chain_weights` must have length `U_chain`.");
    }
    for (int c = 0; c < U_chain; ++c) {
      const int g = chain_group[c];
      if (g == NA_INTEGER || g < 1 || g > n_groups) {
        cpp11::stop("`chain_group` index is missing or out of range.");
      }
    }
  } else if (chain_group.size() != 0 || chain_weights.size() != 0) {
    cpp11::stop("`chain_group` and `chain_weights` must be empty when `n_groups == 0`.");
  }

  const int n_out = grouped ? n_groups : U_chain;
  const R_xlen_t out_size = checked_product({D, n_out, T, K});
  writable::doubles out_values(out_size);
  if (grouped) {
    std::fill(out_values.begin(), out_values.end(), 0.0);
  }
  writable::logicals crossed_draws(D);
  writable::integers first_visit(D);
  writable::doubles min_prob(D);
  writable::integers crossed_profiles(D);
  writable::logicals has_na(D);
  writable::integers first_na_visit(D);

  auto mat_ptr = [](const doubles_matrix<>& mat) -> const double* {
    return (mat.nrow() > 0 && mat.ncol() > 0)
      ? REAL(static_cast<SEXP>(mat))
      : nullptr;
  };
  const double* x_init_po_p = mat_ptr(X_init_po);
  const double* x_init_npo_p = mat_ptr(X_init_npo);
  const double* x_pat_po_p = mat_ptr(X_pat_po);
  const double* x_pat_npo_p = mat_ptr(X_pat_npo);
  const double* x_stat_po_p = mat_ptr(X_stat_po);
  const double* x_stat_npo_p = mat_ptr(X_stat_npo);
  const double* x_vis_po_p = mat_ptr(X_vis_po);
  const double* x_vis_npo_p = mat_ptr(X_vis_npo);
  const double* cut_p = mat_ptr(cutpoints);
  const double* po_p = mat_ptr(po_coefs);
  const double* npo_p = mat_ptr(npo_coefs);
  const double* re_init_p = use_re_init ? mat_ptr(re_offset_init) : nullptr;
  const double* re_chain_p = use_re_chain ? mat_ptr(re_offset_chain) : nullptr;
  const int* non_abs_p = (O > 0) ? INTEGER(static_cast<SEXP>(non_absorb)) : nullptr;
  const int* abs_p = (n_absorb > 0) ? INTEGER(static_cast<SEXP>(absorb)) : nullptr;
  const int* init_chain_p = do_collapse ? INTEGER(static_cast<SEXP>(init_to_chain)) : nullptr;
  const double* init_w_p = do_collapse ? REAL(static_cast<SEXP>(init_weights)) : nullptr;
  const int* chain_grp_p = grouped ? INTEGER(static_cast<SEXP>(chain_group)) : nullptr;
  const double* chain_w_p = grouped ? REAL(static_cast<SEXP>(chain_weights)) : nullptr;

  double* out_p = (out_size > 0) ? REAL(static_cast<SEXP>(out_values)) : nullptr;
  int* crossed_draws_p = LOGICAL(static_cast<SEXP>(crossed_draws));
  int* first_visit_p = INTEGER(static_cast<SEXP>(first_visit));
  double* min_prob_p = REAL(static_cast<SEXP>(min_prob));
  int* crossed_prof_p = INTEGER(static_cast<SEXP>(crossed_profiles));
  int* has_na_p = LOGICAL(static_cast<SEXP>(has_na));
  int* first_na_visit_p = INTEGER(static_cast<SEXP>(first_na_visit));

  const bool has_chain_npo = (p_stat_npo > 0) || (p_vis_npo > 0);
  const R_xlen_t stride_out_t = static_cast<R_xlen_t>(D) * n_out;
  const R_xlen_t stride_out_k = stride_out_t * T;
  const R_xlen_t work_est =
    static_cast<R_xlen_t>(D) * static_cast<R_xlen_t>(U_chain) *
    static_cast<R_xlen_t>(std::max(1, T_tr * O)) * static_cast<R_xlen_t>(K);
  const int threads = resolve_sop_threads(n_threads, D, work_est);
  (void)threads;

#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (threads > 1)
#endif
  {
    std::vector<double> eta_init_po(static_cast<size_t>(U_init));
    std::vector<double> p1_chain(static_cast<size_t>(U_chain) * static_cast<size_t>(K));
    std::vector<double> a_pat(static_cast<size_t>(std::max(1, n_pat_rows * M)));
    std::vector<double> e_pat(static_cast<size_t>(std::max(1, n_pat_rows * M)));
    std::vector<uint8_t> pat_all_ok(static_cast<size_t>(std::max(1, n_pat_rows)));
    std::vector<double> b_stat_po(static_cast<size_t>(U_chain));
    std::vector<double> b_vis_po(static_cast<size_t>(std::max(1, T_tr)));
    std::vector<double> pat_po_c(static_cast<size_t>(std::max(1, p_pat_po)));
    std::vector<double> stat_po_c(static_cast<size_t>(std::max(1, p_stat_po)));
    std::vector<double> vis_po_c(static_cast<size_t>(std::max(1, p_vis_po)));
    std::vector<double> b_stat_npo(static_cast<size_t>(has_chain_npo ? M : 1));
    std::vector<double> b_vis_npo(static_cast<size_t>(has_chain_npo ? M : 1));
    std::vector<double> e_b_m(static_cast<size_t>(has_chain_npo ? M : 1));
    std::vector<double> cum(static_cast<size_t>(M));
    std::vector<double> probs(static_cast<size_t>(K));
    std::vector<double> p_cur(static_cast<size_t>(K));
    std::vector<double> p_next(static_cast<size_t>(K));
    std::vector<double> visit_min_p(static_cast<size_t>(T));
    std::vector<int> visit_crossed_cnt(static_cast<size_t>(T));

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int d = 0; d < D; ++d) {
      const double* cut_d = cut_p + static_cast<R_xlen_t>(d) * M;
      const double* po_d = (p_po > 0) ? (po_p + static_cast<R_xlen_t>(d) * p_po) : nullptr;
      const double* npo_d = (p_npo > 0)
        ? (npo_p + static_cast<R_xlen_t>(d) * static_cast<R_xlen_t>(M) * p_npo)
        : nullptr;
      const double* re_init_d = use_re_init
        ? (re_init_p + static_cast<R_xlen_t>(d) * U_init)
        : nullptr;
      const double* re_chain_d = use_re_chain
        ? (re_chain_p + static_cast<R_xlen_t>(d) * U_chain)
        : nullptr;

      std::fill(visit_min_p.begin(), visit_min_p.end(), 0.0);
      std::fill(visit_crossed_cnt.begin(), visit_crossed_cnt.end(), 0);
      bool draw_has_na = false;
      int draw_first_na_visit = 0;
      auto record_na = [&](const int visit_1based) {
        draw_has_na = true;
        if (draw_first_na_visit == 0 || visit_1based < draw_first_na_visit) {
          draw_first_na_visit = visit_1based;
        }
      };

      // --- Visit 1 ---
      if (use_re_init) {
        for (int u = 0; u < U_init; ++u) {
          eta_init_po[static_cast<size_t>(u)] = re_init_d[u];
        }
      } else {
        std::fill(eta_init_po.begin(), eta_init_po.end(), 0.0);
      }
      for (int j = 0; j < p_po; ++j) {
        const double coef = po_d[j];
        const double* xcol = x_init_po_p + static_cast<R_xlen_t>(j) * U_init;
        for (int u = 0; u < U_init; ++u) {
          eta_init_po[static_cast<size_t>(u)] += xcol[u] * coef;
        }
      }
      if (do_collapse) {
        std::fill(p1_chain.begin(), p1_chain.end(), 0.0);
      }
      for (int u = 0; u < U_init; ++u) {
        const double base_u = eta_init_po[static_cast<size_t>(u)];
        bool row_na = false;
        for (int m = 0; m < M; ++m) {
          double eta = cut_d[m] + base_u;
          for (int j = 0; j < p_npo; ++j) {
            eta += x_init_npo_p[static_cast<R_xlen_t>(j) * U_init + u] *
              npo_d[m + M * j];
          }
          const double c_val = stable_logistic(eta);
          if (ISNAN(c_val)) {
            row_na = true;
          }
          cum[static_cast<size_t>(m)] = c_val;
        }
        if (row_na) {
          record_na(1);
          std::fill(probs.begin(), probs.end(), NA_REAL);
        } else {
          double total = 0.0;
          const double min_p =
            cumulative_to_categories_ptr(cum.data(), probs.data(), K, total);
          const bool crossed_row = min_p < -kCrossedTolerance;
          if (crossed_row) {
            visit_crossed_cnt[0] += 1;
            if (min_p < visit_min_p[0]) {
              visit_min_p[0] = min_p;
            }
          }
          if (!std::isfinite(total) || total <= 0.0) {
            // Saturated crossed thresholds (total <= 0) are already tracked via
            // `visit_crossed_cnt`; avoid flagging `has_na` so callers dropping
            // crossed MVN draws do not re-run the entire batch via non-split.
            if (!crossed_row || !std::isfinite(total)) {
              record_na(1);
            }
            std::fill(probs.begin(), probs.end(), NA_REAL);
          } else {
            const double inv_total = 1.0 / total;
            for (int k = 0; k < K; ++k) {
              probs[static_cast<size_t>(k)] *= inv_total;
            }
          }
        }
        if (do_collapse) {
          const int c = init_chain_p[u] - 1;
          const double w = init_w_p[u];
          double* dst = p1_chain.data() + static_cast<size_t>(c) * static_cast<size_t>(K);
          for (int k = 0; k < K; ++k) {
            dst[k] += w * probs[static_cast<size_t>(k)];
          }
        } else {
          double* dst = p1_chain.data() + static_cast<size_t>(u) * static_cast<size_t>(K);
          for (int k = 0; k < K; ++k) {
            dst[k] = probs[static_cast<size_t>(k)];
          }
        }
      }

      // Record visit 1 into output
      if (!grouped) {
        for (int c = 0; c < U_chain; ++c) {
          const double* src = p1_chain.data() + static_cast<size_t>(c) * static_cast<size_t>(K);
          const R_xlen_t base_idx = static_cast<R_xlen_t>(d) + static_cast<R_xlen_t>(D) * c;
          for (int k = 0; k < K; ++k) {
            out_p[base_idx + stride_out_k * k] = src[k];
          }
        }
      } else {
        for (int c = 0; c < U_chain; ++c) {
          const int g = chain_grp_p[c] - 1;
          const double w = chain_w_p[c];
          const double* src = p1_chain.data() + static_cast<size_t>(c) * static_cast<size_t>(K);
          const R_xlen_t base_idx = static_cast<R_xlen_t>(d) + static_cast<R_xlen_t>(D) * g;
          for (int k = 0; k < K; ++k) {
            out_p[base_idx + stride_out_k * k] += w * src[k];
          }
        }
      }

      if (T_tr > 0) {
        // --- Precompute pattern part a_pat / e_pat once per draw ---
        for (int j = 0; j < p_pat_po; ++j) {
          pat_po_c[static_cast<size_t>(j)] = po_d[pat_po_0[static_cast<size_t>(j)]];
        }
        for (int r = 0; r < n_pat_rows; ++r) {
          double pat_po_val = 0.0;
          for (int j = 0; j < p_pat_po; ++j) {
            pat_po_val += x_pat_po_p[static_cast<R_xlen_t>(j) * n_pat_rows + r] *
              pat_po_c[static_cast<size_t>(j)];
          }
          uint8_t all_ok = 1;
          const size_t base_m = static_cast<size_t>(r) * static_cast<size_t>(M);
          for (int m = 0; m < M; ++m) {
            double a = cut_d[m] + pat_po_val;
            for (int j = 0; j < p_pat_npo; ++j) {
              const int col_npo = pat_npo_0[static_cast<size_t>(j)];
              a += x_pat_npo_p[static_cast<R_xlen_t>(j) * n_pat_rows + r] *
                npo_d[m + M * col_npo];
            }
            a_pat[base_m + static_cast<size_t>(m)] = a;
            if (std::isfinite(a) && std::abs(a) <= kExpSplitLimit) {
              e_pat[base_m + static_cast<size_t>(m)] = std::exp(-a);
            } else {
              e_pat[base_m + static_cast<size_t>(m)] = 0.0;
              all_ok = 0;
            }
          }
          pat_all_ok[static_cast<size_t>(r)] = all_ok;
        }

        // --- Precompute static PO part per chain c ---
        for (int j = 0; j < p_stat_po; ++j) {
          stat_po_c[static_cast<size_t>(j)] = po_d[stat_po_0[static_cast<size_t>(j)]];
        }
        for (int j = 0; j < p_vis_po; ++j) {
          vis_po_c[static_cast<size_t>(j)] = po_d[vis_po_0[static_cast<size_t>(j)]];
        }
        if (use_re_chain) {
          for (int c = 0; c < U_chain; ++c) {
            b_stat_po[static_cast<size_t>(c)] = re_chain_d[c];
          }
        } else {
          std::fill(b_stat_po.begin(), b_stat_po.end(), 0.0);
        }
        for (int j = 0; j < p_stat_po; ++j) {
          const double coef = stat_po_c[static_cast<size_t>(j)];
          const double* xcol = x_stat_po_p + static_cast<R_xlen_t>(j) * U_chain;
          for (int c = 0; c < U_chain; ++c) {
            b_stat_po[static_cast<size_t>(c)] += xcol[c] * coef;
          }
        }

        // --- In-register trajectory propagation: c outer, tv inner ---
        for (int c = 0; c < U_chain; ++c) {
          const double* p1_c = p1_chain.data() + static_cast<size_t>(c) * static_cast<size_t>(K);
          for (int k = 0; k < K; ++k) {
            p_cur[static_cast<size_t>(k)] = p1_c[k];
          }

          const double b_stat_c = b_stat_po[static_cast<size_t>(c)];
          if (p_vis_po > 0) {
            std::fill(b_vis_po.begin(), b_vis_po.begin() + T_tr, b_stat_c);
            const R_xlen_t c_row_off = static_cast<R_xlen_t>(c) * T_tr;
            for (int j = 0; j < p_vis_po; ++j) {
              const double coef = vis_po_c[static_cast<size_t>(j)];
              const double* xcol =
                x_vis_po_p + static_cast<R_xlen_t>(j) * n_vis_rows + c_row_off;
              for (int tv = 0; tv < T_tr; ++tv) {
                b_vis_po[static_cast<size_t>(tv)] += xcol[tv] * coef;
              }
            }
          }

          if (has_chain_npo) {
            std::fill(b_stat_npo.begin(), b_stat_npo.end(), 0.0);
            for (int j = 0; j < p_stat_npo; ++j) {
              const double xval = x_stat_npo_p[static_cast<R_xlen_t>(j) * U_chain + c];
              const double* npo_col = npo_d + static_cast<R_xlen_t>(M) * stat_npo_0[static_cast<size_t>(j)];
              for (int m = 0; m < M; ++m) {
                b_stat_npo[static_cast<size_t>(m)] += xval * npo_col[m];
              }
            }
          }

          const int out_row = grouped ? (chain_grp_p[c] - 1) : c;
          const double out_w = grouped ? chain_w_p[c] : 1.0;
          const R_xlen_t out_c_base =
            static_cast<R_xlen_t>(d) + static_cast<R_xlen_t>(D) * out_row;

          for (int tv = 0; tv < T_tr; ++tv) {
            const int visit_0 = tv + 1;
            const int visit_1 = tv + 2;
            const double b_po = (p_vis_po > 0) ? b_vis_po[static_cast<size_t>(tv)] : b_stat_c;

            bool b_ok = false;
            double e_b_scalar = 0.0;
            if (!has_chain_npo) {
              b_ok = std::isfinite(b_po) && std::abs(b_po) <= kExpSplitLimit;
              if (b_ok) {
                e_b_scalar = std::exp(-b_po);
              }
            } else {
              const R_xlen_t vis_row = static_cast<R_xlen_t>(c) * T_tr + tv;
              b_ok = true;
              for (int m = 0; m < M; ++m) {
                double bm = b_po + b_stat_npo[static_cast<size_t>(m)];
                for (int j = 0; j < p_vis_npo; ++j) {
                  const double xval =
                    x_vis_npo_p[static_cast<R_xlen_t>(j) * n_vis_rows + vis_row];
                  bm += xval * npo_d[m + M * vis_npo_0[static_cast<size_t>(j)]];
                }
                b_vis_npo[static_cast<size_t>(m)] = bm;
                if (std::isfinite(bm) && std::abs(bm) <= kExpSplitLimit) {
                  e_b_m[static_cast<size_t>(m)] = std::exp(-bm);
                } else {
                  b_ok = false;
                }
              }
            }

            std::fill(p_next.begin(), p_next.end(), 0.0);
            for (int a_pos = 0; a_pos < n_absorb; ++a_pos) {
              const int s = abs_p[a_pos] - 1;
              p_next[static_cast<size_t>(s)] = p_cur[static_cast<size_t>(s)];
            }

            bool crossed_this_c_tv = false;
            const int pat_tv_base = tv * O;
            for (int o = 0; o < O; ++o) {
              const int pat_row = pat_tv_base + o;
              const size_t base_m = static_cast<size_t>(pat_row) * static_cast<size_t>(M);
              const bool fast_ok = b_ok && (pat_all_ok[static_cast<size_t>(pat_row)] != 0);
              bool row_na = false;

              if (fast_ok) {
                if (!has_chain_npo) {
                  for (int m = 0; m < M; ++m) {
                    cum[static_cast<size_t>(m)] =
                      1.0 / (1.0 + e_pat[base_m + static_cast<size_t>(m)] * e_b_scalar);
                  }
                } else {
                  for (int m = 0; m < M; ++m) {
                    cum[static_cast<size_t>(m)] =
                      1.0 / (1.0 + e_pat[base_m + static_cast<size_t>(m)] * e_b_m[static_cast<size_t>(m)]);
                  }
                }
              } else {
                for (int m = 0; m < M; ++m) {
                  const double b_m = has_chain_npo ? b_vis_npo[static_cast<size_t>(m)] : b_po;
                  const double c_val =
                    stable_logistic(a_pat[base_m + static_cast<size_t>(m)] + b_m);
                  if (ISNAN(c_val)) {
                    row_na = true;
                  }
                  cum[static_cast<size_t>(m)] = c_val;
                }
              }

              const int origin = non_abs_p[o] - 1;
              const double mass = p_cur[static_cast<size_t>(origin)];
              if (row_na) {
                record_na(visit_1);
                if (mass != 0.0) {
                  std::fill(p_next.begin(), p_next.end(), NA_REAL);
                }
                continue;
              }

              double total = 0.0;
              const double min_p =
                cumulative_to_categories_ptr(cum.data(), probs.data(), K, total);
              const bool crossed_row = min_p < -kCrossedTolerance;
              if (crossed_row) {
                if (!crossed_this_c_tv) {
                  visit_crossed_cnt[static_cast<size_t>(visit_0)] += 1;
                  crossed_this_c_tv = true;
                }
                if (min_p < visit_min_p[static_cast<size_t>(visit_0)]) {
                  visit_min_p[static_cast<size_t>(visit_0)] = min_p;
                }
              }

              if (mass == 0.0) {
                continue;
              }
              if (!std::isfinite(total) || total <= 0.0) {
                if (!crossed_row || !std::isfinite(total)) {
                  record_na(visit_1);
                }
                std::fill(p_next.begin(), p_next.end(), NA_REAL);
                continue;
              }
              const double scale = mass / total;
              for (int k = 0; k < K; ++k) {
                p_next[static_cast<size_t>(k)] += probs[static_cast<size_t>(k)] * scale;
              }
            }

            p_cur.swap(p_next);
            const R_xlen_t out_ct_base = out_c_base + stride_out_t * visit_0;
            if (!grouped) {
              for (int k = 0; k < K; ++k) {
                out_p[out_ct_base + stride_out_k * k] = p_cur[static_cast<size_t>(k)];
              }
            } else {
              for (int k = 0; k < K; ++k) {
                out_p[out_ct_base + stride_out_k * k] += out_w * p_cur[static_cast<size_t>(k)];
              }
            }
          }
        }
      }

      int first_v = NA_INTEGER;
      double first_min = NA_REAL;
      int first_prof = 0;
      for (int t = 0; t < T; ++t) {
        if (visit_crossed_cnt[static_cast<size_t>(t)] > 0) {
          first_v = t + 1;
          first_min = visit_min_p[static_cast<size_t>(t)];
          first_prof = visit_crossed_cnt[static_cast<size_t>(t)];
          break;
        }
      }
      crossed_draws_p[d] = (first_v != NA_INTEGER) ? 1 : 0;
      first_visit_p[d] = first_v;
      min_prob_p[d] = first_min;
      crossed_prof_p[d] = first_prof;
      has_na_p[d] = draw_has_na ? 1 : 0;
      first_na_visit_p[d] = (draw_first_na_visit > 0) ? draw_first_na_visit : NA_INTEGER;
    }
  }

  out_values.attr("dim") = writable::integers({D, n_out, T, K});
  return writable::list({
    "values"_nm = out_values,
    "crossed_draws"_nm = crossed_draws,
    "first_visit"_nm = first_visit,
    "min_prob"_nm = min_prob,
    "crossed_profiles"_nm = crossed_profiles,
    "has_na"_nm = has_na,
    "first_na_visit"_nm = first_na_visit
  });
}
