// Joe-Kuo (2008) Sobol' sequence with Burley (2020) hash-based Owen scrambling.
//
// References:
// - Joe, S., & Kuo, F. Y. (2008). Constructing Sobol sequences with better
//   two-dimensional projections. SIAM J. Sci. Comput., 30(5), 2635-2654.
//   Direction numbers in `sobol_jk256.h` are 3-clause BSD licensed.
// - Burley, B. (2020). Practical hash-based Owen scrambling. Journal of Computer
//   Graphics Techniques, 9(4), 1-20.
// - Laine, S., & Karras, T. (2011). Stratified sampling for stochastic
//   transparency. Computer Graphics Forum, 30(4), 1197-1204.

#include <cpp11.hpp>
#include <Rmath.h>
#include <cstddef>
#include <cstdint>
#include <vector>
#include "sobol_jk256.h"

using namespace cpp11;

namespace {

constexpr double kInv2Pow32 = 2.3283064365386962890625e-10;  // 2^-32

inline uint32_t reverse_bits32(uint32_t x) {
  x = ((x & 0x55555555u) << 1) | ((x & 0xAAAAAAAAu) >> 1);
  x = ((x & 0x33333333u) << 2) | ((x & 0xCCCCCCCCu) >> 2);
  x = ((x & 0x0F0F0F0Fu) << 4) | ((x & 0xF0F0F0F0u) >> 4);
  x = ((x & 0x00FF00FFu) << 8) | ((x & 0xFF00FF00u) >> 8);
  return (x << 16) | (x >> 16);
}

// Laine-Karras (2011) hash permutation on bit-reversed values: operations only
// propagate information from lower to higher bits, so reversing bits back
// yields a hash-based 32-bit nested uniform (Owen) scramble (Burley 2020), a
// practical constant-memory approximation to full random-tree Owen scrambling.
inline uint32_t laine_karras_permutation(uint32_t x, uint32_t seed) {
  x += seed;
  x ^= x * 0x6c50b47cu;
  x ^= x * 0xb82f1e52u;
  x ^= x * 0xc7afe638u;
  x ^= x * 0x8d22f6e6u;
  return x;
}

inline uint32_t owen_scramble(uint32_t x, uint32_t seed) {
  return reverse_bits32(laine_karras_permutation(reverse_bits32(x), seed));
}

// Murmur3 32-bit finalizer for deriving independent per-dimension seeds.
inline uint32_t mix_seed32(uint32_t key, uint32_t salt) {
  uint32_t h = key ^ salt;
  h ^= h >> 16;
  h *= 0x85ebca6bu;
  h ^= h >> 13;
  h *= 0xc2b2ae35u;
  h ^= h >> 16;
  return h;
}

// Build 32-bit Sobol' direction numbers for dimension `j` (0-based, 0..255).
void build_sobol_direction_numbers(const int j, uint32_t v[32]) {
  if (j == 0) {
    for (int k = 0; k < 32; ++k) {
      v[k] = 1u << (31 - k);
    }
    return;
  }
  const int idx = j - 1;
  const int s = static_cast<int>(mostr_sobol::kSobolS[idx]);
  const uint32_t a = mostr_sobol::kSobolA[idx];
  const int m_off = static_cast<int>(mostr_sobol::kSobolMOffset[idx]);
  for (int k = 0; k < s; ++k) {
    v[k] = mostr_sobol::kSobolM[m_off + k] << (31 - k);
  }
  for (int k = s; k < 32; ++k) {
    uint32_t val = v[k - s] ^ (v[k - s] >> s);
    for (int i = 1; i < s; ++i) {
      if ((a >> (s - 1 - i)) & 1u) {
        val ^= v[k - i];
      }
    }
    v[k] = val;
  }
}

inline uint32_t eval_sobol_1d(uint32_t index, const uint32_t v[32]) {
  uint32_t x = 0u;
  int bit = 0;
  while (index != 0u) {
    if (index & 1u) {
      x ^= v[bit];
    }
    index >>= 1;
    ++bit;
  }
  return x;
}

}  // namespace

// Generate `n` standard-normal RQMC draws across `dim` dimensions
// (`1 <= dim <= kSobolMaxDim`) using a single 31-bit positive integer scramble
// `key`.
[[cpp11::register]] writable::doubles_matrix<> cpp_sobol_owen_normal(
    int n,
    int dim,
    int key) {
  if (n < 1 || dim < 1) {
    cpp11::stop("Sobol RQMC dimensions and counts must be valid.");
  }
  if (dim > mostr_sobol::kSobolMaxDim) {
    cpp11::stop(
        "Sobol RQMC dimension exceeds built-in table limit (%d).",
        mostr_sobol::kSobolMaxDim);
  }
  if (key == NA_INTEGER) {
    cpp11::stop("Sobol RQMC scramble key must not be NA.");
  }

  // Precompute scrambled Sobol' indices once so every dimension reuses the
  // exact same dyadic index permutation.
  const std::uint32_t rep_key = static_cast<std::uint32_t>(key);
  const std::uint32_t idx_seed = mix_seed32(rep_key, 0x9e3779b9u);
  std::vector<std::uint32_t> perm_idx(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    perm_idx[static_cast<std::size_t>(i)] =
        owen_scramble(static_cast<std::uint32_t>(i), idx_seed);
  }

  writable::doubles_matrix<> out(n, dim);
  std::uint32_t v[32];

  for (int j = 0; j < dim; ++j) {
    cpp11::check_user_interrupt();
    build_sobol_direction_numbers(j, v);
    const std::uint32_t dim_salt =
        static_cast<std::uint32_t>(j + 1) * 0x85ebca6bu ^ 0x27d4eb2du;
    const std::uint32_t dim_seed = mix_seed32(rep_key, dim_salt);
    auto col = out[j];
    for (int i = 0; i < n; ++i) {
      const std::uint32_t bits =
          owen_scramble(eval_sobol_1d(perm_idx[static_cast<std::size_t>(i)], v),
                        dim_seed);
      const double u = (static_cast<double>(bits) + 0.5) * kInv2Pow32;
      col[i] = Rf_qnorm5(u, 0.0, 1.0, 1, 0);
    }
  }

  return out;
}
