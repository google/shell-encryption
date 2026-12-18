/*
 * Copyright 2023 Google LLC.
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     https://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

#include "shell_encryption/sampler/discrete_gaussian.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

#include "absl/memory/memory.h"
#include "absl/numeric/int128.h"
#include "absl/status/status.h"
#include "absl/status/statusor.h"
#include "absl/strings/str_cat.h"
#include "shell_encryption/integral_types.h"
#include "shell_encryption/prng/prng.h"
#include "shell_encryption/status_macros.h"

namespace rlwe {

namespace {

constexpr int kPrecision = 8 * sizeof(Uint64) - 1;
constexpr int kMaxIterations = 30;

// Returns the index in a monotonically increasing vector `cdt` such that
// cdt[index - 1] < u <= cdt[index].
inline size_t FindInCdt(const std::vector<Uint64>& cdt, Uint64 u) {
  size_t index = 0;
  for (int i = 0; i < cdt.size(); ++i) {
    size_t increment = (cdt[i] < u);  // Don't increment once found u.
    index += increment;
  }
  return index;
}

// Returns true if `value` is non-finite or exceeds `kNegativeThreshold` for
// `Integer`.
template <typename Integer>
bool ExceedsRepresentableRange(double value) {
  if (!std::isfinite(value)) {
    return true;
  }
  constexpr double kLimit =
      static_cast<double>(DiscreteGaussianSampler<Integer>::kNegativeThreshold);
  // For integer types where kNegativeThreshold = 2^(W-1) - 1 exceeds double
  // mantissa precision, static_cast<double>(kNegativeThreshold) rounds up to
  // 2^(W-1), so any double >= kLimit exceeds kNegativeThreshold.
  if constexpr (sizeof(Integer) * 8 - 1 >
                std::numeric_limits<double>::digits) {
    return value >= kLimit;
  } else {
    return value > kLimit;
  }
}

// Advances the convolution standard deviation one iteration using Lemma 5.1 of
// https://eprint.iacr.org/2017/259, returning {s_next, z}.
std::pair<double, double> AdvanceIterationSigma(double s_curr,
                                                double smoothing_parameter) {
  double z = std::floor(s_curr / (std::sqrt(2) * smoothing_parameter));
  double v = std::max(z - 1.0, 1.0);
  return {s_curr * std::hypot(z, v), z};
}

template <typename Integer>
struct IterationParams {
  double s_i;
  std::array<Integer, kMaxIterations> multipliers;
};

// Validates `num_iterations` (>= 0) iterations of Lemma 5.1 convolution
// starting from `s_base`, returning `s_{num_iterations}` and the per-level
// multipliers if all intermediate standard deviations fit within `Integer`.
template <typename Integer>
absl::StatusOr<IterationParams<Integer>> ValidateAndComputeIterationParams(
    double s_base, int num_iterations) {
  if (num_iterations >= kMaxIterations) {
    return absl::InvalidArgumentError(
        "`i` exceeds the maximum supported iteration count.");
  }
  IterationParams<Integer> params{};
  double s_curr = s_base;
  for (int lvl = 0; lvl < num_iterations; ++lvl) {
    auto [next_s, z] = AdvanceIterationSigma(
        s_curr, DiscreteGaussianSampler<Integer>::kSmoothingParameter);
    if (next_s <= s_curr) {
      return absl::InvalidArgumentError(
          "`s_base` is too small for generic convolution sampling.");
    }
    s_curr = next_s;
    if (ExceedsRepresentableRange<Integer>(
            DiscreteGaussianSampler<Integer>::kTailBoundMultiplier * s_curr)) {
      return absl::InvalidArgumentError(
          "`i` exceeds the representable range for the integer type.");
    }
    params.multipliers[lvl] = static_cast<Integer>(z);
  }
  params.s_i = s_curr;
  return params;
}

// Computes and validates the final convolution multiplier `z` and post-ceiling
// standard deviation for target `s` given iteration standard deviation `s_i`
// (where `s_i >= sqrt(2) * kSmoothingParameter > 1`).
template <typename Integer>
absl::StatusOr<double> ComputeFinalMultiplier(double s, double s_i) {
  double s_next =
      AdvanceIterationSigma(
          s_i, DiscreteGaussianSampler<Integer>::kSmoothingParameter)
          .first;
  if (s_next <= s_i) {
    return absl::InvalidArgumentError(
        "`s_base` is too small for generic convolution sampling.");
  }
  double t = s / s_i;
  if (t < 1.0) {
    return absl::InvalidArgumentError(
        "`num_iterations` is too large for the given `s`.");
  }
  if (s >= s_next) {
    return absl::InvalidArgumentError(
        "`num_iterations` is too small for the given `s`.");
  }
  double z = std::ceil((std::sqrt(2 * t * t - 1) + 1) / 2);
  double s_actual = s_i * std::hypot(z, z - 1.0);
  if (ExceedsRepresentableRange<Integer>(
          DiscreteGaussianSampler<Integer>::kTailBoundMultiplier * s_actual)) {
    return absl::InvalidArgumentError(absl::StrCat(
        "`s` exceeds the representable range for the integer type: ", s));
  }
  return z;
}

// Iterative implementation of SampleI of https://eprint.iacr.org/2017/259,
// returning a sample from the discrete Gaussian over integers with center 0
// and standard deviation `s_{num_iterations}`, using precomputed per-level
// multipliers validated by `ValidateAndComputeIterationParams`.
template <typename Integer>
absl::StatusOr<Integer> SampleIIterative(
    const DiscreteGaussianSampler<Integer>& sampler, SecurePrng& prng,
    const std::array<Integer, kMaxIterations>& multipliers,
    int num_iterations) {
  // Base case: sample from the base distribution.
  // NOMUTANTS: Fast path avoiding a 1-element vector allocation; produces the
  // same result as the general loop for num_iterations == 0.
  if (num_iterations == 0) {
    return sampler.Sample(prng);
  }

  int num_samples = 1 << num_iterations;
  std::vector<Integer> samples;
  samples.reserve(num_samples);
  for (int j = 0; j < num_samples; ++j) {
    RLWE_ASSIGN_OR_RETURN(Integer sample, sampler.Sample(prng));
    samples.push_back(sample);
  }

  constexpr Integer kOne = 1;
  for (int lvl = 0; lvl < num_iterations; ++lvl) {
    // `w` is already cast to `Integer` so `w` and `v` stay coprime even when
    // `z >= 2^53` (where IEEE-754 double `z - 1 == z`).
    Integer w = multipliers[lvl];
    Integer v = w > kOne ? w - kOne : kOne;

    // samples[k * gap] stores the samples in the previous iteration, which
    // are used to update the current iteration stored in samples[2 * k * gap].
    int gap = 1 << lvl;
    for (int j = 0; j < num_samples; j += 2 * gap) {
      Integer x1 = samples[j];
      Integer x2 = samples[j + gap];
      Integer y1 = w * x1;
      Integer y2 = v * x2;
      samples[j] = y1 + y2;
    }
  }
  // The root of the recursion tree has the desired sample.
  return samples[0];
}

}  // namespace

template <typename Integer>
absl::StatusOr<std::unique_ptr<DiscreteGaussianSampler<Integer>>>
DiscreteGaussianSampler<Integer>::Create(double s) {
  if (!std::isfinite(s) || s <= 0) {
    return absl::InvalidArgumentError("`s` must be positive and finite.");
  }
  double cut_off_bound_double = kTailBoundMultiplier * std::ceil(s);
  if (ExceedsRepresentableRange<Integer>(cut_off_bound_double) ||
      cut_off_bound_double >
          static_cast<double>(std::numeric_limits<int>::max() / 2)) {
    return absl::InvalidArgumentError(absl::StrCat(
        "`s` exceeds the representable range for the integer type: ", s));
  }

  // Initialize the CDF table for the base sampler. We cut off the base
  // distribution at the following `bound` as the probability mass beyond it is
  // negligible, and normalize by the exact discrete sum over the support so
  // small `s` never overflows `Uint64` or truncates positive outcomes.
  int cut_off_bound = static_cast<int>(cut_off_bound_double);
  std::vector<double> cdf;
  cdf.reserve(2 * cut_off_bound + 1);
  for (int x = -cut_off_bound; x <= cut_off_bound; ++x) {
    double y = static_cast<double>(x) / s;
    cdf.push_back(std::exp(-(y * y) / 2));  // Gaussian weight at x.
  }
  for (int i = 0; i < 2 * cut_off_bound; ++i) {
    cdf[i + 1] += cdf[i];
  }
  // Scale up the normalized CDF values by 2^kPrecision and store the integer
  // values. Since `0 <= p <= total_mass` and `kPrecision == 63`, each scaled
  // value lies in `[0, 2^63]` and converts to `Uint64` without overflow.
  const double total_mass = cdf.back();
  const double scale = std::exp2(kPrecision);
  std::vector<Uint64> cdt;
  cdt.reserve(cdf.size());
  for (double p : cdf) {
    cdt.push_back(static_cast<Uint64>((p / total_mass) * scale));
  }
  return absl::WrapUnique(
      new DiscreteGaussianSampler<Integer>(s, std::move(cdt)));
}

template <typename Integer>
absl::StatusOr<std::unique_ptr<DiscreteGaussianSampler<Integer>>>
DiscreteGaussianSampler<Integer>::CreateGeneric(double s_base) {
  if (s_base < std::sqrt(2) * kSmoothingParameter) {
    return absl::InvalidArgumentError(
        "`s_base` must be at least sqrt(2) times the smoothing parameter.");
  }

  // Create a base sampler.
  return Create(s_base);
}

template <typename Integer>
absl::StatusOr<Integer> DiscreteGaussianSampler<Integer>::SampleWithIterations(
    double s, int num_iterations, SecurePrng& prng) const {
  if (s < s_base_) {
    return absl::InvalidArgumentError(
        absl::StrCat("`s` must be at least the base s parameter ", s_base_));
  }
  if (ExceedsRepresentableRange<Integer>(kTailBoundMultiplier * s)) {
    return absl::InvalidArgumentError(absl::StrCat(
        "`s` exceeds the representable range for the integer type: ", s));
  }
  if (num_iterations < 0) {
    return absl::InvalidArgumentError("`num_iterations` must be non-negative.");
  }

  // Use the base sampler directly only when sampling at exact base width `s`.
  if (num_iterations == 0 && s == s_base_) {
    return Sample(prng);
  }

  // Validate iteration parameters, precompute per-level multipliers, and check
  // post-ceiling output width before allocating or drawing from `prng`.
  RLWE_ASSIGN_OR_RETURN(
      IterationParams<Integer> params,
      ValidateAndComputeIterationParams<Integer>(s_base_, num_iterations));
  RLWE_ASSIGN_OR_RETURN(double z,
                        ComputeFinalMultiplier<Integer>(s, params.s_i));

  // Implements the arbitrary standard deviation discrete Gaussian sampling in
  // Algorithm 2 of https://eprint.iacr.org/2017/259. `num_iterations` is the
  // largest "i" such that s_i <= s, where s_i is defined in Lemma 5.1.
  RLWE_ASSIGN_OR_RETURN(
      Integer x1,
      SampleIIterative(*this, prng, params.multipliers, num_iterations));
  RLWE_ASSIGN_OR_RETURN(
      Integer x2,
      SampleIIterative(*this, prng, params.multipliers, num_iterations));
  // Cast `z` to `Integer` before subtracting 1 so `w` and `w - 1` stay coprime
  // even when `z >= 2^53` (where IEEE-754 double `z - 1 == z`).
  Integer w = static_cast<Integer>(z);
  Integer y1 = w * x1;
  Integer y2 = (w - static_cast<Integer>(1)) * x2;
  Integer sample = y1 + y2;
  return sample;
}

template <typename Integer>
absl::StatusOr<Integer> DiscreteGaussianSampler<Integer>::Sample(
    SecurePrng& prng) const {
  // Sample 64 uniformly random bits. We use the last bit as the sign, and the
  // first 63 random bits to look up the scaled CDF table.
  constexpr Uint64 kMask = (1ULL << kPrecision) - 1;
  RLWE_ASSIGN_OR_RETURN(const Uint64 u, prng.Rand64());
  Integer index = static_cast<Integer>(FindInCdt(cdt_, u & kMask));
  Integer center_index = static_cast<Integer>(cdt_.size() / 2);
  Integer sample = index - center_index;
  return sample;
}

template <typename Integer>
absl::StatusOr<int> DiscreteGaussianSampler<Integer>::NumIterations(
    double s) const {
  if (s < s_base_) {
    return absl::InvalidArgumentError(
        absl::StrCat("`s` must be at least the base s parameter ", s_base_));
  }
  if (ExceedsRepresentableRange<Integer>(kTailBoundMultiplier * s)) {
    return absl::InvalidArgumentError(absl::StrCat(
        "`s` exceeds the representable range for the integer type: ", s));
  }
  if (s == s_base_) {
    return 0;
  }

  // Find the largest i such that s_i <= s, where
  // z_i = floor(s_{i-1} / (sqrt(2) * kSmoothingParameter)),
  // s_i = sqrt(z_i^2 + max((z_i - 1)^2, 1)) * s_{i-1},
  // s_0 = s_base.
  double s_prev = s_base_;
  double s_curr = s_base_;
  int i = 0;
  for (; s_curr <= s; ++i) {
    s_prev = s_curr;
    double next_s = AdvanceIterationSigma(s_curr, kSmoothingParameter).first;
    if (next_s <= s_curr) {
      return absl::InvalidArgumentError(
          "`s_base` is too small for generic convolution sampling.");
    }
    s_curr = next_s;
  }
  int num_iterations = i - 1;
  RLWE_RETURN_IF_ERROR(ComputeFinalMultiplier<Integer>(s, s_prev).status());
  return num_iterations;
}

template class DiscreteGaussianSampler<Uint16>;
template class DiscreteGaussianSampler<Uint32>;
template class DiscreteGaussianSampler<Uint64>;
template class DiscreteGaussianSampler<absl::uint128>;
#ifdef ABSL_HAVE_INTRINSIC_INT128
template class DiscreteGaussianSampler<unsigned __int128>;
#endif

}  // namespace rlwe
