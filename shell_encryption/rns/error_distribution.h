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

#ifndef RLWE_RNS_ERROR_DISTRIBUTION_H_
#define RLWE_RNS_ERROR_DISTRIBUTION_H_

#include <limits>
#include <utility>
#include <vector>

#include "absl/status/status.h"
#include "absl/status/statusor.h"
#include "absl/types/span.h"
#include "shell_encryption/prng/prng.h"
#include "shell_encryption/rns/rns_modulus.h"
#include "shell_encryption/rns/rns_polynomial.h"
#include "shell_encryption/sample_error.h"
#include "shell_encryption/sampler/discrete_gaussian.h"
#include "shell_encryption/sampler/uniform_ternary.h"
#include "shell_encryption/status_macros.h"

namespace rlwe {

// Samples from the error distribution, where the returned sample is represented
// as a RNS polynomial mod Q, whose prime decomposition is given in `moduli`.
// The error polynomial has independent coefficients sampled from a centered
// binomial distribution of the given variance, such that the absolute value of
// every coefficient is smaller than a single prime modulus.
template <typename ModularInt>
absl::StatusOr<RnsPolynomial<ModularInt>> SampleError(
    int log_n, int variance,
    absl::Span<const PrimeModulus<ModularInt>* const> moduli,
    SecurePrng* prng) {
  if (log_n <= 0) {
    return absl::InvalidArgumentError("`log_n` must be positive.");
  }
  if (variance <= 0) {
    return absl::InvalidArgumentError("`variance` must be positive.");
  }
  if (moduli.empty()) {
    return absl::InvalidArgumentError("`moduli` must not be empty.");
  }

  int num_coeffs = 1 << log_n;
  const typename ModularInt::Params* mod_params_q0 = moduli[0]->ModParams();

  // Sample coefficients of e (mod q0).
  RLWE_ASSIGN_OR_RETURN(std::vector<ModularInt> e_coeffs_q0,
                        SampleFromErrorDistribution<ModularInt>(
                            num_coeffs, variance, prng, mod_params_q0));
  // Convert e (mod q0) to e (mod Q).
  return RnsPolynomial<ModularInt>::ConvertBalancedFromPolynomialCoeffs(
      e_coeffs_q0, mod_params_q0, moduli);
}

// Samples a RNS polynomial with uniform ternary coefficients {-1, 0, 1} modulo
// the RNS modulus Q given in `moduli`.
template <typename ModularInt>
absl::StatusOr<RnsPolynomial<ModularInt>> SampleUniformTernary(
    int log_n, absl::Span<const PrimeModulus<ModularInt>* const> moduli,
    SecurePrng* prng) {
  if (log_n <= 0) {
    return absl::InvalidArgumentError("`log_n` must be positive.");
  }
  if (moduli.empty()) {
    return absl::InvalidArgumentError("`moduli` must not be empty.");
  }
  // Sample coefficients of v (mod q0), and then convert to v (mod Q).
  const typename ModularInt::Params* mod_params_q0 = moduli[0]->ModParams();
  RLWE_ASSIGN_OR_RETURN(
      std::vector<ModularInt> v_coeffs_q0,
      SampleFromUniformTernary<ModularInt>(1 << log_n, mod_params_q0, prng));
  return RnsPolynomial<ModularInt>::ConvertBalancedFromPolynomialCoeffs(
      v_coeffs_q0, mod_params_q0, moduli);
}

namespace internal {

// Reduces a signed `DiscreteGaussianSampler` output `coeff` into `[0, q)`,
// where `q = mod_params.modulus`. Values above `kNegativeThreshold` are
// negative (two's complement).
//
// Folds `|coeff|` one `ModularInt::Int`-sized chunk at a time, most
// significant first (Horner's method), using Barrett reduction instead of
// `%`. Like `BarrettReduce`, this avoids division for samplers up to 128
// bits, without guaranteeing constant-time codegen.
template <typename ModularInt, typename SamplerInteger>
typename ModularInt::Int ReduceSignedSampleModPrime(
    SamplerInteger coeff, const typename ModularInt::Params& mod_params) {
  using Integer = typename ModularInt::Int;
  static_assert(std::numeric_limits<SamplerInteger>::is_integer &&
                    !std::numeric_limits<SamplerInteger>::is_signed,
                "SamplerInteger must be an unsigned integer type.");
  static_assert(
      sizeof(SamplerInteger) >= sizeof(Integer) &&
          sizeof(SamplerInteger) % sizeof(Integer) == 0,
      "SamplerInteger width must be at least and a multiple of Integer width.");

  // Compute `|coeff|` without branching on the sign; cast back from `int`
  // promotion for narrow unsigned types such as `Uint16`.
  const bool is_negative =
      coeff > DiscreteGaussianSampler<SamplerInteger>::kNegativeThreshold;
  const SamplerInteger neg_mask = static_cast<SamplerInteger>(
      SamplerInteger{0} - static_cast<SamplerInteger>(is_negative));
  const SamplerInteger abs_coeff =
      static_cast<SamplerInteger>((coeff ^ neg_mask) - neg_mask);

  constexpr int kIntBits = sizeof(Integer) * 8;
  constexpr int kNumChunks = sizeof(SamplerInteger) / sizeof(Integer);
  Integer rem = mod_params.BarrettReduce(
      static_cast<Integer>(abs_coeff >> ((kNumChunks - 1) * kIntBits)));
  // Guard with `if constexpr` so equal-width 128-bit samplers do not
  // instantiate the 128-bit `BarrettReduceBigInt` specializations, which fall
  // back to `%`.
  if constexpr (kNumChunks > 1) {
    using BigInt = typename ModularInt::BigInt;
    for (int k = kNumChunks - 2; k >= 0; --k) {
      const Integer chunk = static_cast<Integer>(abs_coeff >> (k * kIntBits));
      // `rem < q` and `MontgomeryIntParams::Create` enforces
      // `q < 2^(kIntBits - 2)`, so
      // `(rem << kIntBits) | chunk < q * 2^kIntBits < 2^(2 * kIntBits - 2)`,
      // below `BarrettReduceBigInt`'s `2^(2 * kIntBits - 1)` input bound.
      rem = mod_params.BarrettReduceBigInt(
          (static_cast<BigInt>(rem) << kIntBits) | static_cast<BigInt>(chunk));
    }
  }

  // Map negative non-zero residues to `q - rem` without branching, keeping
  // `rem == 0` at 0.
  const Integer neg_rem_mask =
      static_cast<Integer>(Integer{0} - (static_cast<Integer>(is_negative) &
                                         static_cast<Integer>(rem != 0)));
  return static_cast<Integer>(((mod_params.modulus - rem) & neg_rem_mask) |
                              (rem & static_cast<Integer>(~neg_rem_mask)));
}

// Samples an `RnsPolynomial` in coefficient form, calling `sample_fn` to draw
// each signed `DiscreteGaussianSampler` coefficient. Callers must ensure
// `log_n > 0` and `!moduli.empty()`.
template <typename ModularInt, typename SamplerInteger, typename SampleFn>
absl::StatusOr<RnsPolynomial<ModularInt>> SampleDiscreteGaussianImpl(
    int log_n, absl::Span<const PrimeModulus<ModularInt>* const> moduli,
    SampleFn sample_fn) {
  using Integer = typename ModularInt::Int;
  const int num_coeffs = 1 << log_n;
  const int num_moduli = moduli.size();
  std::vector<std::vector<ModularInt>> coeff_vectors(num_moduli);
  for (int j = 0; j < num_moduli; ++j) {
    coeff_vectors[j].reserve(num_coeffs);
  }
  for (int i = 0; i < num_coeffs; ++i) {
    RLWE_ASSIGN_OR_RETURN(SamplerInteger coeff, sample_fn());
    for (int j = 0; j < num_moduli; ++j) {
      const typename ModularInt::Params* mod_params = moduli[j]->ModParams();
      const Integer coeff_mod_qj =
          ReduceSignedSampleModPrime<ModularInt, SamplerInteger>(coeff,
                                                                 *mod_params);
      RLWE_ASSIGN_OR_RETURN(ModularInt coeff_qj,
                            ModularInt::ImportInt(coeff_mod_qj, mod_params));
      coeff_vectors[j].push_back(std::move(coeff_qj));
    }
  }
  return RnsPolynomial<ModularInt>::Create(std::move(coeff_vectors),
                                           /*is_ntt=*/false);
}

}  // namespace internal

// Samples a RNS polynomial with independent discrete Gaussian coefficients
// with Gaussian parameter `s`. That is, each coefficient c has probability
// proportional to exp(-c^2 / (2 * s^2)).
// Note that coefficients are represented modulo Q as given in `moduli`, where
// negative c's are represented as Q - abs(c).
//
// Pass a wider `SamplerInteger` (such as `absl::uint128`) when `s` reaches or
// exceeds `DiscreteGaussianSampler::MaxStandardDeviation()` for
// `ModularInt::Int` (e.g., for composite RNS moduli). `SamplerInteger` must be
// an unsigned integer type whose width is at least and a multiple of the width
// of `ModularInt::Int`.
template <typename ModularInt,
          typename SamplerInteger = typename ModularInt::Int>
absl::StatusOr<RnsPolynomial<ModularInt>> SampleDiscreteGaussian(
    int log_n, double s,
    absl::Span<const PrimeModulus<ModularInt>* const> moduli,
    const DiscreteGaussianSampler<SamplerInteger>* dg_sampler,
    SecurePrng* prng) {
  if (log_n <= 0) {
    return absl::InvalidArgumentError("`log_n` must be positive.");
  }
  if (moduli.empty()) {
    return absl::InvalidArgumentError("`moduli` must not be empty.");
  }
  if (dg_sampler == nullptr) {
    return absl::InvalidArgumentError("`dg_sampler` must not be null.");
  }
  if (prng == nullptr) {
    return absl::InvalidArgumentError("`prng` must not be null.");
  }

  // Precompute the number of iterations needed to run the sampling algorithm.
  RLWE_ASSIGN_OR_RETURN(int num_iterations, dg_sampler->NumIterations(s));

  return internal::SampleDiscreteGaussianImpl<ModularInt, SamplerInteger>(
      log_n, moduli, [dg_sampler, s, num_iterations, prng]() {
        return dg_sampler->SampleWithIterations(s, num_iterations, *prng);
      });
}

// Samples a RNS polynomial with independent discrete Gaussian coefficients,
// sampled from the base Gaussian distribution defined in `dg_sampler`.
//
// Pass a wider `SamplerInteger` (such as `absl::uint128`) to reuse a wider
// sampler, or when the base standard deviation reaches or exceeds
// `DiscreteGaussianSampler::MaxStandardDeviation()` for `ModularInt::Int`
// (e.g., with `Uint16` limbs). `SamplerInteger` must be an unsigned integer
// type whose width is at least and a multiple of the width of
// `ModularInt::Int`.
template <typename ModularInt,
          typename SamplerInteger = typename ModularInt::Int>
absl::StatusOr<RnsPolynomial<ModularInt>> SampleDiscreteGaussian(
    int log_n, absl::Span<const PrimeModulus<ModularInt>* const> moduli,
    const DiscreteGaussianSampler<SamplerInteger>* dg_sampler,
    SecurePrng* prng) {
  if (log_n <= 0) {
    return absl::InvalidArgumentError("`log_n` must be positive.");
  }
  if (moduli.empty()) {
    return absl::InvalidArgumentError("`moduli` must not be empty.");
  }
  if (dg_sampler == nullptr) {
    return absl::InvalidArgumentError("`dg_sampler` must not be null.");
  }
  if (prng == nullptr) {
    return absl::InvalidArgumentError("`prng` must not be null.");
  }

  return internal::SampleDiscreteGaussianImpl<ModularInt, SamplerInteger>(
      log_n, moduli,
      [dg_sampler, prng]() { return dg_sampler->Sample(*prng); });
}

}  // namespace rlwe

#endif  // RLWE_RNS_ERROR_DISTRIBUTION_H_
