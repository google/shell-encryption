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

#include "shell_encryption/rns/error_distribution.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

#include <gmock/gmock.h>
#include <gtest/gtest.h>
#include "absl/log/check.h"
#include "absl/numeric/int128.h"
#include "absl/status/status.h"
#include "absl/strings/string_view.h"
#include "shell_encryption/int256.h"
#include "shell_encryption/integral_types.h"
#include "shell_encryption/montgomery.h"
#include "shell_encryption/prng/single_thread_hkdf_prng.h"
#include "shell_encryption/rns/crt_interpolation.h"
#include "shell_encryption/rns/rns_context.h"
#include "shell_encryption/rns/rns_modulus.h"
#include "shell_encryption/rns/rns_polynomial.h"
#include "shell_encryption/rns/testing/parameters.h"
#include "shell_encryption/sampler/discrete_gaussian.h"
#include "shell_encryption/testing/parameters.h"
#include "shell_encryption/testing/status_matchers.h"
#include "shell_encryption/testing/status_testing.h"

namespace rlwe {
namespace {

using Prng = SingleThreadHkdfPrng;
using ::rlwe::testing::StatusIs;
using ::testing::HasSubstr;

constexpr int kVariance = 8;             // Common error variance.
constexpr double kBaseGaussianS = 12.8;  // For the base Gaussian distribution.
constexpr absl::string_view kPrngSeed =
    "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";

// Test fixture for error distribution sampling functions.
template <typename ModularInt>
class ErrorDistributionTest : public ::testing::Test {
 protected:
  using ModularIntParams = typename ModularInt::Params;
  using Integer = typename ModularInt::Int;

  void SetUp() override {
    testing::RnsParameters<ModularInt> rns_params =
        testing::GetRnsParameters<ModularInt>();

    // Create the RNS context.
    auto rns_context = RnsContext<ModularInt>::Create(
        rns_params.log_n, rns_params.qs, rns_params.ps, rns_params.t);
    CHECK(rns_context.ok());
    rns_context_ = std::make_unique<const RnsContext<ModularInt>>(
        std::move(rns_context.value()));
    moduli_ = rns_context_->MainPrimeModuli();

    // Create a PRNG for instantiating the samplers.
    auto prng = Prng::Create(kPrngSeed.substr(0, Prng::SeedLength()));
    CHECK(prng.ok());
    prng_ = std::move(prng.value());
  }

  void SetUpGaussianSampler() {
    auto sampler = DiscreteGaussianSampler<Integer>::Create(kBaseGaussianS);
    CHECK(sampler.ok());
    dg_sampler_ = std::move(sampler.value());
  }

  // Convert a vector `coeffs` of balanced mod q integers to their signed
  // integer values, where q is given in `mod_params`. Balanced mod q
  // representation uses numbers in [0, q / 2) for positive values and numbers
  // in [q / 2, q) for negative values. We assume that `coeffs` represent
  // integers with small absolute values to fit in int32_t.
  std::vector<int32_t> ConvertToSignedIntegerValues(
      const std::vector<ModularInt>& coeffs,
      const ModularIntParams* mod_params) const {
    Integer q = mod_params->modulus;
    Integer q_half = q >> 1;
    std::vector<int32_t> values;
    values.reserve(coeffs.size());
    for (const auto& coeff : coeffs) {
      Integer coeff_bal_mod_q = coeff.ExportInt(mod_params);
      if (coeff_bal_mod_q > q_half) {  // negative value
        int32_t coeff_abs_value = static_cast<int32_t>(q - coeff_bal_mod_q);
        values.push_back(-coeff_abs_value);
      } else {  // positive value
        int32_t coeff_abs_value = static_cast<int32_t>(coeff_bal_mod_q);
        values.push_back(coeff_abs_value);
      }
    }
    return values;
  }

  std::unique_ptr<const RnsContext<ModularInt>> rns_context_;
  std::vector<const PrimeModulus<ModularInt>*> moduli_;
  std::unique_ptr<Prng> prng_;
  std::unique_ptr<const DiscreteGaussianSampler<Integer>> dg_sampler_;
};
TYPED_TEST_SUITE(ErrorDistributionTest, testing::ModularIntTypes);

// Unit tests for `SampleError()`.

TYPED_TEST(ErrorDistributionTest, SampleErrorFailsIfLogNIsNotPositive) {
  EXPECT_THAT(SampleError<TypeParam>(
                  /*log_n=*/-1, kVariance, this->moduli_, this->prng_.get()),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`log_n` must be positive")));
  EXPECT_THAT(SampleError<TypeParam>(
                  /*log_n=*/0, kVariance, this->moduli_, this->prng_.get()),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`log_n` must be positive")));
}

TYPED_TEST(ErrorDistributionTest, SampleErrorFailsIfVarianceIsNotPositive) {
  int log_n = this->rns_context_->LogN();
  EXPECT_THAT(SampleError<TypeParam>(log_n, /*variance=*/-1, this->moduli_,
                                     this->prng_.get()),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`variance` must be positive")));
  EXPECT_THAT(SampleError<TypeParam>(log_n, /*variance=*/0, this->moduli_,
                                     this->prng_.get()),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`variance` must be positive")));
}

TYPED_TEST(ErrorDistributionTest, SampleErrorFailsIfModuliIsEmpty) {
  int log_n = this->rns_context_->LogN();
  EXPECT_THAT(SampleError<TypeParam>(log_n, kVariance, /*moduli=*/{},
                                     this->prng_.get()),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`moduli` must not be empty")));
}

TYPED_TEST(ErrorDistributionTest,
           SampleErrorReturnsPolynomialWithSmallCoefficients) {
  int log_n = this->rns_context_->LogN();
  ASSERT_OK_AND_ASSIGN(RnsPolynomial<TypeParam> e,
                       SampleError<TypeParam>(log_n, kVariance, this->moduli_,
                                              this->prng_.get()));
  ASSERT_EQ(e.NumModuli(), this->moduli_.size());
  ASSERT_EQ(e.NumCoeffs(), 1 << log_n);

  // Since the error variance is sufficiently smaller than the RNS moduli qi,
  // e (mod qi) and e (mod qj) should represent the same integer values for all
  // other RNS moduli qj.
  ASSERT_OK(e.ConvertToCoeffForm(this->moduli_));
  std::vector<int32_t> e_coeffs_q0 = this->ConvertToSignedIntegerValues(
      e.Coeffs()[0], this->moduli_[0]->ModParams());
  for (int i = 1; i < this->moduli_.size(); ++i) {
    std::vector<int32_t> e_coeffs_qi = this->ConvertToSignedIntegerValues(
        e.Coeffs()[i], this->moduli_[i]->ModParams());
    EXPECT_EQ(e_coeffs_q0, e_coeffs_qi);
  }

  // The error should be small but not zero.
  int32_t e_coeff_max = 0;
  for (auto e_coeff_q0 : e_coeffs_q0) {
    int32_t e_coeff_abs = abs(e_coeff_q0);
    if (e_coeff_abs > e_coeff_max) {
      e_coeff_max = e_coeff_abs;
    }
    // Each error value should be in [-2 * variance, 2 * variance].
    EXPECT_LT(e_coeff_abs, 2 * kVariance + 1);
  }
  EXPECT_GT(e_coeff_max, 0);
}

// Tests for `SampleUniformTernary`.
TYPED_TEST(ErrorDistributionTest,
           SampleUniformTernaryFailsIfLogNIsNotPositive) {
  EXPECT_THAT(SampleUniformTernary<TypeParam>(
                  /*log_n=*/-1, this->moduli_, this->prng_.get()),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`log_n` must be positive")));
  EXPECT_THAT(SampleUniformTernary<TypeParam>(
                  /*log_n=*/0, this->moduli_, this->prng_.get()),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`log_n` must be positive")));
}

TYPED_TEST(ErrorDistributionTest, SampleUniformTernaryFailsIfModuliIsEmpty) {
  int log_n = this->rns_context_->LogN();
  EXPECT_THAT(
      SampleUniformTernary<TypeParam>(log_n, /*moduli=*/{}, this->prng_.get()),
      StatusIs(absl::StatusCode::kInvalidArgument,
               HasSubstr("`moduli` must not be empty")));
}

TYPED_TEST(ErrorDistributionTest,
           SampleUniformTernaryReturnsPolynomialWithTernaryCoefficients) {
  int log_n = this->rns_context_->LogN();
  ASSERT_OK_AND_ASSIGN(
      RnsPolynomial<TypeParam> e,
      SampleUniformTernary<TypeParam>(log_n, this->moduli_, this->prng_.get()));
  ASSERT_EQ(e.NumModuli(), this->moduli_.size());
  ASSERT_EQ(e.NumCoeffs(), 1 << log_n);
  ASSERT_TRUE(e.IsNttForm());

  // When in the coefficient form, e (mod qi) and e (mod qj) should represent
  // the same integer values in {-1, 0, 1} for all RNS moduli qi and qj.
  ASSERT_OK(e.ConvertToCoeffForm(this->moduli_));
  std::vector<int32_t> e_coeffs_q0 = this->ConvertToSignedIntegerValues(
      e.Coeffs()[0], this->moduli_[0]->ModParams());
  for (int k = 0; k < e_coeffs_q0.size(); ++k) {
    EXPECT_TRUE(e_coeffs_q0[k] <= 1 || e_coeffs_q0[k] == -1);
  }
  for (int i = 1; i < this->moduli_.size(); ++i) {
    std::vector<int32_t> e_coeffs_qi = this->ConvertToSignedIntegerValues(
        e.Coeffs()[i], this->moduli_[i]->ModParams());
    EXPECT_EQ(e_coeffs_q0, e_coeffs_qi);
  }
}

// Tests for `SampleDiscreteGaussian`.
TYPED_TEST(ErrorDistributionTest,
           SampleDiscreteGaussianFailsIfLogNIsNotPositive) {
  this->SetUpGaussianSampler();
  EXPECT_THAT(SampleDiscreteGaussian<TypeParam>(
                  /*log_n=*/-1, kBaseGaussianS, this->moduli_,
                  this->dg_sampler_.get(), this->prng_.get()),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`log_n` must be positive")));
  EXPECT_THAT(SampleDiscreteGaussian<TypeParam>(
                  /*log_n=*/0, kBaseGaussianS, this->moduli_,
                  this->dg_sampler_.get(), this->prng_.get()),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`log_n` must be positive")));

  // Sample from the base Gaussian distribution.
  EXPECT_THAT(SampleDiscreteGaussian<TypeParam>(
                  /*log_n=*/-1, this->moduli_, this->dg_sampler_.get(),
                  this->prng_.get()),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`log_n` must be positive")));
  EXPECT_THAT(SampleDiscreteGaussian<TypeParam>(
                  /*log_n=*/0, this->moduli_, this->dg_sampler_.get(),
                  this->prng_.get()),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`log_n` must be positive")));
}

TYPED_TEST(ErrorDistributionTest, SampleDiscreteGaussianFailsIfModuliIsEmpty) {
  this->SetUpGaussianSampler();
  int log_n = this->rns_context_->LogN();
  EXPECT_THAT(SampleDiscreteGaussian<TypeParam>(
                  log_n, kBaseGaussianS, /*moduli=*/{}, this->dg_sampler_.get(),
                  this->prng_.get()),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`moduli` must not be empty")));
  EXPECT_THAT(
      SampleDiscreteGaussian<TypeParam>(
          log_n, /*moduli=*/{}, this->dg_sampler_.get(), this->prng_.get()),
      StatusIs(absl::StatusCode::kInvalidArgument,
               HasSubstr("`moduli` must not be empty")));
}

TYPED_TEST(ErrorDistributionTest, SampleDiscreteGaussianFailsIfSamplerIsNull) {
  int log_n = this->rns_context_->LogN();
  EXPECT_THAT(SampleDiscreteGaussian<TypeParam>(
                  log_n, kBaseGaussianS, this->moduli_, /*dg_sampler=*/nullptr,
                  this->prng_.get()),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`dg_sampler` must not be null")));
  EXPECT_THAT(
      SampleDiscreteGaussian<TypeParam>(
          log_n, this->moduli_, /*dg_sampler=*/nullptr, this->prng_.get()),
      StatusIs(absl::StatusCode::kInvalidArgument,
               HasSubstr("`dg_sampler` must not be null")));
}

TYPED_TEST(ErrorDistributionTest, SampleDiscreteGaussianFailsIfPrngIsNull) {
  this->SetUpGaussianSampler();
  int log_n = this->rns_context_->LogN();
  EXPECT_THAT(SampleDiscreteGaussian<TypeParam>(
                  log_n, kBaseGaussianS, this->moduli_, this->dg_sampler_.get(),
                  /*prng=*/nullptr),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`prng` must not be null")));
  EXPECT_THAT(SampleDiscreteGaussian<TypeParam>(
                  log_n, this->moduli_, this->dg_sampler_.get(),
                  /*prng=*/nullptr),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`prng` must not be null")));
}

TYPED_TEST(ErrorDistributionTest,
           SampleDiscreteGaussianReturnsPolynomialWithBoundedCoefficients) {
  this->SetUpGaussianSampler();
  int log_n = this->rns_context_->LogN();
  double s = this->dg_sampler_->BaseParameter() * 2;
  ASSERT_OK_AND_ASSIGN(
      RnsPolynomial<TypeParam> e,
      SampleDiscreteGaussian<TypeParam>(
          log_n, s, this->moduli_, this->dg_sampler_.get(), this->prng_.get()));
  ASSERT_EQ(e.NumModuli(), this->moduli_.size());
  ASSERT_EQ(e.NumCoeffs(), 1 << log_n);

  // We choose a small standard deviation s such that e (mod qi) and e (mod qj)
  // should represent the same integer values for all RNS moduli qi and qj.
  // Moreover, the coefficients should have bounded values.
  std::vector<int32_t> e_coeffs_q0 = this->ConvertToSignedIntegerValues(
      e.Coeffs()[0], this->moduli_[0]->ModParams());
  for (int i = 1; i < this->moduli_.size(); ++i) {
    std::vector<int32_t> e_coeffs_qi = this->ConvertToSignedIntegerValues(
        e.Coeffs()[i], this->moduli_[i]->ModParams());
    EXPECT_EQ(e_coeffs_q0, e_coeffs_qi);
  }

  auto [e_coeff_min, e_coeff_max] =
      std::minmax_element(e_coeffs_q0.begin(), e_coeffs_q0.end());
  int32_t coeff_max_bound = static_cast<int32_t>(std::round(
      DiscreteGaussianSampler<typename TypeParam::Int>::kTailBoundMultiplier *
      s));
  EXPECT_GT(*e_coeff_max, 0);
  EXPECT_LT(*e_coeff_max, coeff_max_bound);
  EXPECT_GT(*e_coeff_min, -coeff_max_bound);
  EXPECT_LT(*e_coeff_min, 0);
}

TYPED_TEST(ErrorDistributionTest,
           SampleDiscreteGaussianBaseReturnsPolynomialWithBoundedCoefficients) {
  this->SetUpGaussianSampler();
  int log_n = this->rns_context_->LogN();
  ASSERT_OK_AND_ASSIGN(
      RnsPolynomial<TypeParam> e,
      SampleDiscreteGaussian<TypeParam>(
          log_n, this->moduli_, this->dg_sampler_.get(), this->prng_.get()));
  ASSERT_EQ(e.NumModuli(), this->moduli_.size());
  ASSERT_EQ(e.NumCoeffs(), 1 << log_n);

  // We choose a small standard deviation s such that e (mod qi) and e (mod qj)
  // should represent the same integer values for all RNS moduli qi and qj.
  // Moreover, the coefficients should have bounded values.
  std::vector<int32_t> e_coeffs_q0 = this->ConvertToSignedIntegerValues(
      e.Coeffs()[0], this->moduli_[0]->ModParams());
  for (int i = 1; i < this->moduli_.size(); ++i) {
    std::vector<int32_t> e_coeffs_qi = this->ConvertToSignedIntegerValues(
        e.Coeffs()[i], this->moduli_[i]->ModParams());
    EXPECT_EQ(e_coeffs_q0, e_coeffs_qi);
  }

  auto [e_coeff_min, e_coeff_max] =
      std::minmax_element(e_coeffs_q0.begin(), e_coeffs_q0.end());
  // The base Gaussian sampler is instantiated with `kBaseGaussianS`, so we
  // compute the expected max norm using a tail bound.
  int32_t coeff_max_bound = static_cast<int32_t>(
      DiscreteGaussianSampler<typename TypeParam::Int>::kTailBoundMultiplier *
      kBaseGaussianS);
  EXPECT_GT(*e_coeff_max, 0);
  EXPECT_LT(*e_coeff_max, coeff_max_bound);
  EXPECT_GT(*e_coeff_min, -coeff_max_bound);
  EXPECT_LT(*e_coeff_min, 0);
}

TEST(ErrorDistributionWideSamplerTest,
     SampleDiscreteGaussianWithUint128SamplerAndUint64Limbs) {
  using ModularInt = MontgomeryInt<Uint64>;
  constexpr int kLogN = 12;
  constexpr Uint64 kPlaintextModulus = 262145ULL;
  const std::vector<Uint64> kModuli = {281474976546817ULL, 281474975662081ULL};
  constexpr double kWideS = 4.81659e+19;

  ASSERT_OK_AND_ASSIGN(
      auto rns_context,
      RnsContext<ModularInt>::CreateForBfv(kLogN, kModuli, /*ps=*/{},
                                           kPlaintextModulus));
  std::vector<const PrimeModulus<ModularInt>*> moduli =
      rns_context.MainPrimeModuli();
  ASSERT_OK_AND_ASSIGN(auto prng,
                       Prng::Create(kPrngSeed.substr(0, Prng::SeedLength())));

  // Sampling with a 128-bit sampler into 64-bit RNS limbs succeeds and matches
  // the target distribution after CRT reconstruction.
  ASSERT_OK_AND_ASSIGN(
      auto dg_sampler128,
      DiscreteGaussianSampler<absl::uint128>::Create(kBaseGaussianS));
  ASSERT_OK_AND_ASSIGN(
      RnsPolynomial<ModularInt> e,
      SampleDiscreteGaussian<ModularInt>(kLogN, kWideS, moduli,
                                         dg_sampler128.get(), prng.get()));
  ASSERT_EQ(e.NumModuli(), moduli.size());
  ASSERT_EQ(e.NumCoeffs(), 1 << kLogN);

  std::vector<uint256> modulus_hats =
      RnsModulusComplements<ModularInt, uint256>(moduli);
  ASSERT_OK_AND_ASSIGN(
      std::vector<ModularInt> modulus_hat_invs,
      rns_context.MainPrimeModulusCrtFactors(moduli.size() - 1));
  ASSERT_OK_AND_ASSIGN(
      std::vector<uint256> coeffs_q,
      (CrtInterpolation<ModularInt, uint256>(e.Coeffs(), moduli, modulus_hats,
                                             modulus_hat_invs)));

  uint256 q = uint256(kModuli[0]) * uint256(kModuli[1]);
  uint256 q_half = q >> 1;

  double sum = 0.0;
  double sum_sq = 0.0;
  double max_abs = 0.0;
  const double expected_bound =
      DiscreteGaussianSampler<absl::uint128>::kTailBoundMultiplier * kWideS;
  for (const uint256& coeff : coeffs_q) {
    double signed_val = 0.0;
    if (coeff > q_half) {
      signed_val = -static_cast<double>(static_cast<absl::uint128>(q - coeff));
    } else {
      signed_val = static_cast<double>(static_cast<absl::uint128>(coeff));
    }
    double abs_val = std::abs(signed_val);
    EXPECT_LT(abs_val, expected_bound);
    if (abs_val > max_abs) {
      max_abs = abs_val;
    }
    sum += signed_val;
    sum_sq += signed_val * signed_val;
  }

  const int num_coeffs = 1 << kLogN;
  double mean = sum / num_coeffs;
  double variance = sum_sq / num_coeffs - mean * mean;
  double std_dev = std::sqrt(variance);

  EXPECT_GT(max_abs, std::exp2(63));
  EXPECT_LT(std::abs(mean), 0.15 * kWideS);
  EXPECT_GT(std_dev, 0.85 * kWideS);
  EXPECT_LT(std_dev, 1.15 * kWideS);
}

TEST(ErrorDistributionWideSamplerTest,
     SampleDiscreteGaussianBaseWithUint128SamplerAndUint64Limbs) {
  using ModularInt = MontgomeryInt<Uint64>;
  constexpr int kLogN = 10;
  constexpr Uint64 kPlaintextModulus = 262145ULL;
  const std::vector<Uint64> kModuli = {281474976546817ULL, 281474975662081ULL};

  ASSERT_OK_AND_ASSIGN(
      auto rns_context,
      RnsContext<ModularInt>::CreateForBfv(kLogN, kModuli, /*ps=*/{},
                                           kPlaintextModulus));
  std::vector<const PrimeModulus<ModularInt>*> moduli =
      rns_context.MainPrimeModuli();
  ASSERT_OK_AND_ASSIGN(auto prng,
                       Prng::Create(kPrngSeed.substr(0, Prng::SeedLength())));
  ASSERT_OK_AND_ASSIGN(
      auto dg_sampler128,
      DiscreteGaussianSampler<absl::uint128>::Create(kBaseGaussianS));

  ASSERT_OK_AND_ASSIGN(RnsPolynomial<ModularInt> e,
                       SampleDiscreteGaussian<ModularInt>(
                           kLogN, moduli, dg_sampler128.get(), prng.get()));
  ASSERT_EQ(e.NumModuli(), moduli.size());
  ASSERT_EQ(e.NumCoeffs(), 1 << kLogN);

  const Uint64 q0 = moduli[0]->Modulus();
  const Uint64 q1 = moduli[1]->Modulus();
  const Uint64 bound = static_cast<Uint64>(
      DiscreteGaussianSampler<absl::uint128>::kTailBoundMultiplier *
      kBaseGaussianS);
  bool saw_positive = false;
  bool saw_negative = false;
  for (int i = 0; i < (1 << kLogN); ++i) {
    Uint64 c0 = e.Coeffs()[0][i].ExportInt(moduli[0]->ModParams());
    Uint64 c1 = e.Coeffs()[1][i].ExportInt(moduli[1]->ModParams());
    int64_t s0 = c0 > (q0 >> 1) ? -static_cast<int64_t>(q0 - c0)
                                : static_cast<int64_t>(c0);
    int64_t s1 = c1 > (q1 >> 1) ? -static_cast<int64_t>(q1 - c1)
                                : static_cast<int64_t>(c1);
    EXPECT_EQ(s0, s1);
    EXPECT_LT(std::abs(s0), static_cast<int64_t>(bound));
    if (s0 > 0) saw_positive = true;
    if (s0 < 0) saw_negative = true;
  }
  EXPECT_TRUE(saw_positive);
  EXPECT_TRUE(saw_negative);
}

template <typename ModularInt, typename SamplerInteger>
void VerifyReduceSignedSampleModPrime(
    const typename ModularInt::Params* mod_params,
    const std::vector<SamplerInteger>& test_values) {
  using Integer = typename ModularInt::Int;
  const Integer qj = mod_params->modulus;
  const uint256 qj_256(static_cast<absl::uint128>(qj));

  for (SamplerInteger coeff : test_values) {
    bool is_negative =
        coeff > DiscreteGaussianSampler<SamplerInteger>::kNegativeThreshold;
    SamplerInteger abs_coeff =
        is_negative ? static_cast<SamplerInteger>(
                          static_cast<SamplerInteger>(0) - coeff)
                    : coeff;
    Integer expected_rem = static_cast<Integer>(
        uint256(static_cast<absl::uint128>(abs_coeff)) % qj_256);
    Integer expected =
        is_negative ? (expected_rem == 0 ? 0 : qj - expected_rem)
                    : expected_rem;

    ASSERT_OK_AND_ASSIGN(
        Integer actual,
        (internal::ReduceSignedSampleModPrime<ModularInt, SamplerInteger>(
            coeff, mod_params)));
    EXPECT_EQ(actual, expected);
  }
}

template <typename ModularInt, typename SamplerInteger>
std::vector<SamplerInteger> BuildSignedBoundaryTestValues(
    typename ModularInt::Int qj) {
  constexpr SamplerInteger kNegThreshold =
      DiscreteGaussianSampler<SamplerInteger>::kNegativeThreshold;
  constexpr SamplerInteger kMax = std::numeric_limits<SamplerInteger>::max();
  std::vector<SamplerInteger> values = {
      static_cast<SamplerInteger>(0),
      static_cast<SamplerInteger>(1),
      kMax,  // -1
      kNegThreshold,
      static_cast<SamplerInteger>(kNegThreshold + 1),  // -2^(W-1)
      static_cast<SamplerInteger>(kNegThreshold - 1),
      static_cast<SamplerInteger>(kNegThreshold + 2),
  };

  // Positive and negative multiples of `qj` (exercising `rem == 0`) and
  // neighbors `+/- 1` when they fit within the signed range of SamplerInteger.
  uint256 threshold_256(static_cast<absl::uint128>(kNegThreshold));
  uint256 qj_256(static_cast<absl::uint128>(qj));
  if (qj_256 <= threshold_256) {
    SamplerInteger q = static_cast<SamplerInteger>(qj);
    values.push_back(q);
    values.push_back(static_cast<SamplerInteger>(q - 1));
    values.push_back(
        static_cast<SamplerInteger>(static_cast<SamplerInteger>(0) - q));
    values.push_back(
        static_cast<SamplerInteger>(static_cast<SamplerInteger>(0) - (q - 1)));
    if (qj_256 * uint256(2) <= threshold_256) {
      SamplerInteger two_q = static_cast<SamplerInteger>(q * 2);
      values.push_back(two_q);
      values.push_back(
          static_cast<SamplerInteger>(static_cast<SamplerInteger>(0) - two_q));
    }
    if (qj_256 + uint256(1) <= threshold_256) {
      values.push_back(static_cast<SamplerInteger>(q + 1));
      values.push_back(static_cast<SamplerInteger>(
          static_cast<SamplerInteger>(0) - (q + 1)));
    }
  }
  return values;
}

TYPED_TEST(ErrorDistributionTest,
           ReduceSignedSampleModPrimeMatchesReferenceSameWidth) {
  using Integer = typename TypeParam::Int;
  const typename TypeParam::Params* mod_params = this->moduli_[0]->ModParams();
  std::vector<Integer> values =
      BuildSignedBoundaryTestValues<TypeParam, Integer>(mod_params->modulus);
  VerifyReduceSignedSampleModPrime<TypeParam, Integer>(mod_params, values);
}

TEST(ErrorDistributionWideSamplerTest,
     ReduceSignedSampleModPrimeWiderAndNarrowerTypes) {
  // Wider SamplerInteger: absl::uint128 -> Uint64 (2 chunks), Uint32 (4
  // chunks), Uint16 (8 chunks), and Uint64 -> Uint32 (2 chunks).
  {
    using ModularInt = MontgomeryInt<Uint64>;
    constexpr Uint64 kModulus = 281474976546817ULL;
    ASSERT_OK_AND_ASSIGN(auto mod_params,
                         ModularInt::Params::Create(kModulus));
    auto values =
        BuildSignedBoundaryTestValues<ModularInt, absl::uint128>(kModulus);
    // Multi-limb positive and negative multiples of `kModulus` exceeding 2^64.
    absl::uint128 multi_limb_mult =
        absl::uint128((1ULL << 50) + 12345ULL) * absl::uint128(kModulus);
    EXPECT_LE(multi_limb_mult,
              DiscreteGaussianSampler<absl::uint128>::kNegativeThreshold);
    EXPECT_EQ(multi_limb_mult % absl::uint128(kModulus), 0);
    values.push_back(multi_limb_mult);
    values.push_back(absl::uint128(0) - multi_limb_mult);
    // Values where high-chunk * R + low-chunk wraps past `kModulus`.
    values.push_back(absl::MakeUint128(kModulus - 1, kModulus - 1));
    values.push_back(
        absl::uint128(0) - absl::MakeUint128(kModulus - 1, kModulus - 1));
    VerifyReduceSignedSampleModPrime<ModularInt, absl::uint128>(
        mod_params.get(), values);

    // Narrower SamplerInteger: Uint32 -> Uint64.
    auto narrow_values =
        BuildSignedBoundaryTestValues<ModularInt, Uint32>(kModulus);
    narrow_values.push_back(static_cast<Uint32>(123456789U));
    narrow_values.push_back(static_cast<Uint32>(0) -
                            static_cast<Uint32>(123456789U));
    VerifyReduceSignedSampleModPrime<ModularInt, Uint32>(mod_params.get(),
                                                         narrow_values);
  }
  {
    using ModularInt = MontgomeryInt<Uint32>;
    constexpr Uint32 kModulus = 1073479681U;
    ASSERT_OK_AND_ASSIGN(auto mod_params,
                         ModularInt::Params::Create(kModulus));
    auto u128_values =
        BuildSignedBoundaryTestValues<ModularInt, absl::uint128>(kModulus);
    absl::uint128 multi_limb_mult =
        absl::MakeUint128(0x12345678ULL, 0x9abcdef0ULL) *
        absl::uint128(kModulus);
    EXPECT_LE(multi_limb_mult,
              DiscreteGaussianSampler<absl::uint128>::kNegativeThreshold);
    EXPECT_EQ(multi_limb_mult % absl::uint128(kModulus), 0);
    u128_values.push_back(multi_limb_mult);
    u128_values.push_back(absl::uint128(0) - multi_limb_mult);
    VerifyReduceSignedSampleModPrime<ModularInt, absl::uint128>(
        mod_params.get(), u128_values);

    auto u64_values =
        BuildSignedBoundaryTestValues<ModularInt, Uint64>(kModulus);
    Uint64 wide_mult = (1ULL << 31) * static_cast<Uint64>(kModulus);
    EXPECT_LE(wide_mult, DiscreteGaussianSampler<Uint64>::kNegativeThreshold);
    EXPECT_EQ(wide_mult % static_cast<Uint64>(kModulus), 0);
    u64_values.push_back(wide_mult);
    u64_values.push_back(static_cast<Uint64>(0) - wide_mult);
    VerifyReduceSignedSampleModPrime<ModularInt, Uint64>(mod_params.get(),
                                                         u64_values);

    // Narrower SamplerInteger: Uint16 -> Uint32.
    auto u16_values =
        BuildSignedBoundaryTestValues<ModularInt, Uint16>(kModulus);
    VerifyReduceSignedSampleModPrime<ModularInt, Uint16>(mod_params.get(),
                                                         u16_values);
  }
  {
    using ModularInt = MontgomeryInt<Uint16>;
    constexpr Uint16 kModulus = 12289;
    ASSERT_OK_AND_ASSIGN(auto mod_params,
                         ModularInt::Params::Create(kModulus));
    auto u128_values =
        BuildSignedBoundaryTestValues<ModularInt, absl::uint128>(kModulus);
    absl::uint128 multi_limb_mult =
        absl::MakeUint128(0x0000123456789abcULL, 0xfedcba9876543210ULL) *
        absl::uint128(kModulus);
    EXPECT_LE(multi_limb_mult,
              DiscreteGaussianSampler<absl::uint128>::kNegativeThreshold);
    EXPECT_EQ(multi_limb_mult % absl::uint128(kModulus), 0);
    u128_values.push_back(multi_limb_mult);
    u128_values.push_back(absl::uint128(0) - multi_limb_mult);
    VerifyReduceSignedSampleModPrime<ModularInt, absl::uint128>(
        mod_params.get(), u128_values);
  }
  {
    // Narrower SamplerInteger: Uint64 -> absl::uint128.
    using ModularInt = MontgomeryInt<absl::uint128>;
    const absl::uint128 kModulus =
        (absl::uint128(1) << 100) - absl::uint128(1245183);
    ASSERT_OK_AND_ASSIGN(auto mod_params,
                         ModularInt::Params::Create(kModulus));
    auto u64_values =
        BuildSignedBoundaryTestValues<ModularInt, Uint64>(kModulus);
    VerifyReduceSignedSampleModPrime<ModularInt, Uint64>(mod_params.get(),
                                                         u64_values);
  }
}

TEST(ErrorDistributionWideSamplerTest,
     SampleDiscreteGaussianWithNarrowerSamplerInteger) {
  using ModularInt = MontgomeryInt<Uint64>;
  constexpr int kLogN = 10;
  constexpr Uint64 kPlaintextModulus = 262145ULL;
  const std::vector<Uint64> kModuli = {281474976546817ULL, 281474975662081ULL};

  ASSERT_OK_AND_ASSIGN(
      auto rns_context,
      RnsContext<ModularInt>::CreateForBfv(kLogN, kModuli, /*ps=*/{},
                                           kPlaintextModulus));
  std::vector<const PrimeModulus<ModularInt>*> moduli =
      rns_context.MainPrimeModuli();
  ASSERT_OK_AND_ASSIGN(auto prng,
                       Prng::Create(kPrngSeed.substr(0, Prng::SeedLength())));
  ASSERT_OK_AND_ASSIGN(
      auto dg_sampler32,
      DiscreteGaussianSampler<Uint32>::Create(kBaseGaussianS));

  ASSERT_OK_AND_ASSIGN(
      RnsPolynomial<ModularInt> e,
      SampleDiscreteGaussian<ModularInt>(kLogN, kBaseGaussianS * 2, moduli,
                                         dg_sampler32.get(), prng.get()));
  ASSERT_EQ(e.NumModuli(), moduli.size());
  ASSERT_EQ(e.NumCoeffs(), 1 << kLogN);

  const Uint64 q0 = moduli[0]->Modulus();
  const Uint64 q1 = moduli[1]->Modulus();
  const int64_t bound = static_cast<int64_t>(
      DiscreteGaussianSampler<Uint32>::kTailBoundMultiplier *
      (kBaseGaussianS * 2));
  bool saw_positive = false;
  bool saw_negative = false;
  for (int i = 0; i < (1 << kLogN); ++i) {
    Uint64 c0 = e.Coeffs()[0][i].ExportInt(moduli[0]->ModParams());
    Uint64 c1 = e.Coeffs()[1][i].ExportInt(moduli[1]->ModParams());
    int64_t s0 = c0 > (q0 >> 1) ? -static_cast<int64_t>(q0 - c0)
                                : static_cast<int64_t>(c0);
    int64_t s1 = c1 > (q1 >> 1) ? -static_cast<int64_t>(q1 - c1)
                                : static_cast<int64_t>(c1);
    EXPECT_EQ(s0, s1);
    EXPECT_LT(std::abs(s0), bound);
    if (s0 > 0) saw_positive = true;
    if (s0 < 0) saw_negative = true;
  }
  EXPECT_TRUE(saw_positive);
  EXPECT_TRUE(saw_negative);
}

}  // namespace
}  // namespace rlwe
