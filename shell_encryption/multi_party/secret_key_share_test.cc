// Copyright 2025 Google LLC
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//      http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

#include "shell_encryption/multi_party/secret_key_share.h"

#include <cmath>
#include <memory>
#include <utility>
#include <vector>

#include <gmock/gmock.h>
#include <gtest/gtest.h>
#include "absl/log/check.h"
#include "absl/numeric/int128.h"
#include "absl/status/status.h"
#include "absl/status/statusor.h"
#include "shell_encryption/int256.h"
#include "shell_encryption/multi_party/testing/parameters.h"
#include "shell_encryption/rns/crt_interpolation.h"
#include "shell_encryption/rns/rns_context.h"
#include "shell_encryption/rns/rns_modulus.h"
#include "shell_encryption/rns/rns_polynomial.h"
#include "shell_encryption/sampler/discrete_gaussian.h"
#include "shell_encryption/status_macros.h"
#include "shell_encryption/testing/status_matchers.h"
#include "shell_encryption/testing/status_testing.h"
#include "shell_encryption/testing/testing_prng.h"

namespace rlwe {
namespace multi_party {
namespace {

using Prng = ::rlwe::testing::TestingPrng;
using ::rlwe::testing::StatusIs;
using ::testing::HasSubstr;
using testing::ModularInt32;
using testing::ModularInt64;

constexpr double kSBase = 10;
constexpr double kSFlood = 10;

template <typename ModularInt>
class SecretKeyShareTest : public ::testing::Test {
 protected:
  void SetUp() override {
    testing::MpaheParameters<ModularInt> params =
        testing::GetMultiPartyParameters<ModularInt>();

    auto rns_context = RnsContext<ModularInt>::CreateForBfv(
        params.log_n, params.qs, params.ps, params.t);
    CHECK(rns_context.ok());
    rns_context_ = std::make_unique<const RnsContext<ModularInt>>(
        std::move(rns_context.value()));
    moduli_ = rns_context_->MainPrimeModuli();

    prng_ = std::make_unique<Prng>(0);
  }

  std::unique_ptr<const RnsContext<ModularInt>> rns_context_;
  std::vector<const PrimeModulus<ModularInt>*> moduli_;
  std::unique_ptr<Prng> prng_;
};

TYPED_TEST_SUITE(SecretKeyShareTest, testing::ModularIntTypesForMultiParty);

class SecretKeyShareNegativeTest : public SecretKeyShareTest<ModularInt32> {};

TEST_F(SecretKeyShareNegativeTest, SampleFailsIfRnsContextIsNull) {
  EXPECT_THAT(SecretKeyShare<ModularInt32>::Sample(/*rns_context=*/nullptr,
                                                   this->prng_.get()),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`rns_context` must not be null")));
}

TEST_F(SecretKeyShareNegativeTest, SampleFailsIfPrngIsNull) {
  EXPECT_THAT(SecretKeyShare<ModularInt32>::Sample(this->rns_context_.get(),
                                                   /*prng=*/nullptr),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`prng` must not be null")));
}

TEST_F(SecretKeyShareNegativeTest, PartialDecryptFailsIfGaussianSamplerIsNull) {
  ASSERT_OK_AND_ASSIGN(auto secret_key_share,
                       SecretKeyShare<ModularInt32>::Sample(
                           this->rns_context_.get(), this->prng_.get()));
  ASSERT_OK_AND_ASSIGN(auto ct, RnsPolynomial<ModularInt32>::CreateZero(
                                    this->rns_context_->LogN(), this->moduli_));
  EXPECT_THAT(secret_key_share.PartialDecrypt(
                  ct, kSFlood, /*dg_sampler=*/nullptr, this->prng_.get(), /*error_flood=*/nullptr,
                  /*wraparound=*/nullptr),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`dg_sampler` must not be null")));
}

TEST_F(SecretKeyShareNegativeTest, PartialDecryptFailsIfPrngIsNull) {
  ASSERT_OK_AND_ASSIGN(auto secret_key_share,
                       SecretKeyShare<ModularInt32>::Sample(
                           this->rns_context_.get(), this->prng_.get()));
  ASSERT_OK_AND_ASSIGN(auto ct, RnsPolynomial<ModularInt32>::CreateZero(
                                    this->rns_context_->LogN(), this->moduli_));
  ASSERT_OK_AND_ASSIGN(
      auto dg_sampler,
      DiscreteGaussianSampler<ModularInt32::Int>::Create(kSBase));
  EXPECT_THAT(
      secret_key_share.PartialDecrypt(ct, kSFlood, dg_sampler.get(),
                                      /*prng=*/nullptr, /*error_flood=*/nullptr,
                                      /*wraparound=*/nullptr),
      StatusIs(absl::StatusCode::kInvalidArgument,
               HasSubstr("`prng` must not be null")));
}

TYPED_TEST(SecretKeyShareTest, SampleSuccess) {
  ASSERT_OK_AND_ASSIGN(auto secret_key_share,
                       SecretKeyShare<TypeParam>::Sample(
                           this->rns_context_.get(), this->prng_.get()));
  EXPECT_EQ(secret_key_share.LogN(), this->rns_context_->LogN());
  EXPECT_EQ(secret_key_share.NumCoeffs(), 1 << this->rns_context_->LogN());
  EXPECT_EQ(secret_key_share.NumModuli(),
            this->rns_context_->NumMainPrimeModuli());

  const RnsPolynomial<TypeParam>& s = secret_key_share.Key();
  EXPECT_EQ(s.NumCoeffs(), 1 << this->rns_context_->LogN());
  EXPECT_EQ(s.NumModuli(), this->rns_context_->NumMainPrimeModuli());
}

TEST(SecretKeyShareWideFloodingTest, PartialDecryptSupportsUint128Sampler) {
  constexpr int kLogN = 12;
  constexpr double kWideSFlood = 4.81659e+19;
  const std::vector<ModularInt64::Int> kModuli = {281474976546817ULL,
                                                  281474975662081ULL};
  constexpr ModularInt64::Int kPlaintextModulus = 262145ULL;

  ASSERT_OK_AND_ASSIGN(
      auto rns_context,
      RnsContext<ModularInt64>::CreateForBfv(kLogN, kModuli, /*ps=*/{},
                                             kPlaintextModulus));
  std::vector<const PrimeModulus<ModularInt64>*> moduli =
      rns_context.MainPrimeModuli();
  Prng prng(0);
  ASSERT_OK_AND_ASSIGN(auto secret_key_share,
                       SecretKeyShare<ModularInt64>::Sample(&rns_context,
                                                            &prng));
  ASSERT_OK_AND_ASSIGN(
      auto ct_a,
      RnsPolynomial<ModularInt64>::SampleUniform(kLogN, &prng, moduli));

  ASSERT_OK_AND_ASSIGN(
      auto dg_sampler64,
      DiscreteGaussianSampler<ModularInt64::Int>::Create(kSBase));
  EXPECT_THAT(secret_key_share.PartialDecrypt(
                  ct_a, kWideSFlood, dg_sampler64.get(), &prng,
                  /*error_flood=*/nullptr, /*wrap_around=*/nullptr),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("exceeds the representable range")));

  ASSERT_OK_AND_ASSIGN(
      auto dg_sampler128,
      DiscreteGaussianSampler<absl::uint128>::Create(kSBase));
  RnsPolynomial<ModularInt64> error_flood =
      RnsPolynomial<ModularInt64>::CreateEmpty();
  RnsPolynomial<ModularInt64> wrap_around =
      RnsPolynomial<ModularInt64>::CreateEmpty();
  ASSERT_OK_AND_ASSIGN(
      auto pd, secret_key_share.PartialDecrypt(ct_a, kWideSFlood,
                                               dg_sampler128.get(), &prng,
                                               &error_flood, &wrap_around));
  EXPECT_TRUE(pd.IsNttForm());
  EXPECT_FALSE(error_flood.IsNttForm());
  EXPECT_FALSE(wrap_around.IsNttForm());
  EXPECT_EQ(pd.NumCoeffs(), 1 << kLogN);
  EXPECT_EQ(error_flood.NumCoeffs(), 1 << kLogN);
  EXPECT_EQ(wrap_around.NumCoeffs(), 1 << kLogN);

  // Verify algebraic consistency: pd == ct_a * s + error_flood in
  // Z_Q[X]/(X^N + 1).
  RnsPolynomial<ModularInt64> error_flood_ntt = error_flood;
  ASSERT_OK(error_flood_ntt.ConvertToNttForm(moduli));
  ASSERT_OK_AND_ASSIGN(RnsPolynomial<ModularInt64> expected_pd,
                       ct_a.Mul(secret_key_share.Key(), moduli));
  ASSERT_OK(expected_pd.AddInPlace(error_flood_ntt, moduli));
  EXPECT_EQ(pd, expected_pd);

  // Verify `wrap_around` is non-zero and satisfies
  // pd = ct_a * s + error_flood + wrap_around * (X^N + 1) in Z_Q[X]
  // by lifting into the ambient ring Z_Q[X]/(X^{2N} + 1).
  ASSERT_OK_AND_ASSIGN(
      auto zero_coeff,
      RnsPolynomial<ModularInt64>::CreateZero(kLogN, moduli, /*is_ntt=*/false));
  EXPECT_NE(wrap_around, zero_coeff);

  ASSERT_OK_AND_ASSIGN(
      auto ambient_rns_context,
      RnsContext<ModularInt64>::Create(kLogN + 1, kModuli, /*ps=*/{},
                                       /*plaintext_modulus=*/2));
  std::vector<const PrimeModulus<ModularInt64>*> ambient_moduli =
      ambient_rns_context.MainPrimeModuli();
  int n = 1 << kLogN;
  int m = 1 << (kLogN + 1);
  auto lift_to_ambient = [&](RnsPolynomial<ModularInt64> poly)
      -> absl::StatusOr<RnsPolynomial<ModularInt64>> {
    if (poly.IsNttForm()) {
      RLWE_RETURN_IF_ERROR(poly.ConvertToCoeffForm(moduli));
    }
    std::vector<std::vector<ModularInt64>> coeffs = poly.Coeffs();
    for (int i = 0; i < poly.NumModuli(); ++i) {
      coeffs[i].resize(m, ModularInt64::ImportZero(moduli[i]->ModParams()));
    }
    RLWE_ASSIGN_OR_RETURN(
        auto lifted,
        RnsPolynomial<ModularInt64>::Create(std::move(coeffs),
                                            /*is_ntt=*/false));
    RLWE_RETURN_IF_ERROR(lifted.ConvertToNttForm(ambient_moduli));
    return lifted;
  };
  ASSERT_OK_AND_ASSIGN(auto amb_ct_a, lift_to_ambient(ct_a));
  ASSERT_OK_AND_ASSIGN(auto amb_s, lift_to_ambient(secret_key_share.Key()));
  ASSERT_OK_AND_ASSIGN(auto amb_error_flood, lift_to_ambient(error_flood));
  ASSERT_OK_AND_ASSIGN(auto amb_wrap_around, lift_to_ambient(wrap_around));
  ASSERT_OK_AND_ASSIGN(auto amb_pd, lift_to_ambient(pd));

  std::vector<std::vector<ModularInt64>> f_coeffs(ambient_moduli.size());
  for (int i = 0; i < ambient_moduli.size(); ++i) {
    auto mod_params_qi = ambient_moduli[i]->ModParams();
    f_coeffs[i].resize(m, ModularInt64::ImportZero(mod_params_qi));
    f_coeffs[i][0] = ModularInt64::ImportOne(mod_params_qi);
    f_coeffs[i][n] = ModularInt64::ImportOne(mod_params_qi);
  }
  ASSERT_OK_AND_ASSIGN(
      auto amb_f,
      RnsPolynomial<ModularInt64>::Create(std::move(f_coeffs),
                                          /*is_ntt=*/false));
  ASSERT_OK(amb_f.ConvertToNttForm(ambient_moduli));

  ASSERT_OK_AND_ASSIGN(auto rhs, amb_ct_a.Mul(amb_s, ambient_moduli));
  ASSERT_OK(rhs.AddInPlace(amb_error_flood, ambient_moduli));
  ASSERT_OK(rhs.FusedMulAddInPlace(amb_wrap_around, amb_f, ambient_moduli));
  ASSERT_OK(rhs.ConvertToCoeffForm(ambient_moduli));
  ASSERT_OK(amb_pd.ConvertToCoeffForm(ambient_moduli));
  EXPECT_EQ(amb_pd, rhs);

  // Verify CRT-reconstructed `error_flood` coefficients exceed 2^63 while
  // staying within the Gaussian tail bound.
  std::vector<uint256> modulus_hats =
      RnsModulusComplements<ModularInt64, uint256>(moduli);
  ASSERT_OK_AND_ASSIGN(
      std::vector<ModularInt64> modulus_hat_invs,
      rns_context.MainPrimeModulusCrtFactors(moduli.size() - 1));
  ASSERT_OK_AND_ASSIGN(
      std::vector<uint256> coeffs_q,
      (CrtInterpolation<ModularInt64, uint256>(
          error_flood.Coeffs(), moduli, modulus_hats, modulus_hat_invs)));
  uint256 q = uint256(kModuli[0]) * uint256(kModuli[1]);
  uint256 q_half = q >> 1;
  double max_abs = 0.0;
  const double expected_bound =
      DiscreteGaussianSampler<absl::uint128>::kTailBoundMultiplier *
      kWideSFlood;
  for (const uint256& coeff : coeffs_q) {
    double abs_val = coeff > q_half
                         ? static_cast<double>(
                               static_cast<absl::uint128>(q - coeff))
                         : static_cast<double>(
                               static_cast<absl::uint128>(coeff));
    EXPECT_LT(abs_val, expected_bound);
    if (abs_val > max_abs) {
      max_abs = abs_val;
    }
  }
  EXPECT_GT(max_abs, std::exp2(63));
}

}  // namespace
}  // namespace multi_party
}  // namespace rlwe
