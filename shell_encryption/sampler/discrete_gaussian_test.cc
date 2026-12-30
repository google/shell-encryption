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

#include <cmath>
#include <limits>
#include <memory>
#include <vector>

#include <gmock/gmock.h>
#include <gtest/gtest.h>
#include "absl/numeric/int128.h"
#include "absl/status/status.h"
#include "shell_encryption/integral_types.h"
#include "shell_encryption/testing/status_matchers.h"
#include "shell_encryption/testing/status_testing.h"
#include "shell_encryption/testing/testing_prng.h"

namespace rlwe {
namespace {

using ::testing::HasSubstr;
using testing::StatusIs;
#ifdef ABSL_HAVE_INTRINSIC_INT128
using TestTypes = ::testing::Types<Uint64, absl::uint128, unsigned __int128>;
using AllIntegerTypes =
    ::testing::Types<Uint16, Uint32, Uint64, absl::uint128, unsigned __int128>;
#else
using TestTypes = ::testing::Types<Uint64, absl::uint128>;
using AllIntegerTypes = ::testing::Types<Uint16, Uint32, Uint64, absl::uint128>;
#endif

// Gaussian parameter of the base sampler.
constexpr double kBaseS = 12.8;

TEST(DiscreteGaussianSampler, CreateGenericFailsIfSBaseIsTooSmall) {
  // The Gaussian parameter of the base sampler, `s_base`, must be at least
  // sqrt(2) * kSmoothParameter, or about 7.55.
  EXPECT_THAT(DiscreteGaussianSampler<Uint64>::CreateGeneric(/*s_base=*/-1),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`s_base` must be at least")));
  EXPECT_THAT(DiscreteGaussianSampler<Uint64>::CreateGeneric(/*s_base=*/0),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`s_base` must be at least")));
  EXPECT_THAT(DiscreteGaussianSampler<Uint64>::CreateGeneric(/*s_base=*/3),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`s_base` must be at least")));
}

TEST(DiscreteGaussianSampler, SampleWithIterationsFailsIfSIsTooSmall) {
  ASSERT_OK_AND_ASSIGN(auto sampler,
                       DiscreteGaussianSampler<Uint64>::CreateGeneric(
                           /*s_base=*/kBaseS));
  constexpr int num_iterations = 0;
  auto prng = testing::TestingPrng(0);
  EXPECT_THAT(
      sampler->SampleWithIterations(/*s=*/kBaseS / 2.0, num_iterations, prng),
      StatusIs(absl::StatusCode::kInvalidArgument,
               HasSubstr("`s` must be at least the base s")));
}

TEST(DiscreteGaussianSampler,
     SampleWithIterationsFailsIfNumIterationsIsNegative) {
  ASSERT_OK_AND_ASSIGN(auto sampler,
                       DiscreteGaussianSampler<Uint64>::CreateGeneric(
                           /*s_base=*/kBaseS));
  auto prng = testing::TestingPrng(0);
  EXPECT_THAT(sampler->SampleWithIterations(/*s=*/kBaseS,
                                            /*num_iterations=*/-1, prng),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`num_iterations` must be non-negative")));
}

TEST(DiscreteGaussianSampler, NumIterationsFailsIfSIsTooSmall) {
  ASSERT_OK_AND_ASSIGN(auto sampler,
                       DiscreteGaussianSampler<Uint64>::CreateGeneric(
                           /*s_base=*/kBaseS));
  EXPECT_THAT(sampler->NumIterations(/*s=*/kBaseS / 2.0),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`s` must be at least the base s")));
}

TEST(DiscreteGaussianSampler, MaxStandardDeviationMatchesIntegerWidth) {
  EXPECT_EQ(DiscreteGaussianSampler<Uint16>::MaxStandardDeviation(),
            std::ldexp(1.0, 12));
  EXPECT_EQ(DiscreteGaussianSampler<Uint32>::MaxStandardDeviation(),
            std::ldexp(1.0, 28));
  EXPECT_EQ(DiscreteGaussianSampler<Uint64>::MaxStandardDeviation(),
            std::ldexp(1.0, 60));
  EXPECT_EQ(DiscreteGaussianSampler<absl::uint128>::MaxStandardDeviation(),
            std::ldexp(1.0, 124));
}

template <typename Integer>
class DiscreteGaussianSamplerAllWidthsTest : public ::testing::Test {};
TYPED_TEST_SUITE(DiscreteGaussianSamplerAllWidthsTest, AllIntegerTypes);

TYPED_TEST(DiscreteGaussianSamplerAllWidthsTest,
           RejectsNonFiniteAndOutOfRangeStandardDeviation) {
  using DGSampler = DiscreteGaussianSampler<TypeParam>;
  ASSERT_OK_AND_ASSIGN(auto sampler, DGSampler::CreateGeneric(kBaseS));
  testing::TestingPrng prng(0);
  for (double s : {std::numeric_limits<double>::quiet_NaN(),
                   std::numeric_limits<double>::infinity(),
                   -std::numeric_limits<double>::infinity(), -1.0}) {
    SCOPED_TRACE(s);
    EXPECT_THAT(sampler->NumIterations(s),
                StatusIs(absl::StatusCode::kInvalidArgument));
    EXPECT_THAT(sampler->SampleWithIterations(s, /*num_iterations=*/0, prng),
                StatusIs(absl::StatusCode::kInvalidArgument));
  }
  // 32 * max_s = 2^(8 * sizeof(TypeParam) + 1) also exceeds the full unsigned
  // width of TypeParam.
  const double max_s = DGSampler::MaxStandardDeviation();
  for (double s : {max_s, 32.0 * max_s}) {
    SCOPED_TRACE(s);
    EXPECT_THAT(sampler->NumIterations(s),
                StatusIs(absl::StatusCode::kInvalidArgument,
                         HasSubstr("MaxStandardDeviation")));
    EXPECT_THAT(sampler->Sample(s, prng),
                StatusIs(absl::StatusCode::kInvalidArgument,
                         HasSubstr("MaxStandardDeviation")));
    EXPECT_THAT(sampler->SampleWithIterations(s, /*num_iterations=*/0, prng),
                StatusIs(absl::StatusCode::kInvalidArgument,
                         HasSubstr("MaxStandardDeviation")));
  }
}

TEST(DiscreteGaussianSampler, RejectsEffectiveStandardDeviationOvershoot) {
  testing::TestingPrng prng(0);

  // Uint16 (max = 4096, s_base = 12.8, s_3 ~= 259.18):
  // s = 3852 -> z = 11, s_actual ~= 3852.99 < 4096 (accepted).
  // s = 3853 -> z = 12, s_actual ~= 4219.15 >= 4096 (rejected).
  ASSERT_OK_AND_ASSIGN(auto u16_sampler,
                       DiscreteGaussianSampler<Uint16>::CreateGeneric(kBaseS));
  ASSERT_OK_AND_ASSIGN(int u16_iters, u16_sampler->NumIterations(3852.0));
  EXPECT_EQ(u16_iters, 3);
  EXPECT_OK(u16_sampler->Sample(3852.0, prng));
  EXPECT_OK(u16_sampler->SampleWithIterations(3852.0, 3, prng));
  EXPECT_THAT(u16_sampler->NumIterations(3853.0),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("Effective standard deviation")));
  EXPECT_THAT(u16_sampler->Sample(3853.0, prng),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("Effective standard deviation")));
  EXPECT_THAT(u16_sampler->SampleWithIterations(3853.0, 3, prng),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("Effective standard deviation")));
  // Oversized num_iterations makes s_i > sqrt(2) * s so z = NaN; rejected
  // before casting z to Integer.
  EXPECT_THAT(
      u16_sampler->SampleWithIterations(kBaseS, /*num_iterations=*/2, prng),
      StatusIs(absl::StatusCode::kInvalidArgument));

  // absl::uint128 (max = 2^124 ~= 2.13e37, s_base = 1024, s_4 ~= 1.684e37):
  // s = 1.7e37 < 2^124 overshoots to sqrt(5) * s_4 ~= 3.77e37 >= 2^124.
  ASSERT_OK_AND_ASSIGN(
      auto u128_sampler,
      DiscreteGaussianSampler<absl::uint128>::CreateGeneric(1024.0));
  EXPECT_OK(u128_sampler->NumIterations(std::ldexp(1.0, 123)));
  EXPECT_THAT(u128_sampler->NumIterations(1.7e37),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("Effective standard deviation")));
  EXPECT_THAT(u128_sampler->SampleWithIterations(1.7e37, 4, prng),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("Effective standard deviation")));
}

template <typename Integer>
class DiscreteGaussianSamplerTest : public ::testing::Test {};
TYPED_TEST_SUITE(DiscreteGaussianSamplerTest, TestTypes);

// Checks that the generated samples have bounded magnitude.
TYPED_TEST(DiscreteGaussianSamplerTest, SampleHasBoundedSize) {
  using DGSampler = DiscreteGaussianSampler<TypeParam>;
  constexpr int num_samples = 1024;
  testing::TestingPrng prng(0);
  ASSERT_OK_AND_ASSIGN(auto sampler, DGSampler::CreateGeneric(kBaseS));

  std::vector<double> gaussian_parameters = {kBaseS, 2 * kBaseS};
  if (sizeof(TypeParam) > 2) {
    gaussian_parameters.push_back(std::exp2(10));
  }

  for (double s : gaussian_parameters) {
    TypeParam expected_bound =
        static_cast<TypeParam>(std::ceil(DGSampler::kTailBoundMultiplier * s));
    for (int i = 0; i < num_samples; ++i) {
      ASSERT_OK_AND_ASSIGN(TypeParam x, sampler->Sample(s, prng));
      bool is_negative = x > DGSampler::kNegativeThreshold;
      if (is_negative) {
        EXPECT_LT(-x, expected_bound);
      } else {
        EXPECT_LT(x, expected_bound);
      }
    }
  }
}

// Checks that the sampler supports a fixed small standard deviation.
TYPED_TEST(DiscreteGaussianSamplerTest, SampleFromBaseGaussian) {
  using DGSampler = DiscreteGaussianSampler<TypeParam>;
  constexpr int num_samples = 10000;

  testing::TestingPrng prng(0);
  ASSERT_OK_AND_ASSIGN(auto sampler, DGSampler::Create(kBaseS));

  TypeParam expected_bound = static_cast<TypeParam>(
      std::ceil(DGSampler::kTailBoundMultiplier * kBaseS));
  for (int i = 0; i < num_samples; ++i) {
    ASSERT_OK_AND_ASSIGN(TypeParam x, sampler->Sample(prng));
    bool is_negative = x > DGSampler::kNegativeThreshold;
    if (is_negative) {
      EXPECT_LT(-x, expected_bound);
    } else {
      EXPECT_LT(x, expected_bound);
    }
  }
}

// Checks that the sampler supports very large standard deviation.
TYPED_TEST(DiscreteGaussianSamplerTest, LargeStandardDeviation) {
  using DGSampler = DiscreteGaussianSampler<TypeParam>;
  constexpr int num_samples = 1024;

  if (sizeof(TypeParam) < 8) {
    GTEST_SKIP() << "Integer type must be at least 64 bits for large s";
  }

  // Use a larger base Gaussian parameter to speed up the sampling process.
  double s_base = 64 / std::sqrt(2 * M_PI);
  testing::TestingPrng prng(0);
  ASSERT_OK_AND_ASSIGN(auto sampler, DGSampler::CreateGeneric(s_base));

  std::vector<double> gaussian_parameters = {std::exp2(30), std::exp2(50)};
  for (double s : gaussian_parameters) {
    TypeParam expected_bound =
        static_cast<TypeParam>(std::ceil(DGSampler::kTailBoundMultiplier * s));
    for (int i = 0; i < num_samples; ++i) {
      ASSERT_OK_AND_ASSIGN(TypeParam x, sampler->Sample(s, prng));
      bool is_negative = x > DGSampler::kNegativeThreshold;
      if (is_negative) {
        EXPECT_LT(-x, expected_bound);
      } else {
        EXPECT_LT(x, expected_bound);
      }
    }
  }
}

}  // namespace
}  // namespace rlwe
