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
#else
using TestTypes = ::testing::Types<Uint64, absl::uint128>;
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

TEST(DiscreteGaussianSampler, FailsIfSExceedsIntegerWidth) {
  ASSERT_OK_AND_ASSIGN(
      auto sampler64,
      DiscreteGaussianSampler<Uint64>::CreateGeneric(/*s_base=*/kBaseS));
  auto prng = testing::TestingPrng(0);
  constexpr double kWideS = 4.81659e+19;
  const double kBoundaryS =
      static_cast<double>(DiscreteGaussianSampler<Uint64>::kNegativeThreshold) /
      DiscreteGaussianSampler<Uint64>::kTailBoundMultiplier;

  for (double s : {kWideS, kBoundaryS, std::numeric_limits<double>::infinity(),
                   std::numeric_limits<double>::quiet_NaN()}) {
    EXPECT_THAT(sampler64->NumIterations(s),
                StatusIs(absl::StatusCode::kInvalidArgument,
                         HasSubstr("exceeds the representable range")));
    EXPECT_THAT(sampler64->Sample(s, prng),
                StatusIs(absl::StatusCode::kInvalidArgument,
                         HasSubstr("exceeds the representable range")));
    EXPECT_THAT(sampler64->SampleWithIterations(s, /*num_iterations=*/6, prng),
                StatusIs(absl::StatusCode::kInvalidArgument,
                         HasSubstr("exceeds the representable range")));
  }

  // An iteration count whose intermediate convolution width exceeds the
  // representable range of Uint64 must also be rejected.
  EXPECT_THAT(
      sampler64->SampleWithIterations(/*s=*/std::exp2(50), /*num_iterations=*/8,
                                      prng),
      StatusIs(absl::StatusCode::kInvalidArgument,
               HasSubstr("exceeds the representable range")));
  EXPECT_THAT(
      sampler64->SampleWithIterations(/*s=*/std::exp2(50),
                                      /*num_iterations=*/35, prng),
      StatusIs(absl::StatusCode::kInvalidArgument,
               HasSubstr("maximum supported iteration count")));

  // Also verify narrower integer widths enforce their representable threshold.
  ASSERT_OK_AND_ASSIGN(
      auto sampler32,
      DiscreteGaussianSampler<Uint32>::CreateGeneric(/*s_base=*/kBaseS));
  EXPECT_THAT(sampler32->NumIterations(/*s=*/1.0e+10),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("exceeds the representable range")));
}

TEST(DiscreteGaussianSampler, CreateFailsForInvalidOrOutOfRangeS) {
  for (double s : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN(),
                   std::numeric_limits<double>::infinity()}) {
    EXPECT_THAT(DiscreteGaussianSampler<Uint64>::Create(s),
                StatusIs(absl::StatusCode::kInvalidArgument,
                         HasSubstr("must be positive and finite")));
  }
  // Base cutoff exceeds Uint16 kNegativeThreshold (32767).
  EXPECT_THAT(DiscreteGaussianSampler<Uint16>::Create(/*s=*/5000.0),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("exceeds the representable range")));
  // Base cutoff exceeds INT_MAX / 2 even though it fits in Uint64.
  EXPECT_THAT(DiscreteGaussianSampler<Uint64>::Create(/*s=*/2.0e+8),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("exceeds the representable range")));
}

TEST(DiscreteGaussianSampler, FailsIfPostCeilingSActualExceedsIntegerWidth) {
  auto prng = testing::TestingPrng(0);
  // For Uint32 with s_base = 452.6, s_2 ~= 2.62795e+8. Requesting
  // s = 2.62797e+8 passes 8 * s <= kNegativeThreshold, but t > 1 rounds z up
  // to 2 so s_actual = sqrt(5) * s_2 exceeds kNegativeThreshold / 8.
  ASSERT_OK_AND_ASSIGN(
      auto sampler32,
      DiscreteGaussianSampler<Uint32>::CreateGeneric(/*s_base=*/452.6));
  constexpr double kBoundaryS32 = 2.62797e+8;
  EXPECT_THAT(sampler32->NumIterations(kBoundaryS32),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("exceeds the representable range")));
  EXPECT_THAT(sampler32->SampleWithIterations(kBoundaryS32,
                                              /*num_iterations=*/2, prng),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("exceeds the representable range")));

  // Same post-ceiling overflow window for Uint16 at num_iterations == 0:
  // s_base = 2000.0, s = 3000.0 passes 8 * s <= 32767, but z = 2 yields
  // s_actual = 2000 * sqrt(5) ~= 4472.14 whose 8 * s_actual exceeds 32767.
  ASSERT_OK_AND_ASSIGN(
      auto sampler16,
      DiscreteGaussianSampler<Uint16>::CreateGeneric(/*s_base=*/2000.0));
  constexpr double kBoundaryS16 = 3000.0;
  EXPECT_THAT(sampler16->NumIterations(kBoundaryS16),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("exceeds the representable range")));
  EXPECT_THAT(sampler16->SampleWithIterations(kBoundaryS16,
                                              /*num_iterations=*/0, prng),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("exceeds the representable range")));

  // Same post-ceiling overflow window for absl::uint128.
  ASSERT_OK_AND_ASSIGN(
      auto sampler128,
      DiscreteGaussianSampler<absl::uint128>::CreateGeneric(/*s_base=*/77.2));
  constexpr double kBoundaryS128 = 2.12271e+37;
  EXPECT_THAT(sampler128->NumIterations(kBoundaryS128),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("exceeds the representable range")));
  EXPECT_THAT(sampler128->SampleWithIterations(kBoundaryS128,
                                               /*num_iterations=*/5, prng),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("exceeds the representable range")));
}

TEST(DiscreteGaussianSampler,
     FailsIfSmallBaseUsedForGenericConvolutionOrNumIterationsTooLarge) {
  auto prng = testing::TestingPrng(0);
  ASSERT_OK_AND_ASSIGN(auto small_base,
                       DiscreteGaussianSampler<Uint64>::Create(/*s=*/3.0));
  // Sampling at exact s == s_base uses the base sampler (0 iterations).
  ASSERT_OK_AND_ASSIGN(int base_iters, small_base->NumIterations(/*s=*/3.0));
  EXPECT_EQ(base_iters, 0);
  EXPECT_OK(small_base->Sample(/*s=*/3.0, prng));
  // Generic convolution with s_base < sqrt(2) * kSmoothingParameter must fail
  // in both NumIterations and SampleWithIterations (including i == 0 and large
  // i).
  EXPECT_THAT(small_base->NumIterations(/*s=*/100.0),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`s_base` is too small")));
  EXPECT_THAT(
      small_base->SampleWithIterations(/*s=*/100.0, /*num_iterations=*/0, prng),
      StatusIs(absl::StatusCode::kInvalidArgument,
               HasSubstr("`s_base` is too small")));
  EXPECT_THAT(
      small_base->SampleWithIterations(/*s=*/100.0, /*num_iterations=*/1, prng),
      StatusIs(absl::StatusCode::kInvalidArgument,
               HasSubstr("`s_base` is too small")));
  EXPECT_THAT(small_base->SampleWithIterations(/*s=*/100.0,
                                               /*num_iterations=*/29, prng),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`s_base` is too small")));

  // Passing a num_iterations whose s_i > s must fail with t < 1.0, and passing
  // a num_iterations whose s_{i+1} <= s must fail to preserve smoothing.
  ASSERT_OK_AND_ASSIGN(
      auto sampler64,
      DiscreteGaussianSampler<Uint64>::CreateGeneric(/*s_base=*/kBaseS));
  EXPECT_THAT(sampler64->SampleWithIterations(/*s=*/kBaseS,
                                              /*num_iterations=*/1, prng),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`num_iterations` is too large")));
  EXPECT_THAT(sampler64->SampleWithIterations(/*s=*/1.0e6,
                                              /*num_iterations=*/1, prng),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`num_iterations` is too small")));
  const double s_1 = kBaseS * std::hypot(1.0, 1.0);
  EXPECT_THAT(sampler64->SampleWithIterations(s_1, /*num_iterations=*/0, prng),
              StatusIs(absl::StatusCode::kInvalidArgument,
                       HasSubstr("`num_iterations` is too small")));
}

TEST(DiscreteGaussianSampler, ZeroIterationsConvolvesWhenSExceedsBase) {
  using DGSampler = DiscreteGaussianSampler<Uint64>;
  // With s_base = 64.0, s_1 = 64 * sqrt(113) ~= 680.33, so s = 500.0 uses
  // num_iterations = 0 with final multipliers w = 7, w - 1 = 6 (actual std dev
  // 64 * sqrt(85) ~= 590.05) rather than collapsing to the base sampler.
  constexpr double kLargeBaseS = 64.0;
  constexpr double kTargetS = 500.0;
  constexpr int kNumSamples = 4096;

  testing::TestingPrng prng(0);
  ASSERT_OK_AND_ASSIGN(auto sampler, DGSampler::CreateGeneric(kLargeBaseS));
  ASSERT_OK_AND_ASSIGN(int num_iterations, sampler->NumIterations(kTargetS));
  ASSERT_EQ(num_iterations, 0);

  double sum = 0.0;
  double sum_sq = 0.0;
  for (int i = 0; i < kNumSamples; ++i) {
    ASSERT_OK_AND_ASSIGN(Uint64 x, sampler->Sample(kTargetS, prng));
    double signed_val = x > DGSampler::kNegativeThreshold
                            ? -static_cast<double>(-x)
                            : static_cast<double>(x);
    sum += signed_val;
    sum_sq += signed_val * signed_val;
  }

  double mean = sum / kNumSamples;
  double std_dev = std::sqrt(sum_sq / kNumSamples - mean * mean);
  const double expected_std_dev = kLargeBaseS * std::hypot(7.0, 6.0);

  EXPECT_LT(std::abs(mean), 0.15 * expected_std_dev);
  EXPECT_GT(std_dev, 0.9 * expected_std_dev);
  EXPECT_LT(std_dev, 1.1 * expected_std_dev);
}

TEST(DiscreteGaussianSampler, CreateAndSampleSmallS) {
  using DGSampler = DiscreteGaussianSampler<Uint64>;
  testing::TestingPrng prng(0);

  // s = 0.1 has continuous approximation sqrt(2 * pi) * s ~= 0.25 < 1; exact
  // discrete normalization must avoid Uint64 cast overflow / UB.
  ASSERT_OK_AND_ASSIGN(auto sampler_tiny, DGSampler::Create(/*s=*/0.1));
  for (int i = 0; i < 1024; ++i) {
    ASSERT_OK_AND_ASSIGN(Uint64 x, sampler_tiny->Sample(prng));
    Uint64 abs_x = x > DGSampler::kNegativeThreshold ? -x : x;
    EXPECT_LE(abs_x, static_cast<Uint64>(DGSampler::kTailBoundMultiplier));
  }

  // s = 0.3 previously exceeded 1.0 in cdf[center], truncating all positive
  // outcomes. Exact normalization must produce symmetric positive and negative
  // samples.
  ASSERT_OK_AND_ASSIGN(auto sampler_03, DGSampler::Create(/*s=*/0.3));
  int pos_03 = 0;
  int neg_03 = 0;
  for (int i = 0; i < 20000; ++i) {
    ASSERT_OK_AND_ASSIGN(Uint64 x, sampler_03->Sample(prng));
    if (x > DGSampler::kNegativeThreshold) {
      ++neg_03;
    } else if (x > 0) {
      ++pos_03;
    }
  }
  EXPECT_GT(pos_03, 0);
  EXPECT_GT(neg_03, 0);

  // s = 0.5 previously truncated the positive tail; verify symmetric zero-mean
  // sampling matching the discrete standard deviation (~0.464).
  ASSERT_OK_AND_ASSIGN(auto sampler_05, DGSampler::Create(/*s=*/0.5));
  constexpr int kNumSamples = 20000;
  double sum = 0.0;
  double sum_sq = 0.0;
  int pos_05 = 0;
  int neg_05 = 0;
  for (int i = 0; i < kNumSamples; ++i) {
    ASSERT_OK_AND_ASSIGN(Uint64 x, sampler_05->Sample(prng));
    double signed_val = 0.0;
    if (x > DGSampler::kNegativeThreshold) {
      signed_val = -static_cast<double>(-x);
      ++neg_05;
    } else {
      signed_val = static_cast<double>(x);
      if (x > 0) {
        ++pos_05;
      }
    }
    sum += signed_val;
    sum_sq += signed_val * signed_val;
  }
  double mean = sum / kNumSamples;
  double std_dev = std::sqrt(sum_sq / kNumSamples - mean * mean);
  EXPECT_GT(pos_05, 0);
  EXPECT_GT(neg_05, 0);
  EXPECT_LT(std::abs(mean), 0.02);
  EXPECT_GT(std_dev, 0.40);
  EXPECT_LT(std_dev, 0.52);
}

TEST(DiscreteGaussianSampler, Uint128HighMultiplierPreservesParity) {
  // With s_base = 64.0, s = 2^112 triggers z >= 2^53 in SampleWithIterations
  // and s = 2^115 triggers z >= 2^53 inside SampleIIterative. Integer
  // subtraction w - 1 must keep gcd(w, w - 1) = 1 so outputs cover both even
  // and odd integers instead of collapsing onto multiples of w.
  using DGSampler = DiscreteGaussianSampler<absl::uint128>;
  testing::TestingPrng prng(0);
  ASSERT_OK_AND_ASSIGN(auto sampler, DGSampler::CreateGeneric(/*s_base=*/64.0));

  for (double s : {std::exp2(112), std::exp2(115)}) {
    int num_even = 0;
    int num_odd = 0;
    for (int i = 0; i < 64; ++i) {
      ASSERT_OK_AND_ASSIGN(absl::uint128 x, sampler->Sample(s, prng));
      if ((x & absl::uint128{1}) == 0) {
        ++num_even;
      } else {
        ++num_odd;
      }
    }
    EXPECT_GT(num_even, 0) << "for s = " << s;
    EXPECT_GT(num_odd, 0) << "for s = " << s;
  }
}

TEST(DiscreteGaussianSampler, WideStandardDeviationUint128) {
  using DGSampler = DiscreteGaussianSampler<absl::uint128>;
  constexpr double kWideS = 4.81659e+19;
  constexpr int kNumSamples = 4096;

  testing::TestingPrng prng(0);
  ASSERT_OK_AND_ASSIGN(auto sampler, DGSampler::CreateGeneric(kBaseS));

  double sum = 0.0;
  double sum_sq = 0.0;
  double max_abs = 0.0;
  int num_positive = 0;
  int num_negative = 0;
  const double expected_bound = DGSampler::kTailBoundMultiplier * kWideS;

  for (int i = 0; i < kNumSamples; ++i) {
    ASSERT_OK_AND_ASSIGN(absl::uint128 x, sampler->Sample(kWideS, prng));
    double signed_val = 0.0;
    if (x > DGSampler::kNegativeThreshold) {
      signed_val = -static_cast<double>(-x);
      ++num_negative;
    } else {
      signed_val = static_cast<double>(x);
      if (x > 0) {
        ++num_positive;
      }
    }
    double abs_val = std::abs(signed_val);
    EXPECT_LT(abs_val, expected_bound);
    if (abs_val > max_abs) {
      max_abs = abs_val;
    }
    sum += signed_val;
    sum_sq += signed_val * signed_val;
  }

  double mean = sum / kNumSamples;
  double variance = sum_sq / kNumSamples - mean * mean;
  double std_dev = std::sqrt(variance);

  EXPECT_GT(num_positive, 0);
  EXPECT_GT(num_negative, 0);
  EXPECT_GT(max_abs, std::exp2(63));
  EXPECT_LT(std::abs(mean), 0.15 * kWideS);
  EXPECT_GT(std_dev, 0.85 * kWideS);
  EXPECT_LT(std_dev, 1.15 * kWideS);
}

TEST(DiscreteGaussianSampler, SampleWithIterationsIsZeroCentered) {
  using DGSampler = DiscreteGaussianSampler<Uint64>;
  // With s_base = 8.0, s_1 = 8 * sqrt(2) ~= 11.31 and s_2 = 16.0, so s = 12.0
  // uses num_iterations = 1 and final convolution multipliers w = 2, w - 1 = 1
  // (actual standard deviation 8 * sqrt(10) ~= 25.30). Over 65536 samples the
  // standard error of the mean is ~0.10, catching any +/-1 additive bias.
  constexpr double kSmallBaseS = 8.0;
  constexpr double kTargetS = 12.0;
  constexpr int kNumSamples = 65536;

  testing::TestingPrng prng(0);
  ASSERT_OK_AND_ASSIGN(auto sampler, DGSampler::CreateGeneric(kSmallBaseS));
  ASSERT_OK_AND_ASSIGN(int num_iterations, sampler->NumIterations(kTargetS));
  ASSERT_EQ(num_iterations, 1);

  double sum = 0.0;
  double sum_sq = 0.0;
  for (int i = 0; i < kNumSamples; ++i) {
    ASSERT_OK_AND_ASSIGN(Uint64 x, sampler->SampleWithIterations(
                                       kTargetS, num_iterations, prng));
    double signed_val = x > DGSampler::kNegativeThreshold
                            ? -static_cast<double>(-x)
                            : static_cast<double>(x);
    sum += signed_val;
    sum_sq += signed_val * signed_val;
  }

  double mean = sum / kNumSamples;
  double std_dev = std::sqrt(sum_sq / kNumSamples - mean * mean);
  const double expected_std_dev = kSmallBaseS * std::sqrt(10.0);

  EXPECT_LT(std::abs(mean), 0.5);
  EXPECT_GT(std_dev, 0.9 * expected_std_dev);
  EXPECT_LT(std_dev, 1.1 * expected_std_dev);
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
