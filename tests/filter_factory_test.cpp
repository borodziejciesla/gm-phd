#include "filter_factory.hpp"

#include "birth_model_dummy.hpp"
#include "cv_gm_phd.hpp"
#include "gtest/gtest.h"

namespace {
using MotionModel = gm_phd_example::CvMotionModel;
using Factory = mot::FilterFactory<MotionModel, mot::BirthModelDummy>;
using GmPhdFilter = mot::GmPhd<MotionModel, mot::BirthModelDummy>;
using GgiwPhdFilter = mot::GgiwPhd<MotionModel, mot::BirthModelDummy>;

TEST(FilterFactoryTests, CreatesGmPhdFilter) {
  const auto filter = Factory::CreateFilter(mot::FilterType::GM_PHD);

  ASSERT_NE(filter, nullptr);
  EXPECT_NE(dynamic_cast<GmPhdFilter*>(filter.get()), nullptr);
}

TEST(FilterFactoryTests, CreatesGgiwPhdFilter) {
  const auto filter = Factory::CreateFilter(mot::FilterType::GGIW_PHD);

  ASSERT_NE(filter, nullptr);
  EXPECT_NE(dynamic_cast<GgiwPhdFilter*>(filter.get()), nullptr);
}

TEST(FilterFactoryTests, RejectsInvalidFilterType) {
  // NOLINTNEXTLINE(clang-analyzer-optin.core.EnumCastOutOfRange)
  EXPECT_THROW(Factory::CreateFilter(static_cast<mot::FilterType>(-1)), std::invalid_argument);
}
}  // namespace
