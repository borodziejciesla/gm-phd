#include "filter_factory.hpp"

#include "birth_model_dummy.hpp"
#include "cv_motion_model.hpp"
#include "gtest/gtest.h"

namespace {
using Factory = mot::FilterFactory<mot::CvMotionModel, mot::BirthModelDummy>;
using GmPhdFilter = mot::GmPhd<mot::CvMotionModel, mot::BirthModelDummy>;

TEST(FilterFactoryTests, CreatesGmPhdFilter) {
  const auto filter = Factory::CreateFilter(mot::FilterType::GM_PHD);

  ASSERT_NE(filter, nullptr);
  EXPECT_NE(dynamic_cast<GmPhdFilter*>(filter.get()), nullptr);
}

TEST(FilterFactoryTests, RejectsUnimplementedFilterType) {
  EXPECT_THROW(Factory::CreateFilter(mot::FilterType::GGIW_GMPHD), std::runtime_error);
}

TEST(FilterFactoryTests, RejectsInvalidFilterType) {
  EXPECT_THROW(Factory::CreateFilter(static_cast<mot::FilterType>(-1)), std::invalid_argument);
}
}  // namespace
