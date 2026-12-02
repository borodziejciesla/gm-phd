#ifndef GM_PHD_INCLUDE_FILTER_FACTORY_HPP_
#define GM_PHD_INCLUDE_FILTER_FACTORY_HPP_

#include <memory>
#include <stdexcept>

#include "filter_type.hpp"
#include "filters/gm_phd.hpp"
#include "filters/phd.hpp"

namespace mot {
template <typename MotionModel, typename BirthModelType>
class FilterFactory {
 public:
  static std::unique_ptr<Phd<MotionModel, BirthModelType>> CreateFilter(
      const FilterType filter_type) {
    switch (filter_type) {
      case FilterType::GM_PHD:
        return std::make_unique<GmPhd<MotionModel, BirthModelType>>();
      case FilterType::GGIW_GMPHD:
        throw std::runtime_error("GGIW-GMPHD filter is not implemented");
      default:
        throw std::invalid_argument("Invalid filter type");
    }
  }
};
}  // namespace mot

#endif  // GM_PHD_INCLUDE_FILTER_FACTORY_HPP_