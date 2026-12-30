#ifndef GM_PHD_INCLUDE_CALIBRATED_OBJECT_HPP_
#define GM_PHD_INCLUDE_CALIBRATED_OBJECT_HPP_

#include <any>
#include <concepts>
#include <expected>
#include <functional>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <utility>

namespace mot {
// Second element can not be reference or pointer
template <typename T>
struct is_reference_wrapper : std::false_type {};
template <typename U>
struct is_reference_wrapper<std::reference_wrapper<U>> : std::true_type {};
template <typename T>
concept ValueType =
    !std::is_reference_v<T> && !std::is_pointer_v<T> && !is_reference_wrapper<T>::value;

template <typename T>
struct Calibration {
  std::reference_wrapper<T> value;
  std::optional<T> min;
  std::optional<T> max;

  bool IsInRange(const T& candidate) const {
    if constexpr (std::totally_ordered<T>) {
      // Negated form also rejects NaN when a limit is set
      if (min && !(candidate >= *min)) return false;
      if (max && !(candidate <= *max)) return false;
    }
    return true;
  }
};

class CalibratedObject {
 public:
  CalibratedObject(void) = default;
  CalibratedObject(const CalibratedObject&) = delete;
  CalibratedObject& operator=(const CalibratedObject&) = delete;
  CalibratedObject(CalibratedObject&&) = delete;
  CalibratedObject& operator=(CalibratedObject&&) = delete;
  virtual ~CalibratedObject(void) = default;

  template <typename... Args>
  std::expected<void, std::string> SetCalibrations(Args&&... args) {
    static_assert(sizeof...(Args) % 2 == 0, "Arguments should be in pairs of name and value.");

    if (initialization_finished_) {
      return std::unexpected("Cannot set calibrations after initialization is finished.");
    }

    return SetCalibrationsImpl(std::make_index_sequence<sizeof...(Args) / 2>{},
                               std::forward_as_tuple(std::forward<Args>(args)...));
  }

  template <typename T>
  std::expected<T, std::string> GetCalibration(const std::string& name) const {
    const auto it = calibrations_.find(name);
    if (it == calibrations_.end()) {
      return std::unexpected("Invalid calibration name: " + name);
    }

    const auto* entry = std::any_cast<Calibration<T>>(&it->second);
    if (!entry) {
      return std::unexpected("Type mismatch for calibration: " + name);
    }
    return entry->value.get();
  }

 protected:
  // Without limits
  template <ValueType T>
  void RegisterCalibration(const std::string& name, T& member) {
    calibrations_.insert_or_assign(name, Calibration<T>{member, std::nullopt, std::nullopt});
  }

  // With limits; pass std::nullopt for a one-sided range
  template <ValueType T>
    requires std::totally_ordered<T>
  void RegisterCalibration(const std::string& name, T& member,
                           std::optional<std::type_identity_t<T>> min,
                           std::optional<std::type_identity_t<T>> max) {
    Calibration<T> entry{member, std::move(min), std::move(max)};

    if (entry.min && entry.max && !(*entry.min <= *entry.max)) {
      throw std::invalid_argument("min > max for calibration: " + name);
    }
    if (!entry.IsInRange(member)) {
      throw std::invalid_argument("Default value out of range for calibration: " + name);
    }
    calibrations_.insert_or_assign(name, std::move(entry));
  }

  void FinishInitialization(void) { initialization_finished_ = true; }
  bool CalibrationInitialized(void) const { return initialization_finished_; }
  void ResetCalibrations(void) { initialization_finished_ = false; }

 private:
  template <size_t... Is, typename Tuple>
  std::expected<void, std::string> SetCalibrationsImpl(std::index_sequence<Is...>,
                                                       const Tuple& args) {
    std::expected<void, std::string> result{};

    // 1. Validate everything (stops at the first error)
    static_cast<void>(
        ((result = Validate(std::get<2 * Is>(args), std::get<2 * Is + 1>(args))).has_value() &&
         ...));
    if (!result) {
      return result;
    }

    // 2. Apply only if all pairs are valid
    (Apply(std::get<2 * Is>(args), std::get<2 * Is + 1>(args)), ...);
    return result;
  }

  template <typename V>
  std::expected<void, std::string> Validate(std::string_view name, const V& value) const {
    using T = std::decay_t<V>;
    static_assert(ValueType<T>, "Value argument must satisfy ValueType concept");

    const std::string key{name};
    const auto it = calibrations_.find(key);
    if (it == calibrations_.end()) {
      return std::unexpected("Invalid calibration name: " + key);
    }

    const auto* entry = std::any_cast<Calibration<T>>(&it->second);
    if (!entry) {
      return std::unexpected("Type mismatch for calibration: " + key);
    }
    if (!entry->IsInRange(value)) {
      return std::unexpected("Value out of range for calibration: " + key);
    }
    return {};
  }

  template <typename V>
  void Apply(std::string_view name, const V& value) {
    auto& any = calibrations_.at(std::string{name});
    std::any_cast<Calibration<std::decay_t<V>>>(&any)->value.get() = value;
  }

  std::map<std::string, std::any> calibrations_{};
  bool initialization_finished_ = false;
};
}  // namespace mot

#endif  //  GM_PHD_INCLUDE_CALIBRATED_OBJECT_HPP_