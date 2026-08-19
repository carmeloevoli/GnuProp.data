#pragma once

#include <algorithm>
#include <cmath>
#include <functional>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

inline void check(bool condition, const std::string &message) {
  if (!condition) {
    throw std::runtime_error(message);
  }
}

inline void check_close(double actual, double expected,
                        const std::string &message) {
  const auto tolerance = 1.0e-12 * (1.0 + std::abs(expected));
  check(std::abs(actual - expected) <= tolerance, message);
}

inline void check_relative(double actual, double expected,
                           double relative_tolerance,
                           const std::string &message) {
  const auto scale = std::max(std::abs(actual), std::abs(expected));
  if (std::abs(actual - expected) > relative_tolerance * scale) {
    std::ostringstream details;
    details << message << " (actual " << std::setprecision(17) << actual
            << ", expected " << expected << ')';
    throw std::runtime_error(details.str());
  }
}

template <typename Exception = std::exception, typename Function>
void check_throws(Function &&function, const std::string &message) {
  try {
    std::forward<Function>(function)();
  } catch (const Exception &) {
    return;
  }
  throw std::runtime_error(message);
}
