#pragma once

#include <array>
#include <cstddef>

namespace gnuprop::detail {

template <typename Function>
void for_each_gauss_legendre_8_point(Function &&function, double lower,
                                     double upper) {
  constexpr std::array<double, 4> nodes{{
      0.1834346424956498,
      0.5255324099163290,
      0.7966664774136267,
      0.9602898564975363,
  }};
  constexpr std::array<double, 4> weights{{
      0.3626837833783620,
      0.3137066458778873,
      0.2223810344533745,
      0.1012285362903763,
  }};
  const auto midpoint = 0.5 * (lower + upper);
  const auto half_width = 0.5 * (upper - lower);
  for (std::size_t point = 0; point < nodes.size(); ++point) {
    const auto offset = half_width * nodes[point];
    const auto weight = half_width * weights[point];
    function(midpoint - offset, weight);
    function(midpoint + offset, weight);
  }
}

template <typename Function>
double gauss_legendre_8(Function &&function, double lower, double upper) {
  double sum = 0.0;
  for_each_gauss_legendre_8_point(
      [&](double point, double weight) { sum += weight * function(point); },
      lower, upper);
  return sum;
}

} // namespace gnuprop::detail
