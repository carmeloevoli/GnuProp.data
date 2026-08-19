#include "gnuprop/physics/chodorowski_1992_pair_production.hpp"

#include <array>
#include <cmath>
#include <stdexcept>

namespace gnuprop::physics {
namespace {

constexpr double pi = 3.141592653589793238462643383279502884;
constexpr std::array<double, 4> low_energy_coefficients{
    {0.8048, 0.1459, 1.137e-3, -3.879e-6}};
constexpr std::array<double, 4> asymptotic_coefficients{
    {-86.07, 50.96, -14.45, 8.0 / 3.0}};
constexpr std::array<double, 3> correction_coefficients{{2.910, 78.35, 1837.0}};

} // namespace

double Chodorowski1992PairProductionKernel::dimensionless_loss_kernel(
    double kappa) const {
  if (!std::isfinite(kappa) || kappa < 0.0) {
    throw std::invalid_argument(
        "pair-production kappa must be finite and non-negative");
  }
  if (kappa < 2.0) {
    return 0.0;
  }
  if (kappa < 25.0) {
    const auto offset = kappa - 2.0;
    auto power = offset;
    double denominator = 1.0;
    for (const auto coefficient : low_energy_coefficients) {
      denominator += coefficient * power;
      power *= offset;
    }
    const auto offset_squared = offset * offset;
    const auto result =
        pi / 12.0 * offset_squared * offset_squared / denominator;
    if (!std::isfinite(result) || result < 0.0) {
      throw std::runtime_error(
          "Chodorowski low-energy fit produced an invalid value");
    }
    return result;
  }

  const auto log_kappa = std::log(kappa);
  auto log_power = 1.0;
  double numerator = 0.0;
  for (const auto coefficient : asymptotic_coefficients) {
    numerator += coefficient * log_power;
    log_power *= log_kappa;
  }
  auto inverse_power = 1.0 / kappa;
  double correction = 0.0;
  for (const auto coefficient : correction_coefficients) {
    correction += coefficient * inverse_power;
    inverse_power /= kappa;
  }
  const auto result = kappa * numerator / (1.0 - correction);
  if (!std::isfinite(result) || result < 0.0) {
    throw std::runtime_error(
        "Chodorowski high-energy fit produced an invalid value");
  }
  return result;
}

} // namespace gnuprop::physics
