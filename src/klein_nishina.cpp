#include "gnuprop/physics/klein_nishina.hpp"

#include "gnuprop/physics/constants.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace gnuprop::physics {

double KleinNishinaCrossSection::cross_section_cm2(
    double rest_frame_photon_energy_eV) const {
  if (!std::isfinite(rest_frame_photon_energy_eV) ||
      rest_frame_photon_energy_eV < 0.0) {
    throw std::invalid_argument(
        "rest-frame photon energy must be finite and non-negative");
  }

  const auto x = static_cast<long double>(rest_frame_photon_energy_eV) /
                 constants::electron_mass_eV;
  long double ratio{};
  if (x < 1.0e-3L) {
    // Expansion of the exact total Klein-Nishina cross section. The direct
    // expression subtracts terms of order x^-2 near the Thomson limit.
    ratio = 1.0L - 2.0L * x + 26.0L / 5.0L * x * x - 133.0L / 10.0L * x * x * x;
  } else {
    const auto logarithm = std::log1p(2.0L * x);
    const auto one_plus_two_x = 1.0L + 2.0L * x;
    const auto bracket =
        (1.0L + x) / (x * x * x) *
            (2.0L * x * (1.0L + x) / one_plus_two_x - logarithm) +
        logarithm / (2.0L * x) -
        (1.0L + 3.0L * x) / (one_plus_two_x * one_plus_two_x);
    ratio = 3.0L / 4.0L * bracket;
  }

  const auto result = ratio * constants::thomson_cross_section_cm2;
  if (!std::isfinite(result) || result <= 0.0L ||
      result > constants::thomson_cross_section_cm2 * (1.0L + 1.0e-15L) ||
      result > std::numeric_limits<double>::max()) {
    throw std::runtime_error(
        "Klein-Nishina formula produced an invalid cross section");
  }
  return static_cast<double>(result);
}

} // namespace gnuprop::physics
