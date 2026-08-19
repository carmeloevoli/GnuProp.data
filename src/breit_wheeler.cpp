#include "gnuprop/physics/breit_wheeler.hpp"

#include "gnuprop/physics/constants.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace gnuprop::physics {
namespace {

constexpr long double threshold_eV2 =
    4.0L * constants::electron_mass_eV * constants::electron_mass_eV;

} // namespace

double BreitWheelerCrossSection::cross_section_cm2(
    double center_of_mass_energy_squared_eV2) const {
  if (!std::isfinite(center_of_mass_energy_squared_eV2) ||
      center_of_mass_energy_squared_eV2 < 0.0) {
    throw std::invalid_argument(
        "gamma-gamma invariant s must be finite and non-negative");
  }

  const auto chi = static_cast<long double>(center_of_mass_energy_squared_eV2) /
                   threshold_eV2;
  if (chi <= 1.0L) {
    return 0.0;
  }

  const auto inverse_chi = 1.0L / chi;
  const auto beta_squared = 1.0L - inverse_chi;
  const auto beta = std::sqrt(beta_squared);
  // log((1+beta)/(1-beta)) written without subtracting beta from one. This
  // remains finite and accurate when beta rounds very close to one.
  const auto logarithm = std::log(chi) + 2.0L * std::log1p(beta);
  const auto bracket = 2.0L * beta * (beta_squared - 2.0L) +
                       (3.0L - beta_squared * beta_squared) * logarithm;
  const auto sigma = 3.0L / 16.0L * constants::thomson_cross_section_cm2 *
                     inverse_chi * bracket;
  if (!std::isfinite(sigma) || sigma < 0.0L ||
      sigma > std::numeric_limits<double>::max()) {
    throw std::runtime_error("Breit-Wheeler formula produced an invalid value");
  }
  return static_cast<double>(sigma);
}

double
BreitWheelerCrossSection::cross_section_cm2(double gamma_energy_eV,
                                            double target_photon_energy_eV,
                                            double collision_cosine) const {
  if (!std::isfinite(gamma_energy_eV) || gamma_energy_eV <= 0.0 ||
      !std::isfinite(target_photon_energy_eV) ||
      target_photon_energy_eV <= 0.0 || !std::isfinite(collision_cosine) ||
      collision_cosine < -1.0 || collision_cosine > 1.0) {
    throw std::invalid_argument(
        "gamma-gamma energies must be positive and collision cosine in [-1,1]");
  }
  const auto invariant = 2.0L * gamma_energy_eV * target_photon_energy_eV *
                         (1.0L - collision_cosine);
  if (invariant > std::numeric_limits<double>::max()) {
    throw std::overflow_error("gamma-gamma invariant s overflowed");
  }
  return cross_section_cm2(static_cast<double>(invariant));
}

} // namespace gnuprop::physics
