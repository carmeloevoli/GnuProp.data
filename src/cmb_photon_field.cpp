#include "gnuprop/physics/cmb_photon_field.hpp"

#include "gnuprop/physics/constants.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace gnuprop::physics {
namespace {

constexpr double pi = 3.141592653589793238462643383279502884;

double blackbody_factor() {
  return 1.0 / (pi * pi * constants::hbar_c_eV_cm * constants::hbar_c_eV_cm *
                constants::hbar_c_eV_cm);
}

double temperature_at_redshift(double present_temperature_K, double redshift) {
  if (!std::isfinite(redshift) || redshift < 0.0) {
    throw std::invalid_argument("CMB redshift must be finite and non-negative");
  }
  return present_temperature_K * (1.0 + redshift);
}

} // namespace

CmbPhotonField::CmbPhotonField(double present_temperature_K)
    : present_temperature_K_(present_temperature_K) {
  if (!std::isfinite(present_temperature_K_) || present_temperature_K_ <= 0.0) {
    throw std::invalid_argument("CMB temperature must be finite and positive");
  }
}

double CmbPhotonField::spectral_number_density(double photon_energy_eV,
                                               double redshift) const {
  if (!std::isfinite(photon_energy_eV) || photon_energy_eV <= 0.0) {
    throw std::invalid_argument("photon energy must be finite and positive");
  }
  const auto temperature =
      temperature_at_redshift(present_temperature_K_, redshift);
  const auto kT = constants::boltzmann_eV_per_K * temperature;
  const auto x = photon_energy_eV / kT;
  if (x > 700.0) {
    return 0.0;
  }
  return blackbody_factor() * photon_energy_eV * photon_energy_eV /
         std::expm1(x);
}

double CmbPhotonField::integrated_number_density_over_energy_squared(
    double minimum_photon_energy_eV, double redshift) const {
  if (!std::isfinite(minimum_photon_energy_eV) ||
      minimum_photon_energy_eV <= 0.0) {
    throw std::invalid_argument(
        "minimum photon energy must be finite and positive");
  }
  const auto temperature =
      temperature_at_redshift(present_temperature_K_, redshift);
  const auto kT = constants::boltzmann_eV_per_K * temperature;
  const auto x = minimum_photon_energy_eV / kT;

  double bose_tail{};
  if (x < 0.6931471805599453) {
    bose_tail = -std::log(-std::expm1(-x));
  } else {
    bose_tail = -std::log1p(-std::exp(-x));
  }
  return blackbody_factor() * kT * bose_tail;
}

std::pair<double, double>
CmbPhotonField::interaction_energy_range_eV(double redshift) const {
  const auto temperature =
      temperature_at_redshift(present_temperature_K_, redshift);
  const auto kT = constants::boltzmann_eV_per_K * temperature;
  // Above 100 kT the Planck occupation is below exp(-100); omitting this tail
  // is negligible compared with double-precision interaction tables.
  return {0.0, 100.0 * kT};
}

std::pair<double, double> CmbPhotonField::redshift_range() const noexcept {
  return {0.0, std::numeric_limits<double>::infinity()};
}

} // namespace gnuprop::physics
