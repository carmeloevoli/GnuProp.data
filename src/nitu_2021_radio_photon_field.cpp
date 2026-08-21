#include "gnuprop/physics/nitu_2021_radio_photon_field.hpp"

#include "quadrature.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

namespace gnuprop::physics {
namespace {

constexpr double pi = 3.141592653589793238462643383279502884;
constexpr double electron_volt_J = 1.602176634e-19;
constexpr double planck_J_s = 6.62607015e-34;
constexpr double planck_eV_s = planck_J_s / electron_volt_J;
constexpr double speed_of_light_m_per_s = 299792458.0;
constexpr double inverse_cubic_metre_to_inverse_cubic_centimetre = 1.0e-6;

// Coefficients of log10[I_nu/(W m^-2 Hz^-1 sr^-1)] as a polynomial in
// log10(nu/MHz), copied from CRPropa3-data photonField.py at commit
// 34b10e27375c0e9894d7c984ac15fb96e12975ef.
constexpr std::array<double, 11> intensity_coefficients = {{
    -1.9847e1, -2.9857e-1, -2.6984e-1, 9.5393e-2,
    -4.9059e-2, 4.4297e-3, 7.6038e-3, -1.9690e-3,
    -2.2573e-4, 1.1762e-4, -9.9443e-6,
}};

void require_redshift(double redshift) {
  if (!std::isfinite(redshift) || redshift < 0.0) {
    throw std::invalid_argument(
        "Nitu2021 radio-background redshift must be finite and non-negative");
  }
}

double expansion_factor(double redshift) {
  require_redshift(redshift);
  const auto one_plus_z = 1.0 + redshift;
  const auto result = one_plus_z * one_plus_z * one_plus_z;
  if (!std::isfinite(result)) {
    throw std::overflow_error(
        "Nitu2021 radio-background density scaling overflowed");
  }
  return result;
}

double minimum_energy_eV() {
  return planck_eV_s * Nitu2021RadioPhotonField::minimum_frequency_Hz();
}

double maximum_energy_eV() {
  return planck_eV_s * Nitu2021RadioPhotonField::maximum_frequency_Hz();
}

double present_day_density(double photon_energy_eV) {
  if (photon_energy_eV < minimum_energy_eV() ||
      photon_energy_eV > maximum_energy_eV()) {
    return 0.0;
  }

  const auto frequency_Hz = photon_energy_eV / planck_eV_s;
  const auto x = std::log10(frequency_Hz / 1.0e6);
  auto log10_intensity = intensity_coefficients.back();
  for (auto index = intensity_coefficients.size() - 1; index-- > 0;) {
    log10_intensity = log10_intensity * x + intensity_coefficients[index];
  }
  const auto intensity_W_m2_Hz_sr = std::pow(10.0, log10_intensity);
  const auto photon_energy_J = photon_energy_eV * electron_volt_J;
  const auto density_m3_J =
      4.0 * pi * intensity_W_m2_Hz_sr /
      (planck_J_s * speed_of_light_m_per_s * photon_energy_J);
  const auto density_cm3_eV =
      density_m3_J * electron_volt_J *
      inverse_cubic_metre_to_inverse_cubic_centimetre;
  if (!std::isfinite(density_cm3_eV) || density_cm3_eV < 0.0) {
    throw std::runtime_error(
        "Nitu2021 radio-background fit produced an invalid density");
  }
  return density_cm3_eV;
}

} // namespace

double Nitu2021RadioPhotonField::spectral_number_density(
    double photon_energy_eV, double redshift) const {
  if (!std::isfinite(photon_energy_eV) || photon_energy_eV <= 0.0) {
    throw std::invalid_argument("photon energy must be finite and positive");
  }
  return expansion_factor(redshift) * present_day_density(photon_energy_eV);
}

double Nitu2021RadioPhotonField::integrated_number_density_over_energy_squared(
    double minimum_photon_energy_eV, double redshift) const {
  if (!std::isfinite(minimum_photon_energy_eV) ||
      minimum_photon_energy_eV <= 0.0) {
    throw std::invalid_argument(
        "minimum photon energy must be finite and positive");
  }
  const auto lower_energy =
      std::max(minimum_photon_energy_eV, minimum_energy_eV());
  if (lower_energy >= maximum_energy_eV()) {
    require_redshift(redshift);
    return 0.0;
  }

  const auto lower = std::log(lower_energy);
  const auto upper = std::log(maximum_energy_eV());
  constexpr double maximum_log_energy_step = 0.1;
  const auto intervals = std::max<std::size_t>(
      1, static_cast<std::size_t>(
             std::ceil((upper - lower) / maximum_log_energy_step)));
  const auto width = (upper - lower) / static_cast<double>(intervals);

  double sum = 0.0;
  double correction = 0.0;
  for (std::size_t interval = 0; interval < intervals; ++interval) {
    const auto interval_lower = lower + width * static_cast<double>(interval);
    const auto interval_upper = interval_lower + width;
    const auto contribution = gnuprop::detail::gauss_legendre_8(
        [this, redshift](double log_energy) {
          const auto energy = std::exp(log_energy);
          // dE = E d(ln E), hence n(E)/E^2 dE = n(E)/E d(ln E).
          return spectral_number_density(energy, redshift) / energy;
        },
        interval_lower, interval_upper);
    const auto adjusted = contribution - correction;
    const auto updated = sum + adjusted;
    correction = (updated - sum) - adjusted;
    sum = updated;
  }
  if (!std::isfinite(sum) || sum < 0.0) {
    throw std::runtime_error(
        "Nitu2021 radio-background integral produced an invalid value");
  }
  return sum;
}

std::pair<double, double>
Nitu2021RadioPhotonField::interaction_energy_range_eV(double redshift) const {
  require_redshift(redshift);
  return {minimum_energy_eV(), maximum_energy_eV()};
}

std::pair<double, double>
Nitu2021RadioPhotonField::redshift_range() const noexcept {
  return {0.0, std::numeric_limits<double>::infinity()};
}

} // namespace gnuprop::physics
