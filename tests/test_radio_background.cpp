#include "test_support.hpp"

#include "gnuprop/physics/nitu_2021_radio_photon_field.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

using gnuprop::physics::Nitu2021RadioPhotonField;

void test_radio_background() {
  const Nitu2021RadioPhotonField radio;
  check(radio.id() == "URB-Nitu2021",
        "Nitu2021 radio-background id is incorrect");

  // Independent evaluations of the CRPropa3-data polynomial and SI-to-cgs
  // conversion at 1 MHz and 1 GHz.
  const auto planck_eV_s = 4.135667696923859e-15;
  const auto density_1MHz =
      radio.spectral_number_density(planck_eV_s * 1.0e6, 0.0);
  const auto density_1GHz =
      radio.spectral_number_density(planck_eV_s * 1.0e9, 0.0);
  check_relative(density_1MHz, 2.1756423097862202e8, 2.0e-13,
                 "Nitu2021 density at 1 MHz is incorrect");
  check_relative(density_1GHz, 1.4977273318930506e3, 2.0e-13,
                 "Nitu2021 density at 1 GHz is incorrect");

  check_relative(
      radio.spectral_number_density(planck_eV_s * 1.0e6, 2.0),
      27.0 * density_1MHz, 2.0e-15,
      "constant comoving Nitu2021 density does not scale physically as (1+z)^3");

  const auto support = radio.interaction_energy_range_eV(0.0);
  check_relative(support.first, planck_eV_s * 1.0e3, 2.0e-15,
                 "Nitu2021 lower frequency cutoff is incorrect");
  check_relative(support.second, planck_eV_s * 1.0e12, 2.0e-15,
                 "Nitu2021 upper frequency cutoff is incorrect");
  check(radio.spectral_number_density(0.5 * support.first, 0.0) == 0.0 &&
            radio.spectral_number_density(2.0 * support.second, 0.0) == 0.0,
        "Nitu2021 density is nonzero outside its model range");

  const auto full_integral = radio.integrated_number_density_over_energy_squared(
      support.first, 0.0);
  const auto partial_integral =
      radio.integrated_number_density_over_energy_squared(
          std::sqrt(support.first * support.second), 0.0);
  check(std::isfinite(full_integral) && full_integral > partial_integral &&
            partial_integral > 0.0,
        "Nitu2021 integrated density is not positive and monotonic");
  check_relative(
      radio.integrated_number_density_over_energy_squared(support.first, 1.0),
      8.0 * full_integral, 5.0e-14,
      "Nitu2021 integrated density violates constant-comoving scaling");

  check_throws<std::invalid_argument>(
      [&radio] {
        static_cast<void>(radio.spectral_number_density(1.0e-9, -0.1));
      },
      "Nitu2021 radio background accepted a negative redshift");
  check_throws<std::invalid_argument>(
      [&radio] {
        static_cast<void>(radio.spectral_number_density(
            std::numeric_limits<double>::quiet_NaN(), 0.0));
      },
      "Nitu2021 radio background accepted a non-finite photon energy");
}
