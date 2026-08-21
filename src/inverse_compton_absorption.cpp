#include "gnuprop/physics/inverse_compton_absorption.hpp"

#include "gnuprop/physics/constants.hpp"

#include "quadrature.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

namespace gnuprop::physics {
namespace {

void require_positive_finite(double value, const char *description) {
  if (!std::isfinite(value) || value <= 0.0) {
    throw std::invalid_argument(std::string(description) +
                                " must be finite and positive");
  }
}

void compensated_add(double contribution, double &sum, double &correction) {
  const auto adjusted = contribution - correction;
  const auto updated = sum + adjusted;
  correction = (updated - sum) - adjusted;
  sum = updated;
}

std::pair<double, double>
validated_photon_support(const PhotonField &photon_field, double redshift) {
  if (!std::isfinite(redshift) || redshift < 0.0) {
    throw std::invalid_argument("redshift must be finite and non-negative");
  }
  const auto redshift_support = photon_field.redshift_range();
  if (redshift < redshift_support.first || redshift > redshift_support.second) {
    throw std::out_of_range("redshift is outside the photon-field domain");
  }
  const auto support = photon_field.interaction_energy_range_eV(redshift);
  if (!std::isfinite(support.first) || support.first < 0.0 ||
      !std::isfinite(support.second) || support.second <= support.first) {
    throw std::runtime_error(
        "photon field returned an invalid interaction-energy range");
  }
  return support;
}

} // namespace

InverseComptonAbsorptionRates::InverseComptonAbsorptionRates(
    const InverseComptonCrossSection &cross_section,
    InverseComptonAbsorptionIntegrationSettings settings)
    : cross_section_(cross_section), settings_(settings),
      cross_section_id_(cross_section.id()) {
  require_positive_finite(settings_.maximum_log_energy_step,
                          "maximum log-energy step");
  require_positive_finite(settings_.maximum_log_collision_weight_step,
                          "maximum log collision-weight step");
  if (!std::isfinite(settings_.zero_support_relative_floor) ||
      settings_.zero_support_relative_floor <= 0.0 ||
      settings_.zero_support_relative_floor >= 1.0) {
    throw std::invalid_argument(
        "zero-support relative floor must be finite and in (0,1)");
  }
  if (cross_section_id_.empty()) {
    throw std::invalid_argument(
        "inverse-Compton cross section requires a non-empty id");
  }
}

double InverseComptonAbsorptionRates::angle_averaged_cross_section_cm2(
    double local_lepton_energy_eV, double target_photon_energy_eV) const {
  require_positive_finite(local_lepton_energy_eV, "local lepton energy");
  require_positive_finite(target_photon_energy_eV, "target photon energy");
  if (local_lepton_energy_eV < constants::electron_mass_eV) {
    throw std::invalid_argument(
        "local lepton total energy cannot be below its rest energy");
  }

  const auto inverse_gamma =
      constants::electron_mass_eV / local_lepton_energy_eV;
  const auto inverse_gamma_squared = inverse_gamma * inverse_gamma;
  const auto beta = std::sqrt(std::max(0.0, 1.0 - inverse_gamma_squared));
  const auto photon_energy_scale = local_lepton_energy_eV /
                                   constants::electron_mass_eV *
                                   target_photon_energy_eV;
  if (!std::isfinite(photon_energy_scale)) {
    throw std::overflow_error(
        "inverse-Compton rest-frame photon energy overflowed");
  }
  if (beta == 0.0) {
    return cross_section_.cross_section_cm2(photon_energy_scale);
  }

  // w=1-beta*mu is the relative-flux factor. Compute 1-beta without a
  // cancellation when the lepton is ultra-relativistic.
  const auto minimum_weight = inverse_gamma_squared / (1.0 + beta);
  const auto maximum_weight = 1.0 + beta;
  const auto transition_weight =
      constants::electron_mass_eV / photon_energy_scale;

  const auto integrand = [&](double weight) {
    return weight *
           cross_section_.cross_section_cm2(photon_energy_scale * weight);
  };

  double integral = 0.0;
  double correction = 0.0;
  const auto linear_upper =
      std::min(maximum_weight, std::max(minimum_weight, transition_weight));
  if (linear_upper > minimum_weight) {
    compensated_add(gnuprop::detail::gauss_legendre_8(integrand, minimum_weight,
                                                      linear_upper),
                    integral, correction);
  }

  const auto logarithmic_lower = std::max(minimum_weight, transition_weight);
  if (logarithmic_lower < maximum_weight) {
    const auto lower = std::log(logarithmic_lower);
    const auto upper = std::log(maximum_weight);
    const auto interval_count = std::max<std::size_t>(
        1, static_cast<std::size_t>(std::ceil(
               (upper - lower) / settings_.maximum_log_collision_weight_step)));
    const auto width = (upper - lower) / static_cast<double>(interval_count);
    for (std::size_t interval = 0; interval < interval_count; ++interval) {
      const auto interval_lower = lower + width * static_cast<double>(interval);
      const auto interval_upper = interval_lower + width;
      compensated_add(gnuprop::detail::gauss_legendre_8(
                          [&](double log_weight) {
                            const auto weight = std::exp(log_weight);
                            return weight * integrand(weight);
                          },
                          interval_lower, interval_upper),
                      integral, correction);
    }
  }

  const auto result = integral / (2.0 * beta);
  if (!std::isfinite(result) || result <= 0.0 ||
      result > constants::thomson_cross_section_cm2 * (1.0 + 1.0e-12)) {
    throw std::runtime_error(
        "inverse-Compton angular integration produced an invalid value");
  }
  return result;
}

double InverseComptonAbsorptionRates::absorption_rate_s_inverse(
    double local_lepton_energy_eV, double redshift,
    const PhotonField &photon_field) const {
  require_positive_finite(local_lepton_energy_eV, "local lepton energy");
  if (local_lepton_energy_eV < constants::electron_mass_eV) {
    throw std::invalid_argument(
        "local lepton total energy cannot be below its rest energy");
  }
  const auto support = validated_photon_support(photon_field, redshift);
  const auto minimum_energy =
      support.first == 0.0
          ? support.second * settings_.zero_support_relative_floor
          : support.first;

  std::vector<double> breakpoints = {minimum_energy};
  photon_field.append_interaction_energy_breakpoints_eV(
      redshift, minimum_energy, support.second, breakpoints);
  breakpoints.push_back(support.second);
  for (const auto breakpoint : breakpoints) {
    if (!std::isfinite(breakpoint) || breakpoint < minimum_energy ||
        breakpoint > support.second) {
      throw std::runtime_error(
          "photon field returned an invalid integration breakpoint");
    }
  }
  std::sort(breakpoints.begin(), breakpoints.end());
  breakpoints.erase(std::unique(breakpoints.begin(), breakpoints.end()),
                    breakpoints.end());

  double integral = 0.0;
  double correction = 0.0;
  for (std::size_t segment = 0; segment + 1 < breakpoints.size(); ++segment) {
    const auto lower = std::log(breakpoints[segment]);
    const auto upper = std::log(breakpoints[segment + 1]);
    const auto interval_count = std::max<std::size_t>(
        1, static_cast<std::size_t>(
               std::ceil((upper - lower) / settings_.maximum_log_energy_step)));
    const auto width = (upper - lower) / static_cast<double>(interval_count);
    for (std::size_t interval = 0; interval < interval_count; ++interval) {
      const auto interval_lower = lower + width * static_cast<double>(interval);
      const auto interval_upper = interval_lower + width;
      compensated_add(
          gnuprop::detail::gauss_legendre_8(
              [&](double log_energy) {
                const auto energy = std::exp(log_energy);
                const auto value =
                    energy *
                    photon_field.spectral_number_density(energy, redshift) *
                    angle_averaged_cross_section_cm2(local_lepton_energy_eV,
                                                     energy);
                if (!std::isfinite(value) || value < 0.0) {
                  throw std::runtime_error(
                      "inverse-Compton target-photon integrand is invalid");
                }
                return value;
              },
              interval_lower, interval_upper),
          integral, correction);
    }
  }

  const auto result = constants::speed_of_light_cm_per_s * integral;
  if (!std::isfinite(result) || result < 0.0) {
    throw std::runtime_error(
        "inverse-Compton absorption integration produced an invalid rate");
  }
  return result;
}

} // namespace gnuprop::physics
