#include "gnuprop/physics/inverse_compton_secondary_production.hpp"

#include "gnuprop/physics/constants.hpp"

#include "quadrature.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace gnuprop::physics {
namespace {

void require_positive_finite(double value, const char* description) {
  if (!std::isfinite(value) || value <= 0.0) {
    throw std::invalid_argument(std::string(description) +
                                " must be finite and positive");
  }
}

std::pair<double, double>
validated_photon_support(const PhotonField& photon_field, double redshift) {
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

void validate_transfer_odds(const std::vector<double>& odds) {
  if (odds.empty()) {
    throw std::invalid_argument("inverse-Compton transfer-odds grid is empty");
  }
  for (const auto value : odds) {
    if (!std::isfinite(value) || value <= 0.0) {
      throw std::invalid_argument(
          "inverse-Compton transfer odds must be finite and positive");
    }
  }
}

void compensated_add(double contribution, double& sum, double& correction) {
  const auto adjusted = contribution - correction;
  const auto updated = sum + adjusted;
  correction = (updated - sum) - adjusted;
  sum = updated;
}

} // namespace

PreparedInverseComptonTarget::PreparedInverseComptonTarget(
    const InverseComptonSecondaryModel& model,
    InverseComptonSecondaryIntegrationSettings settings, double redshift,
    const PhotonField& photon_field)
    : model_(model), photon_field_(photon_field), settings_(settings),
      redshift_(redshift),
      photon_support_eV_(validated_photon_support(photon_field, redshift)) {
  const auto minimum_energy =
      photon_support_eV_.first == 0.0
          ? photon_support_eV_.second * settings.zero_support_relative_floor
          : photon_support_eV_.first;
  photon_support_eV_.first = minimum_energy;

  std::vector<double> breakpoints = {minimum_energy};
  photon_field.append_interaction_energy_breakpoints_eV(
      redshift, minimum_energy, photon_support_eV_.second, breakpoints);
  breakpoints.push_back(photon_support_eV_.second);
  for (const auto breakpoint : breakpoints) {
    if (!std::isfinite(breakpoint) || breakpoint < minimum_energy ||
        breakpoint > photon_support_eV_.second) {
      throw std::runtime_error(
          "photon field returned an invalid integration breakpoint");
    }
  }
  std::sort(breakpoints.begin(), breakpoints.end());
  breakpoints.erase(std::unique(breakpoints.begin(), breakpoints.end()),
                    breakpoints.end());

  for (std::size_t segment = 0; segment + 1 < breakpoints.size(); ++segment) {
    const auto lower = std::log(breakpoints[segment]);
    const auto upper = std::log(breakpoints[segment + 1]);
    const auto interval_count = std::max<std::size_t>(
        1, static_cast<std::size_t>(
               std::ceil((upper - lower) / settings.maximum_log_energy_step)));
    const auto width = (upper - lower) / static_cast<double>(interval_count);
    for (std::size_t interval = 0; interval < interval_count; ++interval) {
      const auto interval_lower = lower + width * static_cast<double>(interval);
      const auto interval_upper = interval_lower + width;
      panel_log_lower_.push_back(interval_lower);
      panel_log_upper_.push_back(interval_upper);
      gnuprop::detail::for_each_gauss_legendre_8_point(
          [&](double log_energy, double quadrature_weight) {
            const auto energy = std::exp(log_energy);
            const auto density =
                photon_field.spectral_number_density(energy, redshift);
            const auto weight = quadrature_weight * energy * density;
            if (!std::isfinite(weight) || weight < 0.0) {
              throw std::runtime_error(
                  "inverse-Compton target quadrature weight is invalid");
            }
            target_energies_eV_.push_back(energy);
            target_weights_cm3_.push_back(weight);
          },
          interval_lower, interval_upper);
    }
  }
}

InverseComptonSecondaryRates PreparedInverseComptonTarget::production_rates(
    const std::vector<double>& energy_transfer_odds,
    double parent_lepton_energy_eV) const {
  validate_transfer_odds(energy_transfer_odds);
  require_positive_finite(parent_lepton_energy_eV, "parent lepton energy");
  if (parent_lepton_energy_eV < constants::electron_mass_eV) {
    throw std::invalid_argument(
        "parent lepton energy cannot be below its rest energy");
  }

  InverseComptonSecondaryRates result;
  result.gamma_s_inverse.reserve(energy_transfer_odds.size());
  result.lepton_s_inverse.reserve(energy_transfer_odds.size());
  for (const auto odds : energy_transfer_odds) {
    const auto transfer_fraction = odds / (1.0 + odds);
    const auto retained_fraction = 1.0 / (1.0 + odds);
    const auto gamma_energy = transfer_fraction * parent_lepton_energy_eV;
    const auto outgoing_lepton_energy =
        retained_fraction * parent_lepton_energy_eV;

    const auto integrate = [&](std::pair<double, double> range,
                               bool redistributed_lepton) {
      const auto minimum = std::max(range.first, photon_support_eV_.first);
      const auto maximum = std::min(range.second, photon_support_eV_.second);
      if (!(minimum < maximum)) {
        return 0.0;
      }
      const auto log_minimum = std::log(minimum);
      const auto log_maximum = std::log(maximum);
      double sum = 0.0;
      double correction = 0.0;
      for (std::size_t panel = 0; panel < panel_log_lower_.size(); ++panel) {
        const auto lower = std::max(log_minimum, panel_log_lower_[panel]);
        const auto upper = std::min(log_maximum, panel_log_upper_[panel]);
        if (!(lower < upper)) {
          continue;
        }
        const auto evaluate = [&](double target_energy, double weight) {
          const auto outgoing_photon_energy =
              gamma_energy + (redistributed_lepton ? target_energy : 0.0);
          compensated_add(weight * model_.differential_cross_section_cm2_per_eV(
                                       parent_lepton_energy_eV, target_energy,
                                       outgoing_photon_energy),
                          sum, correction);
        };
        if (lower == panel_log_lower_[panel] &&
            upper == panel_log_upper_[panel]) {
          const auto offset = 8 * panel;
          for (std::size_t point = 0; point < 8; ++point) {
            evaluate(target_energies_eV_[offset + point],
                     target_weights_cm3_[offset + point]);
          }
        } else {
          gnuprop::detail::for_each_gauss_legendre_8_point(
              [&](double log_energy, double quadrature_weight) {
                const auto target_energy = std::exp(log_energy);
                const auto density = photon_field_.spectral_number_density(
                    target_energy, redshift_);
                evaluate(target_energy,
                         quadrature_weight * target_energy * density);
              },
              lower, upper);
        }
      }
      return sum;
    };

    const auto mass_squared =
        static_cast<long double>(constants::electron_mass_eV) *
        constants::electron_mass_eV;
    const auto gamma_minimum =
        static_cast<double>(static_cast<long double>(odds) * mass_squared /
                            (4.0L * parent_lepton_energy_eV));
    const auto gamma_maximum = static_cast<double>(
        static_cast<long double>(odds) * parent_lepton_energy_eV);
    const auto gamma_sum = integrate({gamma_minimum, gamma_maximum}, false);

    double lepton_sum = 0.0;
    if (outgoing_lepton_energy >= constants::electron_mass_eV) {
      // q<=1 gives a quadratic interval in epsilon when
      // E_gamma=epsilon+y*E_parent. The q lower bound is then automatic.
      const auto energy = static_cast<long double>(parent_lepton_energy_eV);
      const auto y = static_cast<long double>(transfer_fraction);
      const auto retained = static_cast<long double>(retained_fraction);
      const auto b = mass_squared / energy - 4.0L * energy * retained;
      const auto c = y * mass_squared;
      const auto discriminant = b * b - 16.0L * c;
      if (discriminant > 0.0L) {
        const auto root =
            -0.5L * (b + std::copysign(std::sqrt(discriminant), b));
        if (root != 0.0L) {
          const auto first = root / 4.0L;
          const auto second = c / root;
          const auto lower = static_cast<double>(std::min(first, second));
          const auto upper = static_cast<double>(std::max(first, second));
          lepton_sum = integrate({lower, upper}, true);
        }
      }
    }

    const auto normalization =
        constants::speed_of_light_cm_per_s * parent_lepton_energy_eV;
    const auto gamma_rate = normalization * gamma_sum;
    const auto lepton_rate = normalization * lepton_sum;
    if (!std::isfinite(gamma_rate) || gamma_rate < 0.0 ||
        !std::isfinite(lepton_rate) || lepton_rate < 0.0) {
      throw std::runtime_error(
          "inverse-Compton secondary integration produced an invalid rate");
    }
    result.gamma_s_inverse.push_back(gamma_rate);
    result.lepton_s_inverse.push_back(lepton_rate);
  }
  return result;
}

InverseComptonSecondaryProduction::InverseComptonSecondaryProduction(
    const InverseComptonSecondaryModel& model,
    InverseComptonSecondaryIntegrationSettings settings)
    : model_(model), settings_(settings), model_id_(model.id()) {
  require_positive_finite(settings_.maximum_log_energy_step,
                          "maximum log-energy step");
  if (!std::isfinite(settings_.zero_support_relative_floor) ||
      settings_.zero_support_relative_floor <= 0.0 ||
      settings_.zero_support_relative_floor >= 1.0) {
    throw std::invalid_argument(
        "zero-support relative floor must be finite and in (0,1)");
  }
  if (model_id_.empty()) {
    throw std::invalid_argument(
        "inverse-Compton secondary model requires a non-empty id");
  }
}

PreparedInverseComptonTarget InverseComptonSecondaryProduction::prepare_target(
    double redshift, const PhotonField& photon_field) const {
  return PreparedInverseComptonTarget(model_, settings_, redshift,
                                      photon_field);
}

InverseComptonSecondaryRates
InverseComptonSecondaryProduction::production_rates(
    const std::vector<double>& energy_transfer_odds,
    double parent_lepton_energy_eV, double redshift,
    const PhotonField& photon_field) const {
  return prepare_target(redshift, photon_field)
      .production_rates(energy_transfer_odds, parent_lepton_energy_eV);
}

} // namespace gnuprop::physics
