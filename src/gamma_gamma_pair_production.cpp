#include "gnuprop/physics/gamma_gamma_pair_production.hpp"

#include "gnuprop/physics/constants.hpp"

#include "quadrature.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

namespace gnuprop::physics {
namespace {

void require_positive_finite(double value, const char *description) {
  if (!std::isfinite(value) || value <= 0.0) {
    throw std::invalid_argument(std::string(description) +
                                " must be finite and positive");
  }
}

double symmetric_fraction(double fraction) {
  if (!std::isfinite(fraction) || fraction <= 0.0 || fraction >= 1.0) {
    throw std::invalid_argument(
        "lepton energy fraction must be finite and in (0,1)");
  }
  return std::min(fraction, 1.0 - fraction);
}

std::pair<double, double>
validated_photon_support(const PhotonField &photon_field, double redshift) {
  if (!std::isfinite(redshift) || redshift < 0.0) {
    throw std::invalid_argument("redshift must be finite and non-negative");
  }
  const auto supported_redshift = photon_field.redshift_range();
  if (redshift < supported_redshift.first ||
      redshift > supported_redshift.second) {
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

GammaGammaPairProductionRates::GammaGammaPairProductionRates(
    const GammaGammaPairProductionModel &model,
    GammaGammaPairProductionIntegrationSettings settings)
    : model_(model), settings_(settings), model_id_(model.id()) {
  require_positive_finite(settings_.maximum_log_energy_step,
                          "maximum log-energy step");
  if (model_id_.empty()) {
    throw std::invalid_argument(
        "gamma-gamma pair-production model requires a non-empty id");
  }
}

double GammaGammaPairProductionRates::single_lepton_production_rate(
    double lepton_energy_fraction, double gamma_energy_eV, double redshift,
    const PhotonField &photon_field) const {
  const auto fraction = symmetric_fraction(lepton_energy_fraction);
  require_positive_finite(gamma_energy_eV, "gamma-ray energy");
  const auto support = validated_photon_support(photon_field, redshift);
  const auto threshold = model_.minimum_target_photon_energy_eV(
      gamma_energy_eV, fraction);
  const auto minimum_energy = std::max(support.first, threshold);
  if (minimum_energy >= support.second) {
    return 0.0;
  }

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

  double sum = 0.0;
  double correction = 0.0;
  for (std::size_t segment = 0; segment + 1 < breakpoints.size(); ++segment) {
    const auto log_minimum = std::log(breakpoints[segment]);
    const auto log_maximum = std::log(breakpoints[segment + 1]);
    const auto log_width = log_maximum - log_minimum;
    const auto interval_count = std::max<std::size_t>(
        1, static_cast<std::size_t>(
               std::ceil(log_width / settings_.maximum_log_energy_step)));
    const auto interval_width =
        log_width / static_cast<double>(interval_count);
    for (std::size_t interval = 0; interval < interval_count; ++interval) {
      const auto lower =
          log_minimum + interval_width * static_cast<double>(interval);
      const auto upper = lower + interval_width;
      const auto contribution = gnuprop::detail::gauss_legendre_8(
          [&](double log_energy) {
            const auto target_energy = std::exp(log_energy);
            const auto density = photon_field.spectral_number_density(
                target_energy, redshift);
            const auto differential =
                model_.differential_cross_section_cm2_per_fraction(
                    gamma_energy_eV, target_energy, fraction);
            const auto value = target_energy * density * differential;
            if (!std::isfinite(value) || value < 0.0) {
              throw std::runtime_error(
                  "gamma-gamma pair-production integrand is invalid");
            }
            return value;
          },
          lower, upper);
      const auto adjusted = contribution - correction;
      const auto updated = sum + adjusted;
      correction = (updated - sum) - adjusted;
      sum = updated;
    }
  }

  const auto result = constants::speed_of_light_cm_per_s * sum;
  if (!std::isfinite(result) || result < 0.0) {
    throw std::runtime_error(
        "gamma-gamma pair-production integration produced an invalid rate");
  }
  return result;
}

double GammaGammaPairProductionRates::combined_lepton_production_rate(
    double lepton_energy_fraction, double gamma_energy_eV, double redshift,
    const PhotonField &photon_field) const {
  return 2.0 * single_lepton_production_rate(
                   lepton_energy_fraction, gamma_energy_eV, redshift,
                   photon_field);
}

std::vector<double>
GammaGammaPairProductionRates::combined_lepton_production_rates(
    const std::vector<double> &symmetric_lepton_energy_fractions,
    double gamma_energy_eV, double redshift,
    const PhotonField &photon_field) const {
  if (symmetric_lepton_energy_fractions.empty()) {
    throw std::invalid_argument("lepton energy-fraction grid is empty");
  }
  std::vector<double> result;
  result.reserve(symmetric_lepton_energy_fractions.size());
  double previous = 0.0;
  for (const auto fraction : symmetric_lepton_energy_fractions) {
    if (!std::isfinite(fraction) || fraction <= 0.0 || fraction > 0.5 ||
        fraction <= previous) {
      throw std::invalid_argument(
          "symmetric lepton fractions must be finite, strictly increasing, "
          "and in (0,0.5]");
    }
    result.push_back(combined_lepton_production_rate(
        fraction, gamma_energy_eV, redshift, photon_field));
    previous = fraction;
  }
  return result;
}

} // namespace gnuprop::physics
