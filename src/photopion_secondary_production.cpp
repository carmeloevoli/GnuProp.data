#include "gnuprop/physics/photopion_secondary_production.hpp"

#include "gnuprop/physics/constants.hpp"

#include "quadrature.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>

namespace gnuprop::physics {
namespace {

void require_positive_finite(double value, const char *description) {
  if (!std::isfinite(value) || value <= 0.0) {
    throw std::invalid_argument(std::string(description) +
                                " must be finite and positive");
  }
}

void validate_energy_fractions(const std::vector<double> &fractions) {
  if (fractions.empty()) {
    throw std::invalid_argument("secondary energy-fraction grid is empty");
  }
  for (std::size_t index = 0; index < fractions.size(); ++index) {
    if (!std::isfinite(fractions[index]) || fractions[index] <= 0.0 ||
        fractions[index] > 1.0 ||
        (index > 0 && fractions[index] <= fractions[index - 1])) {
      throw std::invalid_argument(
          "secondary energy fractions must be finite, in (0,1], and "
          "strictly increasing");
    }
  }
}

void validate_breakpoints(const std::vector<double> &breakpoints) {
  if (breakpoints.size() < 2) {
    throw std::invalid_argument(
        "photopion production model requires at least two eta breakpoints");
  }
  for (std::size_t index = 0; index < breakpoints.size(); ++index) {
    if (!std::isfinite(breakpoints[index]) || breakpoints[index] <= 0.0 ||
        (index > 0 && breakpoints[index] <= breakpoints[index - 1])) {
      throw std::invalid_argument(
          "photopion model eta breakpoints must be finite, positive, and "
          "strictly increasing");
    }
  }
}

void append_quadrature_nodes(const std::vector<double> &breakpoints,
                             double maximum_log_eta_step,
                             std::vector<double> &eta_nodes,
                             std::vector<double> &weights) {
  for (std::size_t segment = 0; segment + 1 < breakpoints.size(); ++segment) {
    const auto lower = std::log(breakpoints[segment]);
    const auto upper = std::log(breakpoints[segment + 1]);
    const auto interval_count =
        std::max<std::size_t>(1, static_cast<std::size_t>(std::ceil(
                                     (upper - lower) / maximum_log_eta_step)));
    const auto width = (upper - lower) / static_cast<double>(interval_count);
    for (std::size_t interval = 0; interval < interval_count; ++interval) {
      const auto interval_lower = lower + width * static_cast<double>(interval);
      const auto interval_upper = interval_lower + width;
      gnuprop::detail::for_each_gauss_legendre_8_point(
          [&](double log_eta, double weight) {
            eta_nodes.push_back(std::exp(log_eta));
            weights.push_back(weight);
          },
          interval_lower, interval_upper);
    }
  }
}

double photon_weight(double eta, double integration_weight,
                     double proton_energy_eV, double redshift,
                     const PhotonField &photon_field,
                     const std::pair<double, double> &photon_support) {
  const auto proton_mass_squared =
      static_cast<long double>(constants::proton_mass_eV) *
      constants::proton_mass_eV;
  const auto energy =
      static_cast<double>(static_cast<long double>(eta) * proton_mass_squared /
                          (4.0L * proton_energy_eV));
  if (energy < photon_support.first || energy > photon_support.second) {
    return 0.0;
  }
  return integration_weight * energy *
         photon_field.spectral_number_density(energy, redshift);
}

std::pair<double, double>
validated_photon_support(const PhotonField &photon_field, double redshift) {
  if (!std::isfinite(redshift) || redshift < 0.0) {
    throw std::invalid_argument("redshift must be finite and non-negative");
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

PreparedPhotoPionProductionGrid::PreparedPhotoPionProductionGrid(
    const PhotoPionSecondaryProductionModel &model,
    const std::vector<double> &energy_fractions,
    PhotoPionProductionIntegrationSettings settings)
    : energy_fractions_(energy_fractions) {
  validate_energy_fractions(energy_fractions_);
  require_positive_finite(settings.maximum_log_eta_step,
                          "maximum log-eta step");
  const auto breakpoints = model.integration_breakpoints_eta();
  validate_breakpoints(breakpoints);
  append_quadrature_nodes(breakpoints, settings.maximum_log_eta_step,
                          eta_nodes_, integration_weights_);

  const auto matrix_size = energy_fractions_.size() * eta_nodes_.size();
  gamma_kernels_.reserve(matrix_size);
  all_neutrino_kernels_.reserve(matrix_size);
  for (const auto fraction : energy_fractions_) {
    for (const auto eta : eta_nodes_) {
      gamma_kernels_.push_back(model.production_kernel_cm3_per_s(
          PhotoPionSecondary::gamma, eta, fraction));
      all_neutrino_kernels_.push_back(model.production_kernel_cm3_per_s(
          PhotoPionSecondary::all_neutrinos, eta, fraction));
    }
  }
}

PhotoPionGammaNeutrinoRates PreparedPhotoPionProductionGrid::production_rates(
    double proton_energy_eV, double redshift,
    const PhotonField &photon_field) const {
  require_positive_finite(proton_energy_eV, "proton energy");
  if (proton_energy_eV < constants::proton_mass_eV) {
    throw std::invalid_argument(
        "proton energy cannot be smaller than its rest energy");
  }
  const auto support = validated_photon_support(photon_field, redshift);
  std::vector<double> photon_weights;
  photon_weights.reserve(eta_nodes_.size());
  for (std::size_t node = 0; node < eta_nodes_.size(); ++node) {
    photon_weights.push_back(
        photon_weight(eta_nodes_[node], integration_weights_[node],
                      proton_energy_eV, redshift, photon_field, support));
  }

  PhotoPionGammaNeutrinoRates result;
  result.gamma_s_inverse.reserve(energy_fractions_.size());
  result.all_neutrino_s_inverse.reserve(energy_fractions_.size());
  for (std::size_t fraction = 0; fraction < energy_fractions_.size();
       ++fraction) {
    const auto offset = fraction * eta_nodes_.size();
    double gamma_rate = 0.0;
    double neutrino_rate = 0.0;
    for (std::size_t node = 0; node < eta_nodes_.size(); ++node) {
      gamma_rate += photon_weights[node] * gamma_kernels_[offset + node];
      neutrino_rate +=
          photon_weights[node] * all_neutrino_kernels_[offset + node];
    }
    if (!std::isfinite(gamma_rate) || gamma_rate < 0.0 ||
        !std::isfinite(neutrino_rate) || neutrino_rate < 0.0) {
      throw std::runtime_error(
          "photopion secondary integration produced an invalid rate");
    }
    result.gamma_s_inverse.push_back(gamma_rate);
    result.all_neutrino_s_inverse.push_back(neutrino_rate);
  }
  return result;
}

PhotoPionSecondaryProductionRates::PhotoPionSecondaryProductionRates(
    const PhotoPionSecondaryProductionModel &model,
    PhotoPionProductionIntegrationSettings settings)
    : model_(model), settings_(settings), model_id_(model.id()) {
  require_positive_finite(settings_.maximum_log_eta_step,
                          "maximum log-eta step");
  if (model_id_.empty()) {
    throw std::invalid_argument(
        "photopion secondary-production model requires a non-empty id");
  }
  validate_breakpoints(model_.integration_breakpoints_eta());
}

double PhotoPionSecondaryProductionRates::production_rate(
    PhotoPionSecondary secondary, double secondary_energy_fraction,
    double proton_energy_eV, double redshift,
    const PhotonField &photon_field) const {
  if (!std::isfinite(secondary_energy_fraction) ||
      secondary_energy_fraction <= 0.0 || secondary_energy_fraction > 1.0) {
    throw std::invalid_argument(
        "secondary energy fraction must be finite and in (0,1]");
  }
  require_positive_finite(proton_energy_eV, "proton energy");
  if (proton_energy_eV < constants::proton_mass_eV) {
    throw std::invalid_argument(
        "proton energy cannot be smaller than its rest energy");
  }
  const auto support = validated_photon_support(photon_field, redshift);
  const auto breakpoints = model_.integration_breakpoints_eta();
  std::vector<double> nodes;
  std::vector<double> weights;
  append_quadrature_nodes(breakpoints, settings_.maximum_log_eta_step, nodes,
                          weights);
  double result = 0.0;
  for (std::size_t node = 0; node < nodes.size(); ++node) {
    result += photon_weight(nodes[node], weights[node], proton_energy_eV,
                            redshift, photon_field, support) *
              model_.production_kernel_cm3_per_s(secondary, nodes[node],
                                                 secondary_energy_fraction);
  }
  if (!std::isfinite(result) || result < 0.0) {
    throw std::runtime_error(
        "photopion secondary integration produced an invalid rate");
  }
  return result;
}

PreparedPhotoPionProductionGrid PhotoPionSecondaryProductionRates::prepare(
    const std::vector<double> &energy_fractions) const {
  return PreparedPhotoPionProductionGrid(model_, energy_fractions, settings_);
}

} // namespace gnuprop::physics
