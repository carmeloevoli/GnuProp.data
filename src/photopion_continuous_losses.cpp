#include "gnuprop/physics/photopion_continuous_losses.hpp"

#include "gnuprop/physics/constants.hpp"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace gnuprop::physics {

std::size_t PhotoPionContinuousLosses::index(Nucleon projectile) noexcept {
  return projectile == Nucleon::proton ? 0U : 1U;
}

std::vector<PhotoPionContinuousLosses::WeightedKernelPoint>
PhotoPionContinuousLosses::build_kernel(
    Nucleon projectile, const PhotoPionCrossSection& cross_section,
    const PhotoPionInelasticity& inelasticity) {
  const auto& nodes = cross_section.rest_frame_energy_nodes(projectile);
  if (nodes.size() < 2) {
    throw std::invalid_argument("photopion cross section requires at least two integration nodes");
  }

  std::vector<double> node_weights(nodes.size(), 0.0);
  std::vector<WeightedKernelPoint> midpoints;
  midpoints.reserve(nodes.size() - 1);
  for (std::size_t interval = 0; interval + 1 < nodes.size(); ++interval) {
    if (!std::isfinite(nodes[interval]) || nodes[interval] <= 0.0 ||
        nodes[interval + 1] <= nodes[interval]) {
      throw std::invalid_argument("photopion integration nodes must be finite, positive, and increasing");
    }
    const auto log_width = std::log(nodes[interval + 1] / nodes[interval]);
    node_weights[interval] += log_width / 6.0;
    node_weights[interval + 1] += log_width / 6.0;

    const auto midpoint = std::sqrt(nodes[interval] * nodes[interval + 1]);
    const auto sigma = cross_section.cross_section_cm2(projectile, midpoint);
    const auto kappa = inelasticity.mean_inelasticity(projectile, midpoint);
    if (sigma < 0.0 || kappa < 0.0 || kappa > 1.0 ||
        !std::isfinite(sigma) || !std::isfinite(kappa)) {
      throw std::invalid_argument("photopion model returned an invalid response");
    }
    midpoints.push_back(
        {midpoint, 4.0 * log_width / 6.0 * midpoint * midpoint * sigma * kappa});
  }

  std::vector<WeightedKernelPoint> result;
  result.reserve(nodes.size() + midpoints.size());
  for (std::size_t node = 0; node < nodes.size(); ++node) {
    const auto sigma = cross_section.cross_section_cm2(projectile, nodes[node]);
    const auto kappa = inelasticity.mean_inelasticity(projectile, nodes[node]);
    if (sigma < 0.0 || kappa < 0.0 || kappa > 1.0 ||
        !std::isfinite(sigma) || !std::isfinite(kappa)) {
      throw std::invalid_argument("photopion model returned an invalid response");
    }
    result.push_back({nodes[node], node_weights[node] * nodes[node] * nodes[node] *
                                       sigma * kappa});
    if (node < midpoints.size()) {
      result.push_back(midpoints[node]);
    }
  }
  return result;
}

PhotoPionContinuousLosses::PhotoPionContinuousLosses(
    const PhotoPionCrossSection& cross_section,
    const PhotoPionInelasticity& inelasticity)
    : kernels_{build_kernel(Nucleon::proton, cross_section, inelasticity),
               build_kernel(Nucleon::neutron, cross_section, inelasticity)},
      cross_section_id_(cross_section.id()),
      inelasticity_id_(inelasticity.id()) {}

double PhotoPionContinuousLosses::fractional_loss_rate(
    Nucleon projectile, double lorentz_factor, double redshift,
    const PhotonField& photon_field) const {
  if (!std::isfinite(lorentz_factor) || lorentz_factor < 1.0) {
    throw std::invalid_argument("Lorentz factor must be finite and at least one");
  }
  if (!std::isfinite(redshift) || redshift < 0.0) {
    throw std::invalid_argument("redshift must be finite and non-negative");
  }

  double sum = 0.0;
  double correction = 0.0;
  for (const auto& point : kernels_[index(projectile)]) {
    const auto minimum_lab_energy =
        point.rest_frame_energy_eV / (2.0 * lorentz_factor);
    const auto term = point.weighted_kernel *
                      photon_field.integrated_number_density_over_energy_squared(
                          minimum_lab_energy, redshift);
    const auto adjusted = term - correction;
    const auto updated = sum + adjusted;
    correction = (updated - sum) - adjusted;
    sum = updated;
  }

  const auto rate = constants::speed_of_light_cm_per_s * sum /
                    (2.0 * lorentz_factor * lorentz_factor);
  if (!std::isfinite(rate) || rate < 0.0) {
    throw std::runtime_error("photopion integration produced an invalid loss rate");
  }
  return rate;
}

} // namespace gnuprop::physics

