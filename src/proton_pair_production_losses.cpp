#include "gnuprop/physics/proton_pair_production_losses.hpp"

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

double integrate_log_energy_segment(double minimum_energy_eV,
                                    double maximum_energy_eV,
                                    double proton_lorentz_factor,
                                    double maximum_log_energy_step,
                                    const PairProductionLossKernel &kernel,
                                    const PhotonField &photon_field,
                                    double redshift) {
  if (minimum_energy_eV >= maximum_energy_eV) {
    return 0.0;
  }
  const auto lower = std::log(minimum_energy_eV);
  const auto upper = std::log(maximum_energy_eV);
  const auto interval_count =
      std::max<std::size_t>(1, static_cast<std::size_t>(std::ceil(
                                   (upper - lower) / maximum_log_energy_step)));
  const auto interval_width =
      (upper - lower) / static_cast<double>(interval_count);

  double sum = 0.0;
  double correction = 0.0;
  for (std::size_t interval = 0; interval < interval_count; ++interval) {
    const auto interval_lower =
        lower + interval_width * static_cast<double>(interval);
    const auto interval_upper = interval_lower + interval_width;
    const auto contribution = gnuprop::detail::gauss_legendre_8(
        [&](double log_energy) {
          const auto photon_energy_eV = std::exp(log_energy);
          const auto kappa = 2.0 * proton_lorentz_factor * photon_energy_eV /
                             constants::electron_mass_eV;
          return kernel.dimensionless_loss_kernel(kappa) / kappa *
                 photon_field.spectral_number_density(photon_energy_eV,
                                                      redshift);
        },
        interval_lower, interval_upper);
    const auto adjusted = contribution - correction;
    const auto updated = sum + adjusted;
    correction = (updated - sum) - adjusted;
    sum = updated;
  }
  return sum;
}

} // namespace

ProtonPairProductionContinuousLosses::ProtonPairProductionContinuousLosses(
    const PairProductionLossKernel &kernel,
    ProtonPairProductionIntegrationSettings settings)
    : kernel_(kernel), settings_(settings), kernel_id_(kernel.id()) {
  require_positive_finite(settings_.maximum_log_energy_step,
                          "maximum log-energy step");
  if (kernel_id_.empty()) {
    throw std::invalid_argument(
        "pair-production loss kernel requires a non-empty id");
  }
}

double ProtonPairProductionContinuousLosses::fractional_loss_rate(
    double proton_lorentz_factor, double redshift,
    const PhotonField &photon_field) const {
  if (!std::isfinite(proton_lorentz_factor) || proton_lorentz_factor < 1.0) {
    throw std::invalid_argument(
        "proton Lorentz factor must be finite and at least one");
  }
  if (!std::isfinite(redshift) || redshift < 0.0) {
    throw std::invalid_argument("redshift must be finite and non-negative");
  }

  const auto support = photon_field.interaction_energy_range_eV(redshift);
  if (!std::isfinite(support.first) || support.first < 0.0 ||
      !std::isfinite(support.second) || support.second <= support.first) {
    throw std::runtime_error(
        "photon field returned an invalid interaction-energy range");
  }

  // Chodorowski et al. use kappa = 2 Gamma epsilon / (m_e c^2), with
  // threshold kappa=2. The local target-photon threshold is therefore
  // m_e/Gamma.
  const auto threshold_energy_eV =
      constants::electron_mass_eV / proton_lorentz_factor;
  const auto minimum_energy_eV = std::max(support.first, threshold_energy_eV);
  if (minimum_energy_eV >= support.second) {
    return 0.0;
  }

  // Splitting at the boundary of the two published fits prevents a quadrature
  // interval from straddling their small matching discontinuity.
  const auto fit_boundary_energy_eV =
      25.0 * constants::electron_mass_eV / (2.0 * proton_lorentz_factor);
  const auto boundary =
      std::clamp(fit_boundary_energy_eV, minimum_energy_eV, support.second);
  auto integral = integrate_log_energy_segment(
      minimum_energy_eV, boundary, proton_lorentz_factor,
      settings_.maximum_log_energy_step, kernel_, photon_field, redshift);
  integral += integrate_log_energy_segment(
      boundary, support.second, proton_lorentz_factor,
      settings_.maximum_log_energy_step, kernel_, photon_field, redshift);

  const auto electron_to_proton_mass_ratio =
      constants::electron_mass_eV / constants::proton_mass_eV;
  const auto prefactor = constants::fine_structure_constant *
                         constants::classical_electron_radius_cm *
                         constants::classical_electron_radius_cm *
                         constants::speed_of_light_cm_per_s *
                         constants::electron_mass_eV *
                         electron_to_proton_mass_ratio / proton_lorentz_factor;
  const auto rate = prefactor * integral;
  if (!std::isfinite(rate) || rate < 0.0) {
    throw std::runtime_error(
        "proton pair-production integration produced an invalid loss rate");
  }
  return rate;
}

} // namespace gnuprop::physics
