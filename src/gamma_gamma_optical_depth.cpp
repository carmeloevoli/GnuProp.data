#include "gnuprop/physics/gamma_gamma_optical_depth.hpp"

#include "gnuprop/physics/constants.hpp"

#include "quadrature.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace gnuprop::physics {
namespace {

constexpr long double electron_mass_squared_eV2 =
    static_cast<long double>(constants::electron_mass_eV) *
    constants::electron_mass_eV;

void require_positive_finite(double value, const char *description) {
  if (!std::isfinite(value) || value <= 0.0) {
    throw std::invalid_argument(std::string(description) +
                                " must be finite and positive");
  }
}

} // namespace

GammaGammaOpticalDepth::GammaGammaOpticalDepth(
    const Cosmology &cosmology, const GammaGammaCrossSection &cross_section,
    GammaGammaIntegrationSettings settings)
    : cosmology_(cosmology), cross_section_(cross_section), settings_(settings),
      cosmology_id_(cosmology.id()), cross_section_id_(cross_section.id()) {
  require_positive_finite(settings_.maximum_log_energy_step,
                          "maximum log-energy step");
  require_positive_finite(settings_.maximum_redshift_step,
                          "maximum redshift step");
  if (cosmology_id_.empty() || cross_section_id_.empty()) {
    throw std::invalid_argument(
        "cosmology and gamma-gamma cross section require non-empty ids");
  }
}

double GammaGammaOpticalDepth::angle_averaged_cross_section_cm2(
    double local_gamma_energy_eV, double target_photon_energy_eV) const {
  require_positive_finite(local_gamma_energy_eV, "local gamma-ray energy");
  require_positive_finite(target_photon_energy_eV, "target photon energy");

  const auto product =
      static_cast<long double>(local_gamma_energy_eV) * target_photon_energy_eV;
  const auto y = product / electron_mass_squared_eV2;
  if (y <= 1.0L) {
    return 0.0;
  }

  const auto minimum_t = static_cast<double>(1.0L / y);
  const auto average =
      2.0 *
      gnuprop::detail::gauss_legendre_8(
          [&](double t) {
            const auto invariant = 4.0L * product * t;
            if (invariant > std::numeric_limits<double>::max()) {
              throw std::overflow_error("gamma-gamma invariant s overflowed");
            }
            return t * cross_section_.cross_section_cm2(
                           static_cast<double>(invariant));
          },
          minimum_t, 1.0);
  if (!std::isfinite(average) || average < 0.0) {
    throw std::runtime_error(
        "gamma-gamma angular integration produced an invalid value");
  }
  return average;
}

double GammaGammaOpticalDepth::inverse_mean_free_path_cm_inverse(
    double local_gamma_energy_eV, double redshift,
    const PhotonField &photon_field) const {
  require_positive_finite(local_gamma_energy_eV, "local gamma-ray energy");
  if (!std::isfinite(redshift) || redshift < 0.0) {
    throw std::invalid_argument("redshift must be finite and non-negative");
  }

  const auto support = photon_field.interaction_energy_range_eV(redshift);
  if (!std::isfinite(support.first) || support.first < 0.0 ||
      !std::isfinite(support.second) || support.second <= support.first) {
    throw std::runtime_error(
        "photon field returned an invalid interaction-energy range");
  }
  const auto threshold =
      static_cast<double>(electron_mass_squared_eV2 / local_gamma_energy_eV);
  const auto minimum_energy = std::max(support.first, threshold);
  if (minimum_energy >= support.second) {
    return 0.0;
  }

  const auto log_minimum = std::log(minimum_energy);
  const auto log_maximum = std::log(support.second);
  const auto log_width = log_maximum - log_minimum;
  const auto intervals = std::max<std::size_t>(
      1, static_cast<std::size_t>(
             std::ceil(log_width / settings_.maximum_log_energy_step)));
  const auto interval_width = log_width / static_cast<double>(intervals);

  double sum = 0.0;
  double correction = 0.0;
  for (std::size_t interval = 0; interval < intervals; ++interval) {
    const auto lower =
        log_minimum + interval_width * static_cast<double>(interval);
    const auto upper = lower + interval_width;
    const auto contribution = gnuprop::detail::gauss_legendre_8(
        [&](double log_energy) {
          const auto energy = std::exp(log_energy);
          return energy *
                 photon_field.spectral_number_density(energy, redshift) *
                 angle_averaged_cross_section_cm2(local_gamma_energy_eV,
                                                  energy);
        },
        lower, upper);
    const auto adjusted = contribution - correction;
    const auto updated = sum + adjusted;
    correction = (updated - sum) - adjusted;
    sum = updated;
  }

  if (!std::isfinite(sum) || sum < 0.0) {
    throw std::runtime_error(
        "gamma-gamma target-photon integration produced an invalid value");
  }
  return sum;
}

double GammaGammaOpticalDepth::absorption_rate_s_inverse(
    double local_gamma_energy_eV, double redshift,
    const PhotonField &photon_field) const {
  const auto result =
      constants::speed_of_light_cm_per_s *
      inverse_mean_free_path_cm_inverse(local_gamma_energy_eV, redshift,
                                        photon_field);
  if (!std::isfinite(result) || result < 0.0) {
    throw std::runtime_error(
        "gamma-gamma absorption calculation produced an invalid rate");
  }
  return result;
}

double GammaGammaOpticalDepth::differential_optical_depth(
    double observed_gamma_energy_eV, double redshift,
    const PhotonField &photon_field) const {
  require_positive_finite(observed_gamma_energy_eV,
                          "observed gamma-ray energy");
  if (!std::isfinite(redshift) || redshift < 0.0) {
    throw std::invalid_argument("redshift must be finite and non-negative");
  }
  const auto local_energy = observed_gamma_energy_eV * (1.0 + redshift);
  if (!std::isfinite(local_energy)) {
    throw std::overflow_error("local gamma-ray energy overflowed");
  }
  const auto result =
      cosmology_.proper_time_per_redshift_s(redshift) *
      absorption_rate_s_inverse(local_energy, redshift, photon_field);
  if (!std::isfinite(result) || result < 0.0) {
    throw std::runtime_error(
        "gamma-gamma redshift integrand produced an invalid value");
  }
  return result;
}

double
GammaGammaOpticalDepth::optical_depth(double observed_gamma_energy_eV,
                                      double source_redshift,
                                      const PhotonField &photon_field) const {
  require_positive_finite(observed_gamma_energy_eV,
                          "observed gamma-ray energy");
  if (!std::isfinite(source_redshift) || source_redshift < 0.0) {
    throw std::invalid_argument(
        "source redshift must be finite and non-negative");
  }
  if (source_redshift == 0.0) {
    return 0.0;
  }
  const auto supported = photon_field.redshift_range();
  if (source_redshift > supported.second || supported.first > 0.0) {
    throw std::out_of_range(
        "line of sight is outside the photon-field redshift domain");
  }

  const auto intervals = std::max<std::size_t>(
      1, static_cast<std::size_t>(
             std::ceil(source_redshift / settings_.maximum_redshift_step)));
  const auto width = source_redshift / static_cast<double>(intervals);
  auto lower_value =
      differential_optical_depth(observed_gamma_energy_eV, 0.0, photon_field);
  double result = 0.0;
  for (std::size_t interval = 0; interval < intervals; ++interval) {
    const auto lower = width * static_cast<double>(interval);
    const auto upper = lower + width;
    const auto midpoint = 0.5 * (lower + upper);
    const auto midpoint_value = differential_optical_depth(
        observed_gamma_energy_eV, midpoint, photon_field);
    const auto upper_value = differential_optical_depth(
        observed_gamma_energy_eV, upper, photon_field);
    result += width / 6.0 * (lower_value + 4.0 * midpoint_value + upper_value);
    lower_value = upper_value;
  }
  if (!std::isfinite(result) || result < 0.0) {
    throw std::runtime_error(
        "gamma-gamma line-of-sight integration produced an invalid value");
  }
  return result;
}

} // namespace gnuprop::physics
