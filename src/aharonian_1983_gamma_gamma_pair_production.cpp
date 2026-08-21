#include "gnuprop/physics/aharonian_1983_gamma_gamma_pair_production.hpp"

#include "gnuprop/physics/constants.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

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

void require_fraction(double fraction) {
  if (!std::isfinite(fraction) || fraction <= 0.0 || fraction >= 1.0) {
    throw std::invalid_argument(
        "lepton energy fraction must be finite and in (0,1)");
  }
}

} // namespace

double Aharonian1983GammaGammaPairProduction::
    differential_cross_section_cm2_per_fraction(
        double gamma_energy_eV, double target_photon_energy_eV,
        double lepton_energy_fraction) const {
  require_positive_finite(gamma_energy_eV, "gamma-ray energy");
  require_positive_finite(target_photon_energy_eV, "target photon energy");
  require_fraction(lepton_energy_fraction);

  const auto y = static_cast<long double>(gamma_energy_eV) *
                 target_photon_energy_eV / electron_mass_squared_eV2;
  const auto x = static_cast<long double>(lepton_energy_fraction);
  const auto sharing = x * (1.0L - x);
  const auto q = 4.0L * y * sharing;
  if (q <= 1.0L) {
    return 0.0;
  }

  // The GnuProp expression contains four individually large terms that cancel
  // at q=1. After factoring them, the remaining numerator is
  //
  //   N = (2y-3)d - d^2 + 2(1+d)log(1+d), d=q-1,
  //
  // which can be evaluated accurately with log1p at the moving threshold.
  const auto delta = q - 1.0L;
  const auto numerator = (2.0L * y - 3.0L) * delta - delta * delta +
                         2.0L * (1.0L + delta) * std::log1p(delta);
  const auto cross_section =
      3.0L * constants::thomson_cross_section_cm2 * numerator /
      (4.0L * y * q * q);
  if (!std::isfinite(cross_section)) {
    throw std::runtime_error(
        "differential gamma-gamma pair cross section is non-finite");
  }
  // Tiny negative roundoff is possible arbitrarily close to threshold.
  if (cross_section <= 0.0L) {
    return 0.0;
  }
  if (cross_section > std::numeric_limits<double>::max()) {
    throw std::overflow_error(
        "differential gamma-gamma pair cross section overflowed");
  }
  return static_cast<double>(cross_section);
}

double Aharonian1983GammaGammaPairProduction::
    differential_cross_section_cm2_per_eV(
        double gamma_energy_eV, double target_photon_energy_eV,
        double lepton_energy_eV) const {
  require_positive_finite(gamma_energy_eV, "gamma-ray energy");
  require_positive_finite(target_photon_energy_eV, "target photon energy");
  require_positive_finite(lepton_energy_eV, "lepton energy");
  if (lepton_energy_eV >= gamma_energy_eV) {
    return 0.0;
  }
  return differential_cross_section_cm2_per_fraction(
             gamma_energy_eV, target_photon_energy_eV,
             lepton_energy_eV / gamma_energy_eV) /
         gamma_energy_eV;
}

double Aharonian1983GammaGammaPairProduction::
    minimum_target_photon_energy_eV(
        double gamma_energy_eV, double lepton_energy_fraction) const {
  require_positive_finite(gamma_energy_eV, "gamma-ray energy");
  require_fraction(lepton_energy_fraction);
  const auto x = static_cast<long double>(lepton_energy_fraction);
  const auto threshold = electron_mass_squared_eV2 /
                         (4.0L * gamma_energy_eV * x * (1.0L - x));
  if (!std::isfinite(threshold) ||
      threshold > std::numeric_limits<double>::max()) {
    throw std::overflow_error(
        "gamma-gamma pair-production threshold overflowed");
  }
  return static_cast<double>(threshold);
}

} // namespace gnuprop::physics
