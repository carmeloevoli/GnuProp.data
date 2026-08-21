#include "gnuprop/physics/jones_1968_inverse_compton.hpp"

#include "gnuprop/physics/constants.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace gnuprop::physics {

double Jones1968InverseComptonKernel::differential_cross_section_cm2_per_eV(
    double lepton_energy_eV, double target_photon_energy_eV,
    double outgoing_photon_energy_eV) const {
  if (!std::isfinite(lepton_energy_eV) ||
      lepton_energy_eV < constants::electron_mass_eV ||
      !std::isfinite(target_photon_energy_eV) ||
      target_photon_energy_eV <= 0.0 ||
      !std::isfinite(outgoing_photon_energy_eV) ||
      outgoing_photon_energy_eV <= 0.0) {
    throw std::invalid_argument(
        "inverse-Compton differential kernel received an invalid energy");
  }
  if (outgoing_photon_energy_eV >= lepton_energy_eV) {
    return 0.0;
  }

  const auto gamma =
      static_cast<long double>(lepton_energy_eV) / constants::electron_mass_eV;
  const auto target = static_cast<long double>(target_photon_energy_eV) /
                      constants::electron_mass_eV;
  const auto photon_fraction =
      static_cast<long double>(outgoing_photon_energy_eV) / lepton_energy_eV;
  const auto recoil_parameter = 4.0L * gamma * target;
  const auto retained_fraction = 1.0L - photon_fraction;
  const auto q = photon_fraction / (recoil_parameter * retained_fraction);
  const auto minimum_q = 1.0L / (4.0L * gamma * gamma);
  if (!(q >= minimum_q && q <= 1.0L)) {
    return 0.0;
  }

  const auto one_minus_q = 1.0L - q;
  const auto recoil_q = photon_fraction / retained_fraction;
  const auto shape =
      2.0L * q * std::log(q) + (1.0L + 2.0L * q) * one_minus_q +
      0.5L * recoil_q * recoil_q * one_minus_q / (1.0L + recoil_q);
  if (!std::isfinite(shape)) {
    throw std::runtime_error(
        "Jones inverse-Compton kernel produced an invalid shape");
  }
  // The analytic shape is non-negative. Cancellation between its first two
  // terms can leave a tiny negative residue as q approaches one.
  const auto result = 3.0L * constants::thomson_cross_section_cm2 *
                      std::max(0.0L, shape) /
                      (4.0L * gamma * gamma * target_photon_energy_eV);
  if (!std::isfinite(result)) {
    throw std::runtime_error(
        "Jones inverse-Compton kernel produced an invalid cross section");
  }
  return static_cast<double>(result);
}

} // namespace gnuprop::physics
