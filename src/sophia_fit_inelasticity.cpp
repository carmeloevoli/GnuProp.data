#include "gnuprop/physics/sophia_fit_inelasticity.hpp"

#include <cmath>
#include <stdexcept>

namespace gnuprop::physics {

double SophiaFitPhotoPionInelasticity::mean_inelasticity(
    Nucleon, double rest_frame_photon_energy_eV) const {
  if (!std::isfinite(rest_frame_photon_energy_eV) ||
      rest_frame_photon_energy_eV <= 0.0) {
    throw std::invalid_argument(
        "rest-frame photon energy must be finite and positive");
  }

  // Fit parameters obtained from the mean inelasticity of SOPHIA events.
  constexpr double normalization = 0.47;
  constexpr double scale_eV = 6.0e9;
  constexpr double low_energy_power = 0.33;
  constexpr double transition_shape = 0.15;
  const auto x = rest_frame_photon_energy_eV / scale_eV;
  const auto numerator = std::pow(x, low_energy_power);
  const auto transition =
      std::pow(1.0 + std::pow(x, low_energy_power / transition_shape),
               transition_shape);
  return normalization * numerator / transition;
}

} // namespace gnuprop::physics
