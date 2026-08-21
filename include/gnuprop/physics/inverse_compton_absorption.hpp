#pragma once

#include "gnuprop/physics/inverse_compton_model.hpp"
#include "gnuprop/physics/photon_field.hpp"

#include <string>

namespace gnuprop::physics {

struct InverseComptonAbsorptionIntegrationSettings {
  // Maximum panel width in ln(target-photon energy).
  double maximum_log_energy_step = 0.5;
  // Above unit photon energy in the lepton rest frame, the collision-angle
  // integral is performed in ln(1-beta*mu). This is its maximum panel width.
  double maximum_log_collision_weight_step = 2.0;
  // A photon field may have mathematical support down to zero. Logarithmic
  // integration then starts at this fraction of its finite upper support.
  double zero_support_relative_floor = 1.0e-12;
};

// Local inverse-Compton scattering (destruction) rate for one electron or
// positron in an isotropic photon field. This is the coefficient multiplying
// an e-/e+ distribution in a Boltzmann loss term; it is not a continuous
// energy-loss approximation and contains no cosmological dt/dz factor.
class InverseComptonAbsorptionRates {
public:
  explicit InverseComptonAbsorptionRates(
      const InverseComptonCrossSection &cross_section,
      InverseComptonAbsorptionIntegrationSettings settings = {});

  double angle_averaged_cross_section_cm2(double local_lepton_energy_eV,
                                          double target_photon_energy_eV) const;

  double absorption_rate_s_inverse(double local_lepton_energy_eV,
                                   double redshift,
                                   const PhotonField &photon_field) const;

  const std::string &cross_section_id() const noexcept {
    return cross_section_id_;
  }
  const InverseComptonAbsorptionIntegrationSettings &settings() const noexcept {
    return settings_;
  }

private:
  const InverseComptonCrossSection &cross_section_;
  InverseComptonAbsorptionIntegrationSettings settings_;
  std::string cross_section_id_;
};

} // namespace gnuprop::physics
