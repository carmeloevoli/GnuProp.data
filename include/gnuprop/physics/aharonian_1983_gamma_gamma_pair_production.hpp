#pragma once

#include "gnuprop/physics/gamma_gamma_pair_production_model.hpp"

#include <string_view>

namespace gnuprop::physics {

// Angle-averaged differential Breit-Wheeler spectrum for an energetic gamma
// ray in an isotropic monochromatic target field. This is algebraically the
// kernel used by Interactions::PhotoPair::dsigma_dE in GnuProp, with the
// cancellation-prone expression rewritten in dimensionless invariants.
class Aharonian1983GammaGammaPairProduction final
    : public GammaGammaPairProductionModel {
public:
  std::string_view id() const noexcept override {
    return "Aharonian-Atoyan-Nagapetyan-1983";
  }

  double differential_cross_section_cm2_per_eV(
      double gamma_energy_eV, double target_photon_energy_eV,
      double lepton_energy_eV) const override;

  double differential_cross_section_cm2_per_fraction(
      double gamma_energy_eV, double target_photon_energy_eV,
      double lepton_energy_fraction) const override;

  double minimum_target_photon_energy_eV(
      double gamma_energy_eV,
      double lepton_energy_fraction) const override;
};

} // namespace gnuprop::physics
