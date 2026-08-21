#pragma once

#include "gnuprop/physics/inverse_compton_secondary_model.hpp"

#include <string_view>

namespace gnuprop::physics {

// Jones (1968) isotropic inverse-Compton spectrum in the compact form used by
// Blumenthal & Gould (1970), including the Klein-Nishina recoil term.
class Jones1968InverseComptonKernel final
    : public InverseComptonSecondaryModel {
public:
  std::string_view id() const noexcept override {
    return "Jones-1968-isotropic-Klein-Nishina";
  }

  double differential_cross_section_cm2_per_eV(
      double lepton_energy_eV, double target_photon_energy_eV,
      double outgoing_photon_energy_eV) const override;
};

} // namespace gnuprop::physics
