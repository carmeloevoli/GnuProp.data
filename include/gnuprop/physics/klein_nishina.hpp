#pragma once

#include "gnuprop/physics/inverse_compton_model.hpp"

#include <string_view>

namespace gnuprop::physics {

class KleinNishinaCrossSection final : public InverseComptonCrossSection {
public:
  std::string_view id() const noexcept override { return "Klein-Nishina"; }

  double cross_section_cm2(double rest_frame_photon_energy_eV) const override;
};

} // namespace gnuprop::physics
