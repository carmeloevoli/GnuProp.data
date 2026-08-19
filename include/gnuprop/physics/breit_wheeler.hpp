#pragma once

#include "gnuprop/physics/gamma_gamma_model.hpp"

#include <string_view>

namespace gnuprop::physics {

class BreitWheelerCrossSection final : public GammaGammaCrossSection {
public:
  std::string_view id() const noexcept override { return "Breit-Wheeler"; }

  double
  cross_section_cm2(double center_of_mass_energy_squared_eV2) const override;

  double cross_section_cm2(double gamma_energy_eV,
                           double target_photon_energy_eV,
                           double collision_cosine) const;
};

} // namespace gnuprop::physics
