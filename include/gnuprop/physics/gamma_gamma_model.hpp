#pragma once

#include <string_view>

namespace gnuprop::physics {

// Cross section for gamma + gamma -> electron + positron. The invariant s is
// expressed in eV^2 and the returned cross section in cm^2.
class GammaGammaCrossSection {
public:
  virtual ~GammaGammaCrossSection() = default;

  virtual std::string_view id() const noexcept = 0;
  virtual double
  cross_section_cm2(double center_of_mass_energy_squared_eV2) const = 0;
};

} // namespace gnuprop::physics
