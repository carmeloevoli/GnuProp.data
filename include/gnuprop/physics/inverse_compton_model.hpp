#pragma once

#include <string_view>

namespace gnuprop::physics {

// Total unpolarized Compton-scattering cross section for a photon incident on
// an electron at rest. The photon energy is measured in that rest frame.
// Positrons have the same cross section by charge conjugation.
class InverseComptonCrossSection {
public:
  virtual ~InverseComptonCrossSection() = default;

  virtual std::string_view id() const noexcept = 0;
  virtual double
  cross_section_cm2(double rest_frame_photon_energy_eV) const = 0;
};

} // namespace gnuprop::physics
