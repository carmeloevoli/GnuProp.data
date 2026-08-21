#pragma once

#include <string_view>

namespace gnuprop::physics {

// Angle-averaged differential inverse-Compton kernel for one ultra-relativistic
// electron or positron in a monoenergetic isotropic photon field.
class InverseComptonSecondaryModel {
public:
  virtual ~InverseComptonSecondaryModel() = default;

  virtual std::string_view id() const noexcept = 0;

  // Differential cross section with respect to the outgoing photon energy.
  // All energies are local proper energies. Units are cm^2 eV^-1.
  virtual double differential_cross_section_cm2_per_eV(
      double lepton_energy_eV, double target_photon_energy_eV,
      double outgoing_photon_energy_eV) const = 0;
};

} // namespace gnuprop::physics
