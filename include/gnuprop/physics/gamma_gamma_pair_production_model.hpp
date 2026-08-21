#pragma once

#include <string_view>

namespace gnuprop::physics {

// Differential cross section for gamma + gamma -> e- + e+ in an isotropic
// target photon field. Energies are local/proper total energies.
class GammaGammaPairProductionModel {
public:
  virtual ~GammaGammaPairProductionModel() = default;

  virtual std::string_view id() const noexcept = 0;

  // Cross section for either one of the charge-conjugate leptons. The two
  // spectra are identical; this method does not include a factor of two.
  virtual double differential_cross_section_cm2_per_eV(
      double gamma_energy_eV, double target_photon_energy_eV,
      double lepton_energy_eV) const = 0;

  // d sigma / d x, where x=E_lepton/E_gamma. Kept as a separate virtual
  // operation so implementations can avoid an inaccurate multiply of a
  // poorly conditioned d sigma / d E expression.
  virtual double differential_cross_section_cm2_per_fraction(
      double gamma_energy_eV, double target_photon_energy_eV,
      double lepton_energy_fraction) const = 0;

  // Exact moving threshold for a requested lepton energy fraction.
  virtual double minimum_target_photon_energy_eV(
      double gamma_energy_eV, double lepton_energy_fraction) const = 0;
};

} // namespace gnuprop::physics
