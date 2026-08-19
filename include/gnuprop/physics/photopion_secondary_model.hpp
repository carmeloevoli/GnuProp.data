#pragma once

#include <string_view>
#include <vector>

namespace gnuprop::physics {

enum class PhotoPionSecondary {
  gamma,
  electron,
  positron,
  electron_neutrino,
  electron_antineutrino,
  muon_neutrino,
  muon_antineutrino,
  all_neutrinos,
};

std::string_view photo_pion_secondary_name(PhotoPionSecondary secondary);

// Angle-averaged inclusive photomeson production kernel Phi(eta,x), where
// eta=4 epsilon E_p/m_p^2 and x=E_secondary/E_p. Phi has units cm^3 s^-1.
class PhotoPionSecondaryProductionModel {
public:
  virtual ~PhotoPionSecondaryProductionModel() = default;

  virtual std::string_view id() const noexcept = 0;
  virtual double production_kernel_cm3_per_s(PhotoPionSecondary secondary,
                                             double eta,
                                             double energy_fraction) const = 0;

  // Integration breakpoints in eta. They include the full supported domain
  // and any tabulated/interpolation boundaries at which the kernel can change
  // derivative or analytic branch.
  virtual std::vector<double> integration_breakpoints_eta() const = 0;
};

} // namespace gnuprop::physics
