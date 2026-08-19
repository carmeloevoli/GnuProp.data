#pragma once

#include <string_view>
#include <vector>

namespace gnuprop::physics {

enum class Nucleon {
  proton,
  neutron,
};

// Inclusive cross section as a function of photon energy in the projectile
// nucleon rest frame. Implementations provide their native nodes so the loss
// integrator resolves every feature in a tabulated cross section.
class PhotoPionCrossSection {
public:
  virtual ~PhotoPionCrossSection() = default;

  virtual std::string_view id() const noexcept = 0;
  virtual const std::vector<double>& rest_frame_energy_nodes(
      Nucleon projectile) const noexcept = 0;
  virtual double cross_section_cm2(Nucleon projectile,
                                   double rest_frame_photon_energy_eV) const = 0;
};

class PhotoPionInelasticity {
public:
  virtual ~PhotoPionInelasticity() = default;

  virtual std::string_view id() const noexcept = 0;
  virtual double mean_inelasticity(
      Nucleon projectile,
      double rest_frame_photon_energy_eV) const = 0;
};

} // namespace gnuprop::physics
