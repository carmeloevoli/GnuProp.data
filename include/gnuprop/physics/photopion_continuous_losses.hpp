#pragma once

#include "gnuprop/physics/photon_field.hpp"
#include "gnuprop/physics/photopion_model.hpp"

#include <array>
#include <string>
#include <vector>

namespace gnuprop::physics {

// Computes beta = -(1/E) dE/dt for photopion production in an isotropic
// radiation field. The returned rate is measured in s^-1 of local proper time.
class PhotoPionContinuousLosses {
public:
  PhotoPionContinuousLosses(const PhotoPionCrossSection& cross_section,
                            const PhotoPionInelasticity& inelasticity);

  double fractional_loss_rate(Nucleon projectile, double lorentz_factor,
                              double redshift,
                              const PhotonField& photon_field) const;

  const std::string& cross_section_id() const noexcept { return cross_section_id_; }
  const std::string& inelasticity_id() const noexcept { return inelasticity_id_; }

private:
  struct WeightedKernelPoint {
    double rest_frame_energy_eV;
    double weighted_kernel;
  };

  static std::size_t index(Nucleon projectile) noexcept;
  static std::vector<WeightedKernelPoint> build_kernel(
      Nucleon projectile, const PhotoPionCrossSection& cross_section,
      const PhotoPionInelasticity& inelasticity);

  std::array<std::vector<WeightedKernelPoint>, 2> kernels_;
  std::string cross_section_id_;
  std::string inelasticity_id_;
};

} // namespace gnuprop::physics

