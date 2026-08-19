#pragma once

#include "gnuprop/physics/photopion_model.hpp"

#include <string_view>

namespace gnuprop::physics {

// Smooth fit to mean inelasticities measured in dedicated SOPHIA simulations.
// It is an independent model and can be replaced by any implementation of
// PhotoPionInelasticity without changing the cross section or loss integrator.
class SophiaFitPhotoPionInelasticity final : public PhotoPionInelasticity {
public:
  std::string_view id() const noexcept override {
    return "SOPHIAfit-inelasticity-v1";
  }

  double mean_inelasticity(
      Nucleon projectile,
      double rest_frame_photon_energy_eV) const override;
};

} // namespace gnuprop::physics

