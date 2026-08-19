#pragma once

#include "gnuprop/physics/pair_production_model.hpp"
#include "gnuprop/physics/photon_field.hpp"

#include <string>

namespace gnuprop::physics {

struct ProtonPairProductionIntegrationSettings {
  // Maximum interval width in ln(local target-photon energy).
  double maximum_log_energy_step = 0.5;
};

// Computes beta_p = -(1/E_p) dE_p/dt for Bethe-Heitler pair production by a
// proton in an isotropic radiation field. The returned rate is in s^-1 of
// local proper time; no cosmological expansion factor is included.
class ProtonPairProductionContinuousLosses {
public:
  explicit ProtonPairProductionContinuousLosses(
      const PairProductionLossKernel &kernel,
      ProtonPairProductionIntegrationSettings settings = {});

  double fractional_loss_rate(double proton_lorentz_factor, double redshift,
                              const PhotonField &photon_field) const;

  const std::string &kernel_id() const noexcept { return kernel_id_; }
  const ProtonPairProductionIntegrationSettings &settings() const noexcept {
    return settings_;
  }

private:
  const PairProductionLossKernel &kernel_;
  ProtonPairProductionIntegrationSettings settings_;
  std::string kernel_id_;
};

} // namespace gnuprop::physics
