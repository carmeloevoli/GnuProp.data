#pragma once

#include <string_view>

namespace gnuprop::physics {

// Dimensionless angle-integrated energy-loss kernel for Bethe-Heitler pair
// production in an isotropic photon field.
class PairProductionLossKernel {
public:
  virtual ~PairProductionLossKernel() = default;

  virtual std::string_view id() const noexcept = 0;
  virtual double dimensionless_loss_kernel(double kappa) const = 0;
};

} // namespace gnuprop::physics
