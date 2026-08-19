#pragma once

#include "gnuprop/physics/pair_production_model.hpp"

#include <string_view>

namespace gnuprop::physics {

// Fit to the isotropic-photon loss function phi(kappa) from equations
// (3.14)-(3.19) of Chodorowski, Zdziarski & Sikora, ApJ 400 (1992) 181.
class Chodorowski1992PairProductionKernel final
    : public PairProductionLossKernel {
public:
  std::string_view id() const noexcept override {
    return "Chodorowski-Zdziarski-Sikora-1992";
  }

  double dimensionless_loss_kernel(double kappa) const override;
};

} // namespace gnuprop::physics
