#pragma once

#include "gnuprop/physics/gamma_gamma_pair_production_model.hpp"
#include "gnuprop/physics/photon_field.hpp"

#include <string>
#include <vector>

namespace gnuprop::physics {

struct GammaGammaPairProductionIntegrationSettings {
  // Maximum interval width in ln(target photon energy). The exact moving
  // threshold for every energy fraction is always retained.
  double maximum_log_energy_step = 0.25;
};

class GammaGammaPairProductionRates {
public:
  explicit GammaGammaPairProductionRates(
      const GammaGammaPairProductionModel &model,
      GammaGammaPairProductionIntegrationSettings settings = {});

  // Production kernel for either one charge, under dE_gamma/E_gamma in the
  // transport source integral. Units are s^-1.
  double single_lepton_production_rate(
      double lepton_energy_fraction, double gamma_energy_eV, double redshift,
      const PhotonField &photon_field) const;

  // Inclusive e- + e+ production kernel. This is twice the single-charge
  // spectrum and is the quantity written to transport tables.
  double combined_lepton_production_rate(
      double lepton_energy_fraction, double gamma_energy_eV, double redshift,
      const PhotonField &photon_field) const;

  std::vector<double> combined_lepton_production_rates(
      const std::vector<double> &symmetric_lepton_energy_fractions,
      double gamma_energy_eV, double redshift,
      const PhotonField &photon_field) const;

  const std::string &model_id() const noexcept { return model_id_; }
  const GammaGammaPairProductionIntegrationSettings &settings() const noexcept {
    return settings_;
  }

private:
  const GammaGammaPairProductionModel &model_;
  GammaGammaPairProductionIntegrationSettings settings_;
  std::string model_id_;
};

} // namespace gnuprop::physics
