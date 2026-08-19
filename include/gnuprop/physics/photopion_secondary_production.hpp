#pragma once

#include "gnuprop/physics/photon_field.hpp"
#include "gnuprop/physics/photopion_secondary_model.hpp"

#include <string>
#include <vector>

namespace gnuprop::physics {

struct PhotoPionProductionIntegrationSettings {
  // Maximum interval width in ln(eta), with all model breakpoints retained.
  double maximum_log_eta_step = 0.25;
};

struct PhotoPionGammaNeutrinoRates {
  std::vector<double> gamma_s_inverse;
  std::vector<double> all_neutrino_s_inverse;
};

// Precomputed Phi(eta,x) matrices for efficient evaluation on one x grid.
class PreparedPhotoPionProductionGrid {
public:
  PhotoPionGammaNeutrinoRates
  production_rates(double proton_energy_eV, double redshift,
                   const PhotonField &photon_field) const;

  const std::vector<double> &energy_fractions() const noexcept {
    return energy_fractions_;
  }

private:
  friend class PhotoPionSecondaryProductionRates;
  PreparedPhotoPionProductionGrid(
      const PhotoPionSecondaryProductionModel &model,
      const std::vector<double> &energy_fractions,
      PhotoPionProductionIntegrationSettings settings);

  std::vector<double> energy_fractions_;
  std::vector<double> eta_nodes_;
  std::vector<double> integration_weights_;
  std::vector<double> gamma_kernels_;
  std::vector<double> all_neutrino_kernels_;
};

// Computes R_i(E_p,x,z) = integral d epsilon n(epsilon,z) Phi_i(eta,x).
// R has unit s^-1 and is the transport kernel appearing under dE_p/E_p.
class PhotoPionSecondaryProductionRates {
public:
  explicit PhotoPionSecondaryProductionRates(
      const PhotoPionSecondaryProductionModel &model,
      PhotoPionProductionIntegrationSettings settings = {});

  double production_rate(PhotoPionSecondary secondary,
                         double secondary_energy_fraction,
                         double proton_energy_eV, double redshift,
                         const PhotonField &photon_field) const;

  PreparedPhotoPionProductionGrid
  prepare(const std::vector<double> &energy_fractions) const;

  const std::string &model_id() const noexcept { return model_id_; }
  const PhotoPionProductionIntegrationSettings &settings() const noexcept {
    return settings_;
  }

private:
  const PhotoPionSecondaryProductionModel &model_;
  PhotoPionProductionIntegrationSettings settings_;
  std::string model_id_;
};

} // namespace gnuprop::physics
