#pragma once

#include "gnuprop/physics/inverse_compton_secondary_model.hpp"
#include "gnuprop/physics/photon_field.hpp"

#include <string>
#include <vector>

namespace gnuprop::physics {

struct InverseComptonSecondaryIntegrationSettings {
  double maximum_log_energy_step = 0.25;
  double zero_support_relative_floor = 1.0e-12;
};

struct InverseComptonSecondaryRates {
  std::vector<double> gamma_s_inverse;
  std::vector<double> lepton_s_inverse;
};

// Target-photon quadrature prepared once and reusable for every parent energy.
class PreparedInverseComptonTarget {
public:
  InverseComptonSecondaryRates
  production_rates(const std::vector<double>& energy_transfer_odds,
                   double parent_lepton_energy_eV) const;

private:
  friend class InverseComptonSecondaryProduction;
  PreparedInverseComptonTarget(
      const InverseComptonSecondaryModel& model,
      InverseComptonSecondaryIntegrationSettings settings, double redshift,
      const PhotonField& photon_field);

  const InverseComptonSecondaryModel& model_;
  const PhotonField& photon_field_;
  InverseComptonSecondaryIntegrationSettings settings_;
  double redshift_;
  std::pair<double, double> photon_support_eV_;
  std::vector<double> panel_log_lower_;
  std::vector<double> panel_log_upper_;
  std::vector<double> target_energies_eV_;
  std::vector<double> target_weights_cm3_;
};

class InverseComptonSecondaryProduction {
public:
  explicit InverseComptonSecondaryProduction(
      const InverseComptonSecondaryModel& model,
      InverseComptonSecondaryIntegrationSettings settings = {});

  PreparedInverseComptonTarget
  prepare_target(double redshift, const PhotonField& photon_field) const;

  InverseComptonSecondaryRates
  production_rates(const std::vector<double>& energy_transfer_odds,
                   double parent_lepton_energy_eV, double redshift,
                   const PhotonField& photon_field) const;

  const std::string& model_id() const noexcept { return model_id_; }
  const InverseComptonSecondaryIntegrationSettings& settings() const noexcept {
    return settings_;
  }

private:
  const InverseComptonSecondaryModel& model_;
  InverseComptonSecondaryIntegrationSettings settings_;
  std::string model_id_;
};

} // namespace gnuprop::physics
