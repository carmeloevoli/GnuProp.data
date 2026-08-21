#pragma once

#include "gnuprop/data/table.hpp"
#include "gnuprop/physics/gamma_gamma_pair_production.hpp"

#include <functional>
#include <string>
#include <vector>

namespace gnuprop::physics {

struct NamedGammaGammaPairProductionPhotonField {
  std::string name;
  std::reference_wrapper<const PhotonField> field;
};

// Stores the inclusive e-+e+ production kernel on (z,u,E_gamma), where
// u=min(E_lepton/E_gamma,1-E_lepton/E_gamma). The four radiation components
// remain separate so the publisher can form only physically valid sums.
data::Table make_gamma_gamma_pair_production_table(
    const std::vector<double> &redshifts,
    const std::vector<double> &symmetric_lepton_energy_fractions,
    const std::vector<double> &gamma_energies_eV,
    const GammaGammaPairProductionRates &rates,
    const std::vector<NamedGammaGammaPairProductionPhotonField> &photon_fields,
    data::Table::Metadata metadata = {});

} // namespace gnuprop::physics
