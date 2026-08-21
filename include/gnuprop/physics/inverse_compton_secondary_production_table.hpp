#pragma once

#include "gnuprop/data/table.hpp"
#include "gnuprop/physics/inverse_compton_secondary_production.hpp"

#include <functional>
#include <string>
#include <vector>

namespace gnuprop::physics {

struct NamedInverseComptonSecondaryPhotonField {
  std::string name;
  std::reference_wrapper<const PhotonField> field;
};

// Photon and scattered-lepton source kernels on (z,o,E_e), where
// o=y/(1-y). For photons y=E_gamma/E_e; for leptons y=1-E'_e/E_e.
data::Table make_inverse_compton_secondary_production_table(
    const std::vector<double>& redshifts,
    const std::vector<double>& energy_transfer_odds,
    const std::vector<double>& parent_lepton_energies_eV,
    const InverseComptonSecondaryProduction& production,
    const std::vector<NamedInverseComptonSecondaryPhotonField>& photon_fields,
    data::Table::Metadata metadata = {});

} // namespace gnuprop::physics
