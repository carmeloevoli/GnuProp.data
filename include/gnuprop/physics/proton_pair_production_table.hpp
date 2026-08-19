#pragma once

#include "gnuprop/data/table.hpp"
#include "gnuprop/physics/proton_pair_production_losses.hpp"

#include <functional>
#include <string>
#include <vector>

namespace gnuprop::physics {

struct NamedPairProductionPhotonField {
  std::string name;
  std::reference_wrapper<const PhotonField> field;
};

// Produces separate component rates. A consumer adds beta_cmb to exactly one
// selected EBL model; the two EBL alternatives are not summed together.
data::Table make_proton_pair_production_table(
    const std::vector<double> &proton_energies_eV,
    const std::vector<double> &redshifts,
    const ProtonPairProductionContinuousLosses &losses,
    const std::vector<NamedPairProductionPhotonField> &photon_fields,
    data::Table::Metadata metadata = {});

} // namespace gnuprop::physics
