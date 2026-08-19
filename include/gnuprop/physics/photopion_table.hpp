#pragma once

#include "gnuprop/data/table.hpp"
#include "gnuprop/physics/photopion_continuous_losses.hpp"

#include <functional>
#include <string>
#include <vector>

namespace gnuprop::physics {

struct NamedPhotonField {
  std::string name;
  std::reference_wrapper<const PhotonField> field;
};

data::Table make_photopion_continuous_loss_table(
    const std::vector<double>& nucleon_energies_eV,
    const std::vector<double>& redshifts,
    const PhotoPionContinuousLosses& losses,
    const std::vector<NamedPhotonField>& photon_fields,
    data::Table::Metadata metadata = {});

} // namespace gnuprop::physics

