#pragma once

#include "gnuprop/data/table.hpp"
#include "gnuprop/physics/photopion_secondary_production.hpp"

#include <functional>
#include <string>
#include <vector>

namespace gnuprop::physics {

struct NamedPhotoPionProductionPhotonField {
  std::string name;
  std::reference_wrapper<const PhotonField> field;
};

// Produces the gamma and flavour-summed neutrino kernels required by
// PhotoPionCached-style transport. CMB and the two alternative EBL models are
// stored separately and are not summed by this function.
data::Table make_photopion_secondary_production_table(
    const std::vector<double> &redshifts,
    const std::vector<double> &secondary_energy_fractions,
    const std::vector<double> &proton_energies_eV,
    const PhotoPionSecondaryProductionRates &rates,
    const std::vector<NamedPhotoPionProductionPhotonField> &photon_fields,
    data::Table::Metadata metadata = {});

} // namespace gnuprop::physics
