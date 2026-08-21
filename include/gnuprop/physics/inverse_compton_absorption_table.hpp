#pragma once

#include "gnuprop/data/table.hpp"
#include "gnuprop/physics/inverse_compton_absorption.hpp"

#include <functional>
#include <string>
#include <vector>

namespace gnuprop::physics {

struct NamedInverseComptonPhotonField {
  std::string name;
  std::reference_wrapper<const PhotonField> field;
};

// Local per-lepton scattering rates on (local lepton energy, redshift). The
// same rate applies to e-, e+, and a distribution storing their sum.
data::Table make_inverse_compton_absorption_rate_table(
    const std::vector<double> &local_lepton_energies_eV,
    const std::vector<double> &redshifts,
    const InverseComptonAbsorptionRates &rates,
    const std::vector<NamedInverseComptonPhotonField> &photon_fields,
    data::Table::Metadata metadata = {});

} // namespace gnuprop::physics
