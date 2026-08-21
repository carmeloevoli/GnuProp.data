#pragma once

#include "gnuprop/data/table.hpp"
#include "gnuprop/physics/gamma_gamma_optical_depth.hpp"

#include <functional>
#include <string>
#include <vector>

namespace gnuprop::physics {

struct NamedOpticalDepthPhotonField {
  std::string name;
  std::reference_wrapper<const PhotonField> field;
};

// Produces component optical depths. Alternative EBL models are intentionally
// not summed; a consumer combines tau_cmb with exactly one selected EBL field.
data::Table make_gamma_gamma_optical_depth_table(
    const std::vector<double> &observed_gamma_energies_eV,
    const std::vector<double> &source_redshifts,
    const GammaGammaOpticalDepth &optical_depth,
    const std::vector<NamedOpticalDepthPhotonField> &photon_fields,
    data::Table::Metadata metadata = {});

// Produces local gamma-ray destruction rates Gamma=c/lambda on axes
// (local_gamma_energy, redshift). This is the quantity required by a
// differential transport equation; it contains no cosmological dt/dz factor.
data::Table make_gamma_gamma_absorption_rate_table(
    const std::vector<double> &local_gamma_energies_eV,
    const std::vector<double> &redshifts,
    const GammaGammaOpticalDepth &interaction,
    const std::vector<NamedOpticalDepthPhotonField> &photon_fields,
    data::Table::Metadata metadata = {});

} // namespace gnuprop::physics
