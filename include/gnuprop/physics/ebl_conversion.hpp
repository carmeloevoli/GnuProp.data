#pragma once

#include "gnuprop/data/table.hpp"

#include <filesystem>

namespace gnuprop::physics {

// Writes the canonical four-column, physical-density EBL representation:
//   z, E [eV], n(E,z) [m^-3 eV^-1], integral n/E^2 [m^-3 eV^-2].
// E is the local proper photon energy at the tabulated redshift z, not the
// energy that the same photon would have at z=0.
// The input table must use the schema documented in ebl-conversion.md.
void write_ebl_photon_field(const std::filesystem::path &path,
                            const data::Table &table);

} // namespace gnuprop::physics
