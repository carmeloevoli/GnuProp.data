#pragma once

#include "gnuprop/data/table.hpp"

#include <filesystem>

namespace gnuprop::physics {

// Converts the authors' comoving lambda*I_lambda table to the canonical
// physical photon-density representation.
data::Table
convert_saldana_2021_ebl(const std::filesystem::path &fiducial_intensity_path);

} // namespace gnuprop::physics
