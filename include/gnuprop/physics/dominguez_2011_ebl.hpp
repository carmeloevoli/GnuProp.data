#pragma once

#include "gnuprop/data/table.hpp"

#include <filesystem>

namespace gnuprop::physics {

// Converts the authors' fiducial comoving lambda*I_lambda table to the
// canonical physical photon-density representation.
data::Table convert_dominguez_2011_ebl(
    const std::filesystem::path &fiducial_intensity_path);

} // namespace gnuprop::physics
