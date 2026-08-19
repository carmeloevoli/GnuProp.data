#pragma once

#include "gnuprop/data/table.hpp"

#include <filesystem>
#include <string_view>

namespace gnuprop::physics {

// Validated reader/interpolator for gamma-gamma-optical-depth-v1 tables.
class GammaGammaOpticalDepthTable {
public:
  explicit GammaGammaOpticalDepthTable(data::Table table);

  static GammaGammaOpticalDepthTable read(const std::filesystem::path &path);

  double optical_depth(std::string_view component,
                       double observed_gamma_energy_eV,
                       double source_redshift) const;

  const data::Table &table() const noexcept { return table_; }

private:
  std::size_t field_index(std::string_view component) const;

  data::Table table_;
};

} // namespace gnuprop::physics
