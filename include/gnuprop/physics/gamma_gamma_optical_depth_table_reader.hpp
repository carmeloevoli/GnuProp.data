#pragma once

#include "gnuprop/data/table.hpp"

#include <filesystem>
#include <utility>
#include <string_view>

namespace gnuprop::physics {

// Validated reader/interpolator for gamma-gamma-optical-depth-v2 tables.
class GammaGammaOpticalDepthTable {
public:
  explicit GammaGammaOpticalDepthTable(data::Table table);

  static GammaGammaOpticalDepthTable read(const std::filesystem::path &path);

  double optical_depth(std::string_view component,
                       double observed_gamma_energy_eV,
                       double source_redshift) const;

  // Tabulated domain, as {lowest, highest} node. Interpolating outside it
  // throws, so a consumer stepping near an edge should test against these
  // rather than catch.
  std::pair<double, double> observed_gamma_energy_range_eV() const {
    return {table_.axes()[0].nodes().front(), table_.axes()[0].nodes().back()};
  }
  std::pair<double, double> source_redshift_range() const {
    return {table_.axes()[1].nodes().front(), table_.axes()[1].nodes().back()};
  }

  const data::Table &table() const noexcept { return table_; }

private:
  std::size_t field_index(std::string_view component) const;

  data::Table table_;
};

} // namespace gnuprop::physics
