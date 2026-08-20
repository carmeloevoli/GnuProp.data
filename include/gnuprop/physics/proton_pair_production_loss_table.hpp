#pragma once

#include "gnuprop/data/table.hpp"

#include <filesystem>
#include <utility>
#include <string_view>

namespace gnuprop::physics {

// Validated reader/interpolator for the
// proton-pair-production-continuous-loss-v1 schema.
class ProtonPairProductionLossTable {
public:
  explicit ProtonPairProductionLossTable(data::Table table);

  static ProtonPairProductionLossTable read(const std::filesystem::path &path);

  double fractional_loss_rate(std::string_view component,
                              double proton_energy_eV, double redshift) const;

  // Tabulated domain, as {lowest, highest} node. Interpolating outside it
  // throws, so a consumer stepping near an edge should test against these
  // rather than catch.
  std::pair<double, double> proton_energy_range_eV() const {
    return {table_.axes()[0].nodes().front(), table_.axes()[0].nodes().back()};
  }
  std::pair<double, double> redshift_range() const {
    return {table_.axes()[1].nodes().front(), table_.axes()[1].nodes().back()};
  }

  const data::Table &table() const noexcept { return table_; }

private:
  std::size_t field_index(std::string_view component) const;

  data::Table table_;
};

} // namespace gnuprop::physics
