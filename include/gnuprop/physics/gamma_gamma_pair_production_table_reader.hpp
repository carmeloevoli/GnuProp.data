#pragma once

#include "gnuprop/data/table.hpp"

#include <filesystem>
#include <string_view>
#include <utility>

namespace gnuprop::physics {

// Validated reader/interpolator for gamma-gamma-pair-production-rate-v1.
class GammaGammaPairProductionTable {
public:
  explicit GammaGammaPairProductionTable(data::Table table);

  static GammaGammaPairProductionTable
  read(const std::filesystem::path &path);

  // Accepts the physical fraction x in (0,1), maps it to min(x,1-x), and
  // returns the inclusive electron+positron production rate.
  double production_rate(std::string_view photon_field_component,
                         double gamma_energy_eV,
                         double lepton_energy_fraction,
                         double redshift) const;

  std::pair<double, double> redshift_range() const;
  std::pair<double, double> symmetric_fraction_range() const;
  std::pair<double, double> gamma_energy_range_eV() const;

  const data::Table &table() const noexcept { return table_; }

private:
  std::size_t field_index(std::string_view component) const;

  data::Table table_;
};

} // namespace gnuprop::physics
