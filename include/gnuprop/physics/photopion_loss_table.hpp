#pragma once

#include "gnuprop/data/table.hpp"
#include "gnuprop/physics/photopion_model.hpp"

#include <filesystem>
#include <string_view>

namespace gnuprop::physics {

// Validated reader/interpolator for the photopion-continuous-loss-v1 schema.
// This is the downstream-facing API intended for propagation codes.
class PhotoPionLossTable {
public:
  explicit PhotoPionLossTable(data::Table table);

  static PhotoPionLossTable read(const std::filesystem::path& path);

  double fractional_loss_rate(Nucleon projectile,
                              std::string_view component,
                              double nucleon_energy_eV,
                              double redshift) const;

  const data::Table& table() const noexcept { return table_; }

private:
  std::size_t field_index(Nucleon projectile,
                          std::string_view component) const;

  data::Table table_;
};

} // namespace gnuprop::physics

