#pragma once

#include "gnuprop/data/table.hpp"
#include "gnuprop/physics/photopion_secondary_model.hpp"

#include <filesystem>
#include <string_view>

namespace gnuprop::physics {

// Validated reader/interpolator for photopion-secondary-production-rate-v1.
class PhotoPionSecondaryProductionTable {
public:
  explicit PhotoPionSecondaryProductionTable(data::Table table);

  static PhotoPionSecondaryProductionTable
  read(const std::filesystem::path &path);

  double production_rate(PhotoPionSecondary secondary,
                         std::string_view photon_field_component,
                         double proton_energy_eV,
                         double secondary_energy_fraction,
                         double redshift) const;

  const data::Table &table() const noexcept { return table_; }

private:
  std::size_t field_index(PhotoPionSecondary secondary,
                          std::string_view component) const;

  data::Table table_;
};

} // namespace gnuprop::physics
