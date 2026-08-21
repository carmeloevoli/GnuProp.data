#pragma once

#include "gnuprop/data/table.hpp"

#include <cstddef>
#include <filesystem>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace gnuprop::data {

// Reader and interpolator for the files distributed to propagation codes.
//
// A scalar transport table contains one physical quantity and one field named
// "value". Its one, two, or three axes are stored once and the dense value
// array follows with the last axis varying fastest. Generator master tables may
// contain several components; published tables deliberately do not.
class ScalarTransportTable {
public:
  explicit ScalarTransportTable(Table table);

  static ScalarTransportTable read(const std::filesystem::path& path);

  // Allocation-free overloads for the ranks used by the transport tables.
  double value(double x) const;
  double value(double x, double y) const;
  double value(double x, double y, double z) const;
  double value(const std::vector<double>& coordinates) const;

  // Check the semantic identity once when wiring a table into a solver. An
  // empty expected_secondary means that no secondary particle is expected.
  void require_identity(std::string_view expected_quantity_id,
                        std::string_view expected_projectile,
                        std::string_view expected_target_photon_field,
                        std::string_view expected_secondary = {}) const;

  std::size_t rank() const noexcept { return table_.axes().size(); }
  std::pair<double, double> axis_range(std::size_t axis) const;
  std::size_t axis_size(std::size_t axis) const;
  // dx for a linear axis, d(ln x) for a logarithmic axis.
  double axis_coordinate_step(std::size_t axis) const;

  const std::string& quantity_id() const noexcept { return quantity_id_; }
  const std::string& projectile() const noexcept { return projectile_; }
  const std::string& target_photon_field() const noexcept {
    return target_photon_field_;
  }
  const std::string& secondary() const noexcept { return secondary_; }
  const Table& table() const noexcept { return table_; }

private:
  struct AxisLookup {
    double minimum = 0.0;
    double maximum = 0.0;
    double transformed_minimum = 0.0;
    double step = 0.0;
    double inverse_step = 0.0;
    std::size_t extent = 0;
    bool logarithmic = false;
  };

  struct Bracket {
    std::size_t lower = 0;
    double fraction = 0.0;
  };

  Bracket bracket(std::size_t axis, double coordinate) const;
  double evaluate(const double* coordinates, std::size_t count) const;

  Table table_;
  std::vector<AxisLookup> axis_lookups_;
  std::vector<double> logarithmic_values_;
  std::string quantity_id_;
  std::string projectile_;
  std::string target_photon_field_;
  std::string secondary_;
};

} // namespace gnuprop::data
