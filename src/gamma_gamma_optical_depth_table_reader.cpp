#include "gnuprop/physics/gamma_gamma_optical_depth_table_reader.hpp"

#include "gnuprop/data/binary_table.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

namespace gnuprop::physics {
namespace {

struct Bracket {
  std::size_t lower;
  double fraction;
};

Bracket bracket(double value, const std::vector<double> &nodes,
                bool logarithmic) {
  if (!std::isfinite(value) || value < nodes.front() || value > nodes.back()) {
    throw std::out_of_range(
        "optical-depth interpolation point is outside an axis domain");
  }
  if (value == nodes.back()) {
    return {nodes.size() - 2, 1.0};
  }
  const auto upper = std::upper_bound(nodes.begin(), nodes.end(), value);
  const auto lower = static_cast<std::size_t>(upper - nodes.begin() - 1);
  if (logarithmic) {
    return {lower, std::log(value / nodes[lower]) /
                       std::log(nodes[lower + 1] / nodes[lower])};
  }
  return {lower, (value - nodes[lower]) / (nodes[lower + 1] - nodes[lower])};
}

double bilinear(const std::array<double, 4> &values, double x, double y) {
  const auto lower = values[0] + y * (values[1] - values[0]);
  const auto upper = values[2] + y * (values[3] - values[2]);
  return lower + x * (upper - lower);
}

void require_axis(const data::Axis &axis, std::string_view name,
                  std::string_view unit, data::AxisScale scale) {
  if (axis.name() != name || axis.unit() != unit || axis.scale() != scale ||
      axis.nodes().size() < 2) {
    throw std::invalid_argument(
        "invalid axis in gamma-gamma optical-depth table: expected '" +
        std::string(name) + "'");
  }
}

} // namespace

GammaGammaOpticalDepthTable::GammaGammaOpticalDepthTable(data::Table table)
    : table_(std::move(table)) {
  const auto schema = table_.metadata().find("schema");
  if (schema == table_.metadata().end() ||
      schema->second != "gamma-gamma-optical-depth-v2") {
    throw std::invalid_argument(
        "table is not a gamma-gamma-optical-depth-v2 table");
  }
  if (table_.axes().size() != 2) {
    throw std::invalid_argument(
        "gamma-gamma optical-depth table must have exactly two axes");
  }
  require_axis(table_.axes()[0], "observed_gamma_energy", "eV",
               data::AxisScale::logarithmic);
  require_axis(table_.axes()[1], "source_redshift", "1",
               data::AxisScale::linear);
  const auto gamma_energy_convention =
      table_.metadata().find("gamma_energy_convention");
  if (gamma_energy_convention == table_.metadata().end() ||
      gamma_energy_convention->second !=
          "observed at z=0; local energy is E_observed*(1+z)") {
    throw std::invalid_argument(
        "gamma-gamma table has an unsupported gamma-ray energy convention");
  }
  const auto target_convention =
      table_.metadata().find("target_photon_convention");
  if (target_convention == table_.metadata().end() ||
      target_convention->second !=
          "local proper photon energy and physical spectral density at z") {
    throw std::invalid_argument(
        "gamma-gamma table has an unsupported target-photon convention");
  }

  constexpr std::array<std::string_view, 4> required_fields = {
      "tau_cmb", "tau_saldana2021", "tau_dominguez2011", "tau_nitu2021"};
  if (table_.fields().size() != required_fields.size()) {
    throw std::invalid_argument(
        "gamma-gamma optical-depth table must have exactly four fields");
  }
  for (std::size_t field = 0; field < required_fields.size(); ++field) {
    if (table_.fields()[field].name() != required_fields[field] ||
        table_.fields()[field].unit() != "1") {
      throw std::invalid_argument(
          "invalid field layout in gamma-gamma optical-depth table");
    }
    const auto &values = table_.fields()[field].values();
    const auto redshift_count = table_.axes()[1].nodes().size();
    for (std::size_t energy = 0; energy < table_.axes()[0].nodes().size();
         ++energy) {
      const auto offset = energy * redshift_count;
      if (table_.axes()[1].nodes().front() == 0.0 && values[offset] != 0.0) {
        throw std::invalid_argument(
            "gamma-gamma optical depth must vanish at source redshift zero");
      }
      for (std::size_t redshift = 0; redshift < redshift_count; ++redshift) {
        const auto value = values[offset + redshift];
        if (value < 0.0 ||
            (redshift > 0 && value < values[offset + redshift - 1])) {
          throw std::invalid_argument(
              "gamma-gamma optical depth must be non-negative and "
              "non-decreasing in source redshift");
        }
      }
    }
  }
}

GammaGammaOpticalDepthTable
GammaGammaOpticalDepthTable::read(const std::filesystem::path &path) {
  return GammaGammaOpticalDepthTable(data::read_binary_table(path));
}

std::size_t
GammaGammaOpticalDepthTable::field_index(std::string_view component) const {
  if (component == "cmb") {
    return 0;
  }
  if (component == "saldana2021") {
    return 1;
  }
  if (component == "dominguez2011") {
    return 2;
  }
  if (component == "nitu2021") {
    return 3;
  }
  throw std::invalid_argument("unknown gamma-gamma component '" +
                              std::string(component) + "'");
}

double
GammaGammaOpticalDepthTable::optical_depth(std::string_view component,
                                           double observed_gamma_energy_eV,
                                           double source_redshift) const {
  const auto energy =
      bracket(observed_gamma_energy_eV, table_.axes()[0].nodes(), true);
  const auto redshift =
      bracket(source_redshift, table_.axes()[1].nodes(), false);
  const auto redshift_extent = table_.axes()[1].nodes().size();
  const auto &values = table_.fields()[field_index(component)].values();
  const auto lower_left = energy.lower * redshift_extent + redshift.lower;
  const auto upper_left = (energy.lower + 1) * redshift_extent + redshift.lower;
  std::array<double, 4> corners = {values[lower_left], values[lower_left + 1],
                                   values[upper_left], values[upper_left + 1]};

  const auto all_positive = std::all_of(
      corners.begin(), corners.end(), [](double value) { return value > 0.0; });
  if (all_positive) {
    for (auto &value : corners) {
      value = std::log(value);
    }
    return std::exp(bilinear(corners, energy.fraction, redshift.fraction));
  }
  return std::max(0.0, bilinear(corners, energy.fraction, redshift.fraction));
}

} // namespace gnuprop::physics
