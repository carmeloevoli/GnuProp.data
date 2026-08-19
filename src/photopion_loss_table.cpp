#include "gnuprop/physics/photopion_loss_table.hpp"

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

Bracket bracket(double value, const std::vector<double>& nodes,
                bool logarithmic) {
  if (!std::isfinite(value) || value < nodes.front() || value > nodes.back()) {
    throw std::out_of_range("table interpolation point is outside an axis domain");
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
  return {lower, (value - nodes[lower]) /
                     (nodes[lower + 1] - nodes[lower])};
}

double bilinear(const std::array<double, 4>& values, double x, double y) {
  const auto lower = values[0] + y * (values[1] - values[0]);
  const auto upper = values[2] + y * (values[3] - values[2]);
  return lower + x * (upper - lower);
}

void require_axis(const data::Axis& axis, std::string_view name,
                  std::string_view unit, data::AxisScale scale) {
  if (axis.name() != name || axis.unit() != unit || axis.scale() != scale ||
      axis.nodes().size() < 2) {
    throw std::invalid_argument("invalid axis in photopion loss table: expected '" +
                                std::string(name) + "'");
  }
}

} // namespace

PhotoPionLossTable::PhotoPionLossTable(data::Table table)
    : table_(std::move(table)) {
  const auto schema = table_.metadata().find("schema");
  if (schema == table_.metadata().end() ||
      schema->second != "photopion-continuous-loss-v1") {
    throw std::invalid_argument("table is not a photopion-continuous-loss-v1 table");
  }
  if (table_.axes().size() != 2) {
    throw std::invalid_argument("photopion loss table must have exactly two axes");
  }
  require_axis(table_.axes()[0], "nucleon_energy", "eV",
               data::AxisScale::logarithmic);
  require_axis(table_.axes()[1], "redshift", "1", data::AxisScale::linear);

  constexpr std::array<std::string_view, 6> required_fields = {
      "proton_beta_cmb",  "proton_beta_ebl",  "proton_beta_total",
      "neutron_beta_cmb", "neutron_beta_ebl", "neutron_beta_total"};
  if (table_.fields().size() != required_fields.size()) {
    throw std::invalid_argument("photopion loss table must have exactly six fields");
  }
  for (std::size_t field = 0; field < required_fields.size(); ++field) {
    if (table_.fields()[field].name() != required_fields[field] ||
        table_.fields()[field].unit() != "s^-1") {
      throw std::invalid_argument("invalid field layout in photopion loss table");
    }
  }
}

PhotoPionLossTable PhotoPionLossTable::read(
    const std::filesystem::path& path) {
  return PhotoPionLossTable(data::read_binary_table(path));
}

std::size_t PhotoPionLossTable::field_index(
    Nucleon projectile, std::string_view component) const {
  std::size_t component_index{};
  if (component == "cmb") {
    component_index = 0;
  } else if (component == "ebl") {
    component_index = 1;
  } else if (component == "total") {
    component_index = 2;
  } else {
    throw std::invalid_argument("unknown photopion loss component '" +
                                std::string(component) + "'");
  }
  return (projectile == Nucleon::proton ? 0U : 3U) + component_index;
}

double PhotoPionLossTable::fractional_loss_rate(
    Nucleon projectile, std::string_view component, double nucleon_energy_eV,
    double redshift) const {
  const auto energy = bracket(nucleon_energy_eV, table_.axes()[0].nodes(), true);
  const auto z = bracket(redshift, table_.axes()[1].nodes(), false);
  const auto z_extent = table_.axes()[1].nodes().size();
  const auto& values = table_.fields()[field_index(projectile, component)].values();
  const auto lower_left = energy.lower * z_extent + z.lower;
  const auto upper_left = (energy.lower + 1) * z_extent + z.lower;
  std::array<double, 4> corners = {
      values[lower_left], values[lower_left + 1], values[upper_left],
      values[upper_left + 1]};

  const auto all_positive = std::all_of(corners.begin(), corners.end(),
                                        [](double value) { return value > 0.0; });
  if (all_positive) {
    for (auto& value : corners) {
      value = std::log(value);
    }
    return std::exp(bilinear(corners, energy.fraction, z.fraction));
  }
  return std::max(0.0, bilinear(corners, energy.fraction, z.fraction));
}

} // namespace gnuprop::physics

