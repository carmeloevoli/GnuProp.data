#include "gnuprop/physics/gamma_gamma_pair_production_table_reader.hpp"

#include "gnuprop/data/binary_table.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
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
        "gamma-gamma pair-production interpolation point is outside an axis "
        "domain");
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

double trilinear(const std::array<double, 8> &values, double z, double x,
                 double energy) {
  const auto along_energy = [energy](double lower, double upper) {
    return lower + energy * (upper - lower);
  };
  const auto z0x0 = along_energy(values[0], values[1]);
  const auto z0x1 = along_energy(values[2], values[3]);
  const auto z1x0 = along_energy(values[4], values[5]);
  const auto z1x1 = along_energy(values[6], values[7]);
  const auto z0 = z0x0 + x * (z0x1 - z0x0);
  const auto z1 = z1x0 + x * (z1x1 - z1x0);
  return z0 + z * (z1 - z0);
}

void require_axis(const data::Axis &axis, std::string_view name,
                  std::string_view unit, data::AxisScale scale) {
  if (axis.name() != name || axis.unit() != unit || axis.scale() != scale ||
      axis.nodes().size() < 2) {
    throw std::invalid_argument(
        "invalid axis in gamma-gamma pair-production table: expected '" +
        std::string(name) + "'");
  }
}

} // namespace

GammaGammaPairProductionTable::GammaGammaPairProductionTable(data::Table table)
    : table_(std::move(table)) {
  const auto schema = table_.metadata().find("schema");
  if (schema == table_.metadata().end() ||
      schema->second != "gamma-gamma-pair-production-rate-v1") {
    throw std::invalid_argument(
        "table is not a gamma-gamma-pair-production-rate-v1 table");
  }
  if (table_.axes().size() != 3) {
    throw std::invalid_argument(
        "gamma-gamma pair-production table must have exactly three axes");
  }
  require_axis(table_.axes()[0], "redshift", "1", data::AxisScale::linear);
  require_axis(table_.axes()[1], "symmetric_lepton_energy_fraction", "1",
               data::AxisScale::logarithmic);
  require_axis(table_.axes()[2], "gamma_energy", "eV",
               data::AxisScale::logarithmic);
  if (table_.axes()[0].nodes().front() < 0.0 ||
      table_.axes()[1].nodes().front() <= 0.0 ||
      table_.axes()[1].nodes().back() > 0.5 ||
      table_.axes()[2].nodes().front() <= 0.0) {
    throw std::invalid_argument(
        "gamma-gamma pair-production axes exceed their physical domains");
  }

  const auto rate_convention = table_.metadata().find("rate_convention");
  if (rate_convention == table_.metadata().end() ||
      rate_convention->second !=
          "local proper-time rate; electron and positron multiplicity "
          "included") {
    throw std::invalid_argument(
        "gamma-gamma pair-production table has an unsupported rate "
        "convention");
  }
  constexpr std::array<std::string_view, 4> required_fields = {
      "electron_positron_rate_cmb", "electron_positron_rate_saldana2021",
      "electron_positron_rate_dominguez2011",
      "electron_positron_rate_nitu2021"};
  if (table_.fields().size() != required_fields.size()) {
    throw std::invalid_argument(
        "gamma-gamma pair-production table must have exactly four fields");
  }
  for (std::size_t field = 0; field < required_fields.size(); ++field) {
    if (table_.fields()[field].name() != required_fields[field] ||
        table_.fields()[field].unit() != "s^-1") {
      throw std::invalid_argument(
          "invalid field layout in gamma-gamma pair-production table");
    }
    for (const auto value : table_.fields()[field].values()) {
      if (!std::isfinite(value) || value < 0.0) {
        throw std::invalid_argument(
            "gamma-gamma pair-production rate is invalid");
      }
    }
  }
}

GammaGammaPairProductionTable GammaGammaPairProductionTable::read(
    const std::filesystem::path &path) {
  return GammaGammaPairProductionTable(data::read_binary_table(path));
}

std::size_t GammaGammaPairProductionTable::field_index(
    std::string_view component) const {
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
  throw std::invalid_argument(
      "unknown gamma-gamma pair-production component '" +
      std::string(component) + "'");
}

double GammaGammaPairProductionTable::production_rate(
    std::string_view photon_field_component, double gamma_energy_eV,
    double lepton_energy_fraction, double redshift) const {
  if (!std::isfinite(lepton_energy_fraction) ||
      lepton_energy_fraction <= 0.0 || lepton_energy_fraction >= 1.0) {
    return 0.0;
  }
  auto symmetric =
      std::min(lepton_energy_fraction, 1.0 - lepton_energy_fraction);
  const auto minimum_stored = table_.axes()[1].nodes().front();
  if (symmetric < minimum_stored) {
    if (symmetric >=
        minimum_stored * (1.0 - 64.0 * std::numeric_limits<double>::epsilon())) {
      symmetric = minimum_stored;
    } else {
      return 0.0;
    }
  }
  const auto z = bracket(redshift, table_.axes()[0].nodes(), false);
  const auto fraction = bracket(symmetric, table_.axes()[1].nodes(), true);
  const auto energy = bracket(gamma_energy_eV, table_.axes()[2].nodes(), true);
  const auto fraction_extent = table_.axes()[1].nodes().size();
  const auto energy_extent = table_.axes()[2].nodes().size();
  const auto &values = table_.fields()[field_index(photon_field_component)]
                           .values();
  const auto index = [fraction_extent, energy_extent](std::size_t redshift_i,
                                                      std::size_t fraction_i,
                                                      std::size_t energy_i) {
    return (redshift_i * fraction_extent + fraction_i) * energy_extent +
           energy_i;
  };
  std::array<double, 8> corners = {
      values[index(z.lower, fraction.lower, energy.lower)],
      values[index(z.lower, fraction.lower, energy.lower + 1)],
      values[index(z.lower, fraction.lower + 1, energy.lower)],
      values[index(z.lower, fraction.lower + 1, energy.lower + 1)],
      values[index(z.lower + 1, fraction.lower, energy.lower)],
      values[index(z.lower + 1, fraction.lower, energy.lower + 1)],
      values[index(z.lower + 1, fraction.lower + 1, energy.lower)],
      values[index(z.lower + 1, fraction.lower + 1, energy.lower + 1)]};

  const auto all_positive = std::all_of(
      corners.begin(), corners.end(), [](double value) { return value > 0.0; });
  if (all_positive) {
    for (auto &value : corners) {
      value = std::log(value);
    }
    return std::exp(trilinear(corners, z.fraction, fraction.fraction,
                              energy.fraction));
  }
  return std::max(
      0.0,
      trilinear(corners, z.fraction, fraction.fraction, energy.fraction));
}

std::pair<double, double>
GammaGammaPairProductionTable::redshift_range() const {
  return {table_.axes()[0].nodes().front(), table_.axes()[0].nodes().back()};
}

std::pair<double, double>
GammaGammaPairProductionTable::symmetric_fraction_range() const {
  return {table_.axes()[1].nodes().front(), table_.axes()[1].nodes().back()};
}

std::pair<double, double>
GammaGammaPairProductionTable::gamma_energy_range_eV() const {
  return {table_.axes()[2].nodes().front(), table_.axes()[2].nodes().back()};
}

} // namespace gnuprop::physics
