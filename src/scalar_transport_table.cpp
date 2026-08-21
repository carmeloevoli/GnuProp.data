#include "gnuprop/data/scalar_transport_table.hpp"

#include "gnuprop/data/binary_table.hpp"
#include "gnuprop/physics/constants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace gnuprop::data {
namespace {

constexpr const char* published_schema = "scalar-transport-table-v1";
constexpr const char* interpolation_contract = "hybrid-log-linear";

struct AxisSpec {
  const char* name;
  const char* unit;
  AxisScale scale;
};

struct QuantitySpec {
  const char* quantity_id;
  const char* source_schema;
  const char* unit;
  const char* projectile;
  std::array<AxisSpec, 3> axes;
  std::size_t rank;
  bool requires_secondary;
};

constexpr std::array<QuantitySpec, 8> quantity_specs = {{
    {"photopion_fractional_energy_loss_rate",
     "photopion-continuous-loss-v1", "s^-1", "", // proton or neutron
     {{{"nucleon_energy", "eV", AxisScale::logarithmic},
       {"redshift", "1", AxisScale::linear},
       {"", "", AxisScale::linear}}},
     2, false},
    {"bethe_heitler_fractional_energy_loss_rate",
     "proton-pair-production-continuous-loss-v1", "s^-1", "proton",
     {{{"proton_energy", "eV", AxisScale::logarithmic},
       {"redshift", "1", AxisScale::linear},
       {"", "", AxisScale::linear}}},
     2, false},
    {"gamma_gamma_optical_depth", "gamma-gamma-optical-depth-v2", "1",
     "gamma",
     {{{"observed_gamma_energy", "eV", AxisScale::logarithmic},
       {"source_redshift", "1", AxisScale::linear},
       {"", "", AxisScale::linear}}},
     2, false},
    {"gamma_gamma_absorption_rate", "gamma-gamma-absorption-rate-v1",
     "s^-1", "gamma",
     {{{"local_gamma_energy", "eV", AxisScale::logarithmic},
       {"redshift", "1", AxisScale::linear},
       {"", "", AxisScale::linear}}},
     2, false},
    {"photopion_secondary_production_rate",
     "photopion-secondary-production-rate-v1", "s^-1", "proton",
     {{{"redshift", "1", AxisScale::linear},
       {"secondary_energy_fraction", "1", AxisScale::logarithmic},
       {"proton_energy", "eV", AxisScale::logarithmic}}},
     3, true},
    {"gamma_gamma_pair_production_rate",
     "gamma-gamma-pair-production-rate-v1", "s^-1", "gamma",
     {{{"redshift", "1", AxisScale::linear},
       {"symmetric_lepton_energy_fraction", "1", AxisScale::logarithmic},
       {"gamma_energy", "eV", AxisScale::logarithmic}}},
     3, true},
    {"inverse_compton_absorption_rate",
     "inverse-compton-absorption-rate-v1", "s^-1", "electron_positron",
     {{{"local_lepton_energy", "eV", AxisScale::logarithmic},
       {"redshift", "1", AxisScale::linear},
       {"", "", AxisScale::linear}}},
     2, false},
    {"inverse_compton_secondary_production_rate",
     "inverse-compton-secondary-production-rate-v1", "s^-1",
     "electron_positron",
     {{{"redshift", "1", AxisScale::linear},
       {"energy_transfer_odds", "1", AxisScale::logarithmic},
       {"parent_lepton_energy", "eV", AxisScale::logarithmic}}},
     3, true},
}};

const std::string& require_metadata(const Table& table, const char* key) {
  const auto entry = table.metadata().find(key);
  if (entry == table.metadata().end() || entry->second.empty()) {
    throw std::invalid_argument(std::string("scalar transport table requires '") +
                                key + "' metadata");
  }
  return entry->second;
}

const QuantitySpec& find_quantity(const std::string& quantity_id) {
  const auto found = std::find_if(
      quantity_specs.begin(), quantity_specs.end(),
      [&quantity_id](const QuantitySpec& spec) {
        return quantity_id == spec.quantity_id;
      });
  if (found == quantity_specs.end()) {
    throw std::invalid_argument("unknown scalar transport quantity '" +
                                quantity_id + "'");
  }
  return *found;
}

void require_axis(const Axis& axis, const AxisSpec& spec) {
  if (axis.name() != spec.name || axis.unit() != spec.unit ||
      axis.scale() != spec.scale || axis.nodes().size() < 2) {
    throw std::invalid_argument(
        "invalid axis layout in scalar transport table: expected '" +
        std::string(spec.name) + " [" + spec.unit + "]'");
  }
}

std::string identity_text(std::string_view quantity,
                          std::string_view projectile,
                          std::string_view target,
                          std::string_view secondary) {
  auto result = std::string(quantity) + "/" + std::string(projectile);
  if (!secondary.empty()) {
    result += "->" + std::string(secondary);
  }
  return result + "/" + std::string(target);
}

} // namespace

ScalarTransportTable::ScalarTransportTable(Table table)
    : table_(std::move(table)) {
  const auto& schema = require_metadata(table_, "schema");
  if (schema != published_schema) {
    throw std::invalid_argument("table is not a scalar-transport-table-v1 table");
  }

  quantity_id_ = require_metadata(table_, "quantity_id");
  projectile_ = require_metadata(table_, "projectile");
  target_photon_field_ = require_metadata(table_, "target_photon_field");
  const auto& source_schema = require_metadata(table_, "source_schema");
  const auto& interpolation = require_metadata(table_, "value_interpolation");
  if (interpolation != interpolation_contract) {
    throw std::invalid_argument(
        "scalar transport table has an unsupported interpolation contract");
  }

  const auto& spec = find_quantity(quantity_id_);
  if (source_schema != spec.source_schema || table_.axes().size() != spec.rank) {
    throw std::invalid_argument(
        "scalar transport quantity does not match its source schema or rank");
  }
  if (*spec.projectile != '\0' && projectile_ != spec.projectile) {
    throw std::invalid_argument("scalar transport table has the wrong projectile");
  }
  if (quantity_id_ == "photopion_fractional_energy_loss_rate" &&
      projectile_ != "proton" && projectile_ != "neutron") {
    throw std::invalid_argument(
        "photopion loss projectile must be proton or neutron");
  }

  const auto secondary = table_.metadata().find("secondary");
  secondary_ = secondary == table_.metadata().end() ? std::string()
                                                    : secondary->second;
  if (spec.requires_secondary) {
    const auto valid_photopion =
        quantity_id_ == "photopion_secondary_production_rate" &&
        (secondary_ == "gamma" || secondary_ == "all_neutrinos");
    const auto valid_pair =
        quantity_id_ == "gamma_gamma_pair_production_rate" &&
        secondary_ == "electron_positron";
    const auto valid_inverse_compton =
        quantity_id_ == "inverse_compton_secondary_production_rate" &&
        (secondary_ == "gamma" || secondary_ == "electron_positron");
    if (!valid_photopion && !valid_pair && !valid_inverse_compton) {
      throw std::invalid_argument(
          "scalar production table declares an invalid secondary");
    }
  } else if (!secondary_.empty()) {
    throw std::invalid_argument(
        "scalar transport table declares a secondary for a non-production quantity");
  }

  for (std::size_t axis = 0; axis < spec.rank; ++axis) {
    require_axis(table_.axes()[axis], spec.axes[axis]);
  }
  if (quantity_id_ == "gamma_gamma_pair_production_rate") {
    const auto& rate_convention = require_metadata(table_, "rate_convention");
    if (rate_convention !=
            "local proper-time rate; electron and positron multiplicity "
            "included" ||
        table_.axes()[0].nodes().front() < 0.0 ||
        table_.axes()[1].nodes().back() > 0.5) {
      throw std::invalid_argument(
          "gamma-gamma pair table has an invalid domain or multiplicity "
          "convention");
    }
  }
  if (quantity_id_ == "inverse_compton_absorption_rate") {
    const auto &rate_convention = require_metadata(table_, "rate_convention");
    const auto &particle_convention =
        require_metadata(table_, "particle_convention");
    if (rate_convention !=
            "local proper-time destruction rate per lepton; no dt/dz factor" ||
        particle_convention !=
            "same rate for electron, positron, or their summed distribution; "
            "no factor two" ||
        table_.axes()[0].nodes().front() <
            gnuprop::physics::constants::electron_mass_eV) {
      throw std::invalid_argument(
          "inverse-Compton scalar table has an invalid particle or rate "
          "convention");
    }
  }
  if (quantity_id_ == "inverse_compton_secondary_production_rate") {
    const auto &rate_convention = require_metadata(table_, "rate_convention");
    const auto &particle_convention =
        require_metadata(table_, "particle_convention");
    const auto &transfer_definition =
        require_metadata(table_, "transfer_definition");
    const auto &secondary_mapping = require_metadata(
        table_, secondary_ == "gamma" ? "gamma_mapping" : "lepton_mapping");
    const auto expected_mapping = secondary_ == "gamma"
                                      ? "y=E_gamma/E_parent"
                                      : "y=1-E_lepton_out/E_parent";
    if (rate_convention !=
            "local proper-time rate per incident lepton; one photon and one "
            "charge-preserving outgoing lepton per scattering" ||
        particle_convention !=
            "same kernel for electron, positron, or their summed distribution; "
            "no factor two" ||
        transfer_definition != "o=y/(1-y), 0<y<1" ||
        secondary_mapping != expected_mapping ||
        table_.axes()[0].nodes().front() < 0.0 ||
        table_.axes()[1].nodes().front() <= 0.0 ||
        table_.axes()[2].nodes().front() < 1.0e9) {
      throw std::invalid_argument(
          "inverse-Compton secondary scalar table has an invalid convention "
          "or domain");
    }
  }
  if (table_.fields().size() != 1 || table_.fields()[0].name() != "value" ||
      table_.fields()[0].unit() != spec.unit) {
    throw std::invalid_argument(
        "scalar transport table must contain one correctly dimensioned 'value' field");
  }

  const auto& values = table_.fields()[0].values();
  if (std::any_of(values.begin(), values.end(),
                  [](double value) { return value < 0.0; })) {
    throw std::invalid_argument("scalar transport values cannot be negative");
  }

  axis_lookups_.reserve(table_.axes().size());
  for (const auto& axis : table_.axes()) {
    AxisLookup lookup;
    lookup.minimum = axis.nodes().front();
    lookup.maximum = axis.nodes().back();
    lookup.extent = axis.nodes().size();
    lookup.logarithmic = axis.scale() == AxisScale::logarithmic;
    const auto transform = [&lookup](double value) {
      return lookup.logarithmic ? std::log(value) : value;
    };
    lookup.transformed_minimum = transform(axis.nodes().front());
    const auto transformed_maximum = transform(axis.nodes().back());
    lookup.step =
        (transformed_maximum - lookup.transformed_minimum) /
        static_cast<double>(axis.nodes().size() - 1);
    lookup.inverse_step = 1.0 / lookup.step;
    const auto tolerance = 256.0 * std::numeric_limits<double>::epsilon();
    for (std::size_t index = 1; index + 1 < axis.nodes().size(); ++index) {
      const auto expected = lookup.transformed_minimum +
                            lookup.step * static_cast<double>(index);
      const auto actual = transform(axis.nodes()[index]);
      if (std::abs(actual - expected) >
          tolerance * std::max({1.0, std::abs(actual), std::abs(expected)})) {
        throw std::invalid_argument(
            "scalar transport table axes must be regular in their declared "
            "interpolation coordinates");
      }
    }
    axis_lookups_.push_back(std::move(lookup));
  }

  logarithmic_values_.reserve(values.size());
  for (const auto value : values) {
    logarithmic_values_.push_back(
        value > 0.0 ? std::log(value)
                    : std::numeric_limits<double>::quiet_NaN());
  }
}

ScalarTransportTable
ScalarTransportTable::read(const std::filesystem::path& path) {
  return ScalarTransportTable(read_binary_table(path));
}

ScalarTransportTable::Bracket
ScalarTransportTable::bracket(std::size_t axis_index, double coordinate) const {
  const auto& lookup = axis_lookups_[axis_index];
  if (!std::isfinite(coordinate) || coordinate < lookup.minimum ||
      coordinate > lookup.maximum) {
    throw std::out_of_range("scalar transport interpolation point is outside axis '" +
                            table_.axes()[axis_index].name() + "'");
  }
  if (coordinate == lookup.maximum) {
    return {lookup.extent - 2, 1.0};
  }

  const auto transformed =
      lookup.logarithmic ? std::log(coordinate) : coordinate;
  auto position =
      (transformed - lookup.transformed_minimum) * lookup.inverse_step;
  const auto nearest = std::round(position);
  const auto snap_tolerance =
      128.0 * std::numeric_limits<double>::epsilon() *
      std::max(1.0, std::abs(position));
  if (std::abs(position - nearest) <= snap_tolerance) {
    position = nearest;
  }
  auto lower = static_cast<std::size_t>(
      std::max(0.0, std::floor(std::max(0.0, position))));
  lower = std::min(lower, lookup.extent - 2);
  const auto fraction = position - static_cast<double>(lower);
  return {lower, std::clamp(fraction, 0.0, 1.0)};
}

double ScalarTransportTable::evaluate(const double* coordinates,
                                      std::size_t count) const {
  if (count != table_.axes().size()) {
    throw std::invalid_argument(
        "coordinate count does not match scalar transport table rank");
  }

  std::array<Bracket, 3> brackets{};
  for (std::size_t axis = 0; axis < count; ++axis) {
    brackets[axis] = bracket(axis, coordinates[axis]);
  }

  bool on_node = true;
  std::size_t node_flat = 0;
  for (std::size_t axis = 0; axis < count; ++axis) {
    const auto fraction = brackets[axis].fraction;
    on_node = on_node && (fraction == 0.0 || fraction == 1.0);
    node_flat = node_flat * axis_lookups_[axis].extent +
                brackets[axis].lower + (fraction == 1.0 ? 1U : 0U);
  }
  if (on_node) {
    return table_.fields()[0].values()[node_flat];
  }

  const auto corner_count = std::size_t{1} << count;
  bool all_positive = true;
  for (std::size_t corner = 0; corner < corner_count; ++corner) {
    std::size_t flat = 0;
    for (std::size_t axis = 0; axis < count; ++axis) {
      const auto upper = ((corner >> axis) & 1U) != 0U;
      flat = flat * axis_lookups_[axis].extent +
             brackets[axis].lower + (upper ? 1U : 0U);
    }
    all_positive = all_positive && std::isfinite(logarithmic_values_[flat]);
  }

  const auto& linear_values = table_.fields()[0].values();
  double result = 0.0;
  for (std::size_t corner = 0; corner < corner_count; ++corner) {
    std::size_t flat = 0;
    double weight = 1.0;
    for (std::size_t axis = 0; axis < count; ++axis) {
      const auto upper = ((corner >> axis) & 1U) != 0U;
      flat = flat * axis_lookups_[axis].extent +
             brackets[axis].lower + (upper ? 1U : 0U);
      weight *= upper ? brackets[axis].fraction
                      : 1.0 - brackets[axis].fraction;
    }
    result += weight *
              (all_positive ? logarithmic_values_[flat] : linear_values[flat]);
  }
  return all_positive ? std::exp(result) : std::max(0.0, result);
}

double ScalarTransportTable::value(double x) const { return evaluate(&x, 1); }

double ScalarTransportTable::value(double x, double y) const {
  const std::array<double, 2> coordinates = {x, y};
  return evaluate(coordinates.data(), coordinates.size());
}

double ScalarTransportTable::value(double x, double y, double z) const {
  const std::array<double, 3> coordinates = {x, y, z};
  return evaluate(coordinates.data(), coordinates.size());
}

double
ScalarTransportTable::value(const std::vector<double>& coordinates) const {
  return evaluate(coordinates.data(), coordinates.size());
}

void ScalarTransportTable::require_identity(
    std::string_view expected_quantity_id,
    std::string_view expected_projectile,
    std::string_view expected_target_photon_field,
    std::string_view expected_secondary) const {
  if (quantity_id_ != expected_quantity_id || projectile_ != expected_projectile ||
      target_photon_field_ != expected_target_photon_field ||
      secondary_ != expected_secondary) {
    throw std::invalid_argument(
        "scalar transport table identity mismatch: expected " +
        identity_text(expected_quantity_id, expected_projectile,
                      expected_target_photon_field, expected_secondary) +
        ", found " +
        identity_text(quantity_id_, projectile_, target_photon_field_,
                      secondary_));
  }
}

std::pair<double, double>
ScalarTransportTable::axis_range(std::size_t axis) const {
  if (axis >= table_.axes().size()) {
    throw std::out_of_range("scalar transport axis index is out of range");
  }
  return {axis_lookups_[axis].minimum, axis_lookups_[axis].maximum};
}

std::size_t ScalarTransportTable::axis_size(std::size_t axis) const {
  if (axis >= axis_lookups_.size()) {
    throw std::out_of_range("scalar transport axis index is out of range");
  }
  return axis_lookups_[axis].extent;
}

double
ScalarTransportTable::axis_coordinate_step(std::size_t axis) const {
  if (axis >= axis_lookups_.size()) {
    throw std::out_of_range("scalar transport axis index is out of range");
  }
  return axis_lookups_[axis].step;
}

} // namespace gnuprop::data
