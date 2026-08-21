#include "test_support.hpp"

#include "gnuprop/data/binary_table.hpp"

#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using gnuprop::data::Axis;
using gnuprop::data::AxisScale;
using gnuprop::data::BinaryReadLimits;
using gnuprop::data::Field;
using gnuprop::data::Table;

namespace {

Table example_table() {
  return Table(
      {Axis("energy", "eV", AxisScale::logarithmic, {1.0e17, 1.0e18}),
       Axis("redshift", "1", AxisScale::linear, {0.0, 1.0})},
      {Field("loss_rate", "s^-1", {0.0, 1.0, 2.0, 3.0}),
       Field("interaction_rate", "s^-1", {4.0, 5.0, 6.0, 7.0})},
      {{"generator", "unit-test"}, {"schema", "photopion-loss-v1"}});
}

std::string serialize(const Table& table) {
  std::ostringstream output(std::ios::binary);
  gnuprop::data::write_binary_table(output, table);
  return output.str();
}

Table deserialize(const std::string& bytes,
                  const BinaryReadLimits& limits = {}) {
  std::istringstream input(bytes, std::ios::binary);
  return gnuprop::data::read_binary_table(input, limits);
}

} // namespace

void test_binary_table() {
  const auto encoded = serialize(example_table());
  const auto decoded = deserialize(encoded);

  check(decoded.shape() == std::vector<std::size_t>({2, 2}),
        "round-trip shape differs");
  check(decoded.axes()[0].scale() == AxisScale::logarithmic,
        "round-trip axis scale differs");
  check(decoded.metadata().at("schema") == "photopion-loss-v1",
        "round-trip metadata differs");
  check_close(decoded.at(1, {1, 0}), 6.0,
              "round-trip field values differ");

  auto corrupted = encoded;
  corrupted[corrupted.size() / 2] ^= 0x01;
  check_throws<std::runtime_error>(
      [&corrupted] { static_cast<void>(deserialize(corrupted)); },
      "corrupted input passed validation");

  const auto truncated = encoded.substr(0, encoded.size() - 1);
  check_throws<std::runtime_error>(
      [&truncated] { static_cast<void>(deserialize(truncated)); },
      "truncated input passed validation");

  auto trailing = encoded;
  trailing.push_back('\0');
  check_throws<std::runtime_error>(
      [&trailing] { static_cast<void>(deserialize(trailing)); },
      "trailing input passed validation");

  BinaryReadLimits limits;
  limits.max_axes = 1;
  check_throws<std::runtime_error>(
      [&encoded, &limits] { static_cast<void>(deserialize(encoded, limits)); },
      "configured read limits were ignored");

  std::vector<double> regular_nodes;
  std::vector<double> regular_values;
  for (std::size_t index = 0; index <= 100; ++index) {
    regular_nodes.push_back(std::exp(static_cast<double>(index) * 0.1));
    regular_values.push_back(static_cast<double>(index));
  }
  regular_nodes.front() = 1.0;
  const Table compact_table(
      {Axis("energy", "eV", AxisScale::logarithmic, regular_nodes)},
      {Field("value", "s^-1", regular_values)},
      {{"schema", "scalar-transport-table-v1"}});
  const Table explicit_table(
      {Axis("energy", "eV", AxisScale::logarithmic, regular_nodes)},
      {Field("value", "s^-1", regular_values)},
      {{"schema", "internal-test-table"}});
  const auto compact = serialize(compact_table);
  const auto explicit_axes = serialize(explicit_table);
  check(compact.size() + 700 < explicit_axes.size(),
        "regular scalar encoding still stores the explicit axis vector");
  const auto reconstructed = deserialize(compact);
  check_relative(reconstructed.axes()[0].nodes()[50], regular_nodes[50],
                 2.0e-14,
                 "regular-axis header did not reconstruct an axis node");

  const Table irregular_scalar(
      {Axis("energy", "eV", AxisScale::logarithmic, {1.0, 2.0, 10.0})},
      {Field("value", "s^-1", {1.0, 2.0, 3.0})},
      {{"schema", "scalar-transport-table-v1"}});
  check_throws<std::invalid_argument>(
      [&irregular_scalar] { static_cast<void>(serialize(irregular_scalar)); },
      "compact scalar writer accepted an irregular axis");
}
