#include "test_support.hpp"

#include "gnuprop/data/table.hpp"

#include <limits>
#include <stdexcept>
#include <vector>

using gnuprop::data::Axis;
using gnuprop::data::AxisScale;
using gnuprop::data::Field;
using gnuprop::data::Table;

void test_table() {
  Table table(
      {Axis("energy", "eV", AxisScale::logarithmic, {1.0, 10.0}),
       Axis("redshift", "1", AxisScale::linear, {0.0, 1.0, 2.0})},
      {Field("loss_rate", "s^-1", {1.0, 2.0, 3.0, 4.0, 5.0, 6.0})},
      {{"model", "test"}});

  check(table.shape() == std::vector<std::size_t>({2, 3}),
        "table shape is incorrect");
  check(table.cell_count() == 6, "table cell count is incorrect");
  check(table.flat_index({1, 2}) == 5,
        "the last axis must vary fastest");
  check_close(table.at(0, {1, 2}), 6.0, "table lookup is incorrect");

  check_throws<std::invalid_argument>(
      [] { Axis("energy", "eV", AxisScale::linear, {1.0, 1.0}); },
      "duplicate axis nodes were accepted");
  check_throws<std::invalid_argument>(
      [] { Axis("energy", "eV", AxisScale::logarithmic, {0.0, 1.0}); },
      "a non-positive logarithmic node was accepted");
  check_throws<std::invalid_argument>(
      [] {
        Field("rate", "s^-1",
              {1.0, std::numeric_limits<double>::infinity()});
      },
      "a non-finite field value was accepted");
  check_throws<std::invalid_argument>(
      [] {
        Table({Axis("energy", "eV", AxisScale::linear, {1.0, 2.0})},
              {Field("rate", "s^-1", {1.0})});
      },
      "a mismatched field size was accepted");
  check_throws<std::out_of_range>(
      [&table] { static_cast<void>(table.at(0, {2, 0})); },
      "an out-of-range table index was accepted");
}

