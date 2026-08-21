#include "test_support.hpp"

#include "gnuprop/data/scalar_transport_table.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

using gnuprop::data::Axis;
using gnuprop::data::AxisScale;
using gnuprop::data::Field;
using gnuprop::data::ScalarTransportTable;
using gnuprop::data::Table;

namespace {

Table pair_scalar(std::vector<double> redshifts = {0.0, 1.0, 2.0}) {
  const std::vector<double> energies = {1.0, 10.0, 100.0};
  std::vector<double> values;
  for (const auto energy : energies) {
    for (const auto redshift : redshifts) {
      values.push_back(energy * energy * std::exp(redshift));
    }
  }
  return Table(
      {Axis("proton_energy", "eV", AxisScale::logarithmic, energies),
       Axis("redshift", "1", AxisScale::linear, std::move(redshifts))},
      {Field("value", "s^-1", std::move(values))},
      {{"schema", "scalar-transport-table-v1"},
       {"source_schema", "proton-pair-production-continuous-loss-v1"},
       {"quantity_id", "bethe_heitler_fractional_energy_loss_rate"},
       {"projectile", "proton"},
       {"target_photon_field", "CMB_Dominguez2011"},
       {"value_interpolation", "hybrid-log-linear"}});
}

void test_regular_two_dimensional_table() {
  const ScalarTransportTable table(pair_scalar());
  table.require_identity("bethe_heitler_fractional_energy_loss_rate", "proton",
                         "CMB_Dominguez2011");
  check_relative(table.value(std::sqrt(10.0), 0.5),
                 10.0 * std::exp(0.5), 2.0e-15,
                 "regular scalar interpolation changed a log-linear function");
  check(table.value(10.0, 1.0) == 100.0 * std::exp(1.0),
        "scalar transport interpolation did not preserve a grid node exactly");
  check(table.rank() == 2 && table.axis_size(0) == 3 &&
            table.axis_range(0).second == 100.0 &&
            std::abs(table.axis_coordinate_step(0) - std::log(10.0)) < 1.0e-15,
        "scalar transport table reports the wrong domain");
  check_throws<std::out_of_range>(
      [&table] { static_cast<void>(table.value(1000.0, 0.0)); },
      "scalar transport table accepted an out-of-domain energy");
  check_throws<std::invalid_argument>(
      [&table] {
        table.require_identity("gamma_gamma_absorption_rate", "gamma", "CMB");
      },
      "scalar transport table accepted the wrong physical identity");
}

void test_zero_boundary_is_nonnegative() {
  auto table = pair_scalar();
  const auto &axes = table.axes();
  std::vector<double> values(table.cell_count(), 1.0);
  values[0] = 0.0;
  Table with_zero(axes, {Field("value", "s^-1", std::move(values))},
                  table.metadata());
  const ScalarTransportTable scalar(std::move(with_zero));
  const auto value = scalar.value(std::sqrt(10.0), 0.5);
  check(std::isfinite(value) && value >= 0.0,
        "zero-boundary scalar interpolation returned an invalid rate");
}

void test_regular_three_dimensional_table() {
  const std::vector<double> redshifts = {0.0, 1.0};
  const std::vector<double> fractions = {1.0e-4, 1.0e-3};
  const std::vector<double> energies = {1.0e18, 1.0e19};
  std::vector<double> values;
  for (const auto redshift : redshifts) {
    for (const auto fraction : fractions) {
      for (const auto energy : energies) {
        values.push_back(std::exp(redshift) * std::pow(fraction, -1.0) *
                         std::pow(energy / 1.0e18, 2.0));
      }
    }
  }
  const ScalarTransportTable table(Table(
      {Axis("redshift", "1", AxisScale::linear, redshifts),
       Axis("secondary_energy_fraction", "1", AxisScale::logarithmic,
            fractions),
       Axis("proton_energy", "eV", AxisScale::logarithmic, energies)},
      {Field("value", "s^-1", std::move(values))},
      {{"schema", "scalar-transport-table-v1"},
       {"source_schema", "photopion-secondary-production-rate-v1"},
       {"quantity_id", "photopion_secondary_production_rate"},
       {"projectile", "proton"},
       {"secondary", "gamma"},
       {"target_photon_field", "CMB"},
       {"value_interpolation", "hybrid-log-linear"}}));
  table.require_identity("photopion_secondary_production_rate", "proton",
                         "CMB", "gamma");
  check_relative(table.value(0.5, std::sqrt(1.0e-7),
                             std::sqrt(1.0e37)),
                 std::exp(0.5) * std::pow(std::sqrt(1.0e-7), -1.0) * 10.0,
                 5.0e-15,
                 "regular 3-D scalar interpolation changed a power law");
}

void test_irregular_axis_is_rejected() {
  check_throws<std::invalid_argument>(
      [] {
        static_cast<void>(
            ScalarTransportTable(pair_scalar({0.0, 0.25, 2.0})));
      },
      "scalar transport reader accepted an irregular axis");
}

} // namespace

void test_scalar_transport_table() {
  test_regular_two_dimensional_table();
  test_zero_boundary_is_nonnegative();
  test_regular_three_dimensional_table();
  test_irregular_axis_is_rejected();
}
