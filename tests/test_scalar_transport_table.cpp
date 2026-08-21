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

void test_gamma_pair_production_identity() {
  const ScalarTransportTable table(Table(
      {Axis("redshift", "1", AxisScale::linear, {0.0, 1.0}),
       Axis("symmetric_lepton_energy_fraction", "1",
            AxisScale::logarithmic, {1.0e-4, 1.0e-2}),
       Axis("gamma_energy", "eV", AxisScale::logarithmic,
            {1.0e14, 1.0e16})},
      {Field("value", "s^-1", {1.0, 2.0, 3.0, 4.0,
                                  5.0, 6.0, 7.0, 8.0})},
      {{"schema", "scalar-transport-table-v1"},
       {"source_schema", "gamma-gamma-pair-production-rate-v1"},
       {"quantity_id", "gamma_gamma_pair_production_rate"},
       {"projectile", "gamma"},
       {"secondary", "electron_positron"},
       {"target_photon_field", "CMB_Dominguez2011_Nitu2021"},
       {"rate_convention",
        "local proper-time rate; electron and positron multiplicity included"},
       {"value_interpolation", "hybrid-log-linear"}}));
  table.require_identity("gamma_gamma_pair_production_rate", "gamma",
                         "CMB_Dominguez2011_Nitu2021",
                         "electron_positron");
  check(std::isfinite(table.value(0.5, 1.0e-3, 1.0e15)),
        "gamma-gamma pair scalar table cannot be interpolated");
}

void test_inverse_compton_absorption_identity() {
  const ScalarTransportTable table(Table(
      {Axis("local_lepton_energy", "eV", AxisScale::logarithmic,
            {1.0e9, 1.0e12}),
       Axis("redshift", "1", AxisScale::linear, {0.0, 1.0})},
      {Field("value", "s^-1", {1.0, 2.0, 3.0, 4.0})},
      {{"schema", "scalar-transport-table-v1"},
       {"source_schema", "inverse-compton-absorption-rate-v1"},
       {"quantity_id", "inverse_compton_absorption_rate"},
       {"projectile", "electron_positron"},
       {"target_photon_field", "CMB_Dominguez2011_Nitu2021"},
       {"rate_convention",
        "local proper-time destruction rate per lepton; no dt/dz factor"},
       {"particle_convention",
        "same rate for electron, positron, or their summed distribution; no "
        "factor two"},
       {"value_interpolation", "hybrid-log-linear"}}));
  table.require_identity("inverse_compton_absorption_rate", "electron_positron",
                         "CMB_Dominguez2011_Nitu2021");
  check(std::isfinite(table.value(std::sqrt(1.0e21), 0.5)),
        "inverse-Compton scalar table cannot be interpolated");
}

void test_inverse_compton_secondary_identities() {
  const auto make_table = [](const std::string &secondary) {
    return Table(
        {Axis("redshift", "1", AxisScale::linear, {0.0, 1.0}),
         Axis("energy_transfer_odds", "1", AxisScale::logarithmic,
              {1.0e-6, 1.0e6}),
         Axis("parent_lepton_energy", "eV", AxisScale::logarithmic,
              {1.0e9, 1.0e15})},
        {Field("value", "s^-1", {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0})},
        {{"schema", "scalar-transport-table-v1"},
         {"source_schema", "inverse-compton-secondary-production-rate-v1"},
         {"quantity_id", "inverse_compton_secondary_production_rate"},
         {"projectile", "electron_positron"},
         {"secondary", secondary},
         {"target_photon_field", "CMB_Dominguez2011_Nitu2021"},
         {"rate_convention",
          "local proper-time rate per incident lepton; one photon and one "
          "charge-preserving outgoing lepton per scattering"},
         {"particle_convention",
          "same kernel for electron, positron, or their summed distribution; "
          "no factor two"},
         {"transfer_definition", "o=y/(1-y), 0<y<1"},
         {"gamma_mapping", "y=E_gamma/E_parent"},
         {"lepton_mapping", "y=1-E_lepton_out/E_parent"},
         {"value_interpolation", "hybrid-log-linear"}});
  };

  for (const auto *secondary : {"gamma", "electron_positron"}) {
    const ScalarTransportTable table(make_table(secondary));
    table.require_identity("inverse_compton_secondary_production_rate",
                           "electron_positron", "CMB_Dominguez2011_Nitu2021",
                           secondary);
    check(std::isfinite(table.value(0.5, 1.0, 1.0e12)),
          "inverse-Compton secondary scalar table cannot be interpolated");
  }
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
  test_gamma_pair_production_identity();
  test_inverse_compton_absorption_identity();
  test_inverse_compton_secondary_identities();
  test_irregular_axis_is_rejected();
}
