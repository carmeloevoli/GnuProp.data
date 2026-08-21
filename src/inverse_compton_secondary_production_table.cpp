#include "gnuprop/physics/inverse_compton_secondary_production_table.hpp"

#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace gnuprop::physics {
namespace {

void validate_grid(const std::vector<double>& nodes, double minimum,
                   const char* description) {
  if (nodes.size() < 2) {
    throw std::invalid_argument(std::string(description) +
                                " grid requires at least two nodes");
  }
  for (std::size_t index = 0; index < nodes.size(); ++index) {
    if (!std::isfinite(nodes[index]) || nodes[index] < minimum ||
        (index > 0 && nodes[index] <= nodes[index - 1])) {
      throw std::invalid_argument(
          std::string(description) +
          " grid must be finite, inside its physical domain, and strictly "
          "increasing");
    }
  }
}

std::string numeric_string(double value) {
  std::ostringstream stream;
  stream << std::setprecision(17) << value;
  return stream.str();
}

std::size_t checked_product(std::size_t left, std::size_t right) {
  if (right != 0 && left > std::numeric_limits<std::size_t>::max() / right) {
    throw std::overflow_error(
        "inverse-Compton secondary grid exceeds addressable size");
  }
  return left * right;
}

} // namespace

data::Table make_inverse_compton_secondary_production_table(
    const std::vector<double>& redshifts,
    const std::vector<double>& energy_transfer_odds,
    const std::vector<double>& parent_lepton_energies_eV,
    const InverseComptonSecondaryProduction& production,
    const std::vector<NamedInverseComptonSecondaryPhotonField>& photon_fields,
    data::Table::Metadata metadata) {
  validate_grid(redshifts, 0.0, "redshift");
  validate_grid(energy_transfer_odds, std::numeric_limits<double>::min(),
                "energy-transfer odds");
  validate_grid(parent_lepton_energies_eV, 1.0e9, "parent lepton energy");

  constexpr std::array<std::string_view, 4> required_components = {
      "cmb", "saldana2021", "dominguez2011", "nitu2021"};
  if (photon_fields.size() != required_components.size()) {
    throw std::invalid_argument(
        "inverse-Compton secondary v1 requires CMB, Saldana2021, "
        "Dominguez2011, and Nitu2021 components");
  }
  for (std::size_t component = 0; component < photon_fields.size();
       ++component) {
    if (photon_fields[component].name != required_components[component]) {
      throw std::invalid_argument(
          "inverse-Compton secondary components must be ordered as cmb, "
          "saldana2021, dominguez2011, nitu2021");
    }
    const auto range = photon_fields[component].field.get().redshift_range();
    if (range.first > redshifts.front() || redshifts.back() > range.second) {
      throw std::out_of_range("redshift grid exceeds photon field '" +
                              photon_fields[component].name + "' domain");
    }
  }

  const auto redshift_count = redshifts.size();
  const auto transfer_count = energy_transfer_odds.size();
  const auto energy_count = parent_lepton_energies_eV.size();
  const auto cell_count = checked_product(
      checked_product(redshift_count, transfer_count), energy_count);
  std::array<std::vector<double>, 4> gamma_values;
  std::array<std::vector<double>, 4> lepton_values;
  for (std::size_t component = 0; component < photon_fields.size();
       ++component) {
    gamma_values[component].resize(cell_count);
    lepton_values[component].resize(cell_count);
  }

  for (std::size_t redshift = 0; redshift < redshift_count; ++redshift) {
    for (std::size_t component = 0; component < photon_fields.size();
         ++component) {
      const auto prepared = production.prepare_target(
          redshifts[redshift], photon_fields[component].field.get());
      for (std::size_t energy = 0; energy < energy_count; ++energy) {
        const auto rates = prepared.production_rates(
            energy_transfer_odds, parent_lepton_energies_eV[energy]);
        for (std::size_t transfer = 0; transfer < transfer_count; ++transfer) {
          const auto flat =
              (redshift * transfer_count + transfer) * energy_count + energy;
          gamma_values[component][flat] = rates.gamma_s_inverse[transfer];
          lepton_values[component][flat] = rates.lepton_s_inverse[transfer];
        }
      }
    }
  }

  std::vector<data::Field> fields;
  fields.reserve(2 * photon_fields.size());
  for (std::size_t component = 0; component < photon_fields.size();
       ++component) {
    fields.emplace_back("gamma_rate_" + photon_fields[component].name, "s^-1",
                        std::move(gamma_values[component]));
    fields.emplace_back("lepton_rate_" + photon_fields[component].name, "s^-1",
                        std::move(lepton_values[component]));
  }

  metadata["schema"] = "inverse-compton-secondary-production-rate-v1";
  metadata["quantity"] =
      "inverse-Compton photon and scattered-lepton production rates";
  metadata["rate_definition"] =
      "R(E,y,z)=c*E*integral d epsilon n(epsilon,z) d sigma/dE_gamma";
  metadata["rate_convention"] =
      "local proper-time rate per incident lepton; one photon and one "
      "charge-preserving outgoing lepton per scattering";
  metadata["particle_convention"] =
      "same kernel for electron, positron, or their summed distribution; no "
      "factor two";
  metadata["transfer_definition"] = "o=y/(1-y), 0<y<1";
  metadata["gamma_mapping"] = "y=E_gamma/E_parent";
  metadata["lepton_mapping"] = "y=1-E_lepton_out/E_parent";
  metadata["lepton_energy_conservation"] =
      "E_gamma=epsilon+y*E_parent for fixed outgoing-lepton fraction";
  metadata["transport_convolution"] =
      "Q_gamma(E)=integral dE_parent/E_parent N_lepton(E_parent) "
      "R_gamma(E/E_parent,E_parent); Q_lepton(E)=integral "
      "dE_parent/E_parent N_lepton(E_parent) "
      "R_lepton(1-E/E_parent,E_parent)";
  metadata["parent_energy_convention"] =
      "local total electron or positron energy including rest energy";
  metadata["target_photon_convention"] =
      "local proper photon energy and physical spectral density at z";
  metadata["differential_cross_section"] = production.model_id();
  metadata["integration"] =
      "composite 8-point Gauss-Legendre in log target-photon energy, split "
      "at photon-field interpolation knots, with compensated summation";
  metadata["maximum_log_energy_step"] =
      numeric_string(production.settings().maximum_log_energy_step);
  metadata["zero_support_relative_floor"] =
      numeric_string(production.settings().zero_support_relative_floor);
  metadata["axis_order"] =
      "redshift, energy_transfer_odds, parent_lepton_energy; parent energy "
      "varies fastest";
  metadata["field_interpolation"] =
      "trilinear in log(rate), log(energy-transfer odds), log(parent "
      "energy), and linear z when all corners are positive; otherwise "
      "trilinear in rate";
  metadata["normalization_check"] =
      "integral_0^1 dy R_gamma = integral_0^1 dy R_lepton = "
      "inverse_compton_absorption_rate in the ultra-relativistic limit";
  metadata["combination"] =
      "add CMB, one selected EBL, and optional radio components exactly "
      "once; EBL alternatives are not additive";

  return data::Table(
      {data::Axis("redshift", "1", data::AxisScale::linear, redshifts),
       data::Axis("energy_transfer_odds", "1", data::AxisScale::logarithmic,
                  energy_transfer_odds),
       data::Axis("parent_lepton_energy", "eV", data::AxisScale::logarithmic,
                  parent_lepton_energies_eV)},
      std::move(fields), std::move(metadata));
}

} // namespace gnuprop::physics
