#include "gnuprop/physics/inverse_compton_absorption_table.hpp"

#include "gnuprop/physics/constants.hpp"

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

void validate_grid(const std::vector<double> &nodes, double minimum,
                   const char *description) {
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
        "inverse-Compton absorption grid exceeds addressable size");
  }
  return left * right;
}

} // namespace

data::Table make_inverse_compton_absorption_rate_table(
    const std::vector<double> &local_lepton_energies_eV,
    const std::vector<double> &redshifts,
    const InverseComptonAbsorptionRates &rates,
    const std::vector<NamedInverseComptonPhotonField> &photon_fields,
    data::Table::Metadata metadata) {
  validate_grid(local_lepton_energies_eV, constants::electron_mass_eV,
                "local lepton energy");
  validate_grid(redshifts, 0.0, "redshift");

  constexpr std::array<std::string_view, 4> required_components = {
      "cmb", "saldana2021", "dominguez2011", "nitu2021"};
  if (photon_fields.size() != required_components.size()) {
    throw std::invalid_argument(
        "inverse-Compton absorption v1 requires CMB, Saldana2021, "
        "Dominguez2011, and Nitu2021 components");
  }
  for (std::size_t component = 0; component < photon_fields.size();
       ++component) {
    if (photon_fields[component].name != required_components[component]) {
      throw std::invalid_argument(
          "inverse-Compton components must be ordered as cmb, "
          "saldana2021, dominguez2011, nitu2021");
    }
    const auto range = photon_fields[component].field.get().redshift_range();
    if (range.first > redshifts.front() || redshifts.back() > range.second) {
      throw std::out_of_range("redshift grid exceeds photon field '" +
                              photon_fields[component].name + "' domain");
    }
  }

  const auto cell_count =
      checked_product(local_lepton_energies_eV.size(), redshifts.size());
  std::array<std::vector<double>, 4> values;
  for (auto &component_values : values) {
    component_values.reserve(cell_count);
  }
  for (const auto energy : local_lepton_energies_eV) {
    for (const auto redshift : redshifts) {
      for (std::size_t component = 0; component < photon_fields.size();
           ++component) {
        values[component].push_back(rates.absorption_rate_s_inverse(
            energy, redshift, photon_fields[component].field.get()));
      }
    }
  }

  std::vector<data::Field> fields;
  fields.reserve(photon_fields.size());
  for (std::size_t component = 0; component < photon_fields.size();
       ++component) {
    fields.emplace_back("lepton_absorption_rate_" +
                            photon_fields[component].name,
                        "s^-1", std::move(values[component]));
  }

  metadata["schema"] = "inverse-compton-absorption-rate-v1";
  metadata["quantity"] =
      "local electron or positron inverse-Compton scattering absorption rate";
  metadata["rate_definition"] =
      "Gamma_IC(E,z)=c*integral d epsilon n(epsilon,z) "
      "< (1-beta*mu) sigma_KN >_mu";
  metadata["rate_convention"] =
      "local proper-time destruction rate per lepton; no dt/dz factor";
  metadata["particle_convention"] =
      "same rate for electron, positron, or their summed distribution; no "
      "factor two";
  metadata["lepton_energy_convention"] =
      "local total electron or positron energy including rest energy";
  metadata["target_photon_convention"] =
      "local proper photon energy and physical spectral density at z";
  metadata["cross_section"] = rates.cross_section_id();
  metadata["integration"] =
      "composite 8-point Gauss-Legendre in log target-photon energy, split "
      "at photon-field interpolation knots; exact isotropic relative-flux "
      "average split between linear and logarithmic collision weight";
  metadata["maximum_log_energy_step"] =
      numeric_string(rates.settings().maximum_log_energy_step);
  metadata["maximum_log_collision_weight_step"] =
      numeric_string(rates.settings().maximum_log_collision_weight_step);
  metadata["zero_support_relative_floor"] =
      numeric_string(rates.settings().zero_support_relative_floor);
  metadata["axis_order"] =
      "local_lepton_energy, redshift; redshift varies fastest";
  metadata["field_interpolation"] =
      "bilinear in log(rate) and log(local_lepton_energy), linear in z when "
      "all corners are positive; otherwise bilinear in rate";
  metadata["combination"] =
      "add CMB, one selected EBL, and optional radio components exactly "
      "once; EBL alternatives are not additive";

  return data::Table(
      {data::Axis("local_lepton_energy", "eV", data::AxisScale::logarithmic,
                  local_lepton_energies_eV),
       data::Axis("redshift", "1", data::AxisScale::linear, redshifts)},
      std::move(fields), std::move(metadata));
}

} // namespace gnuprop::physics
