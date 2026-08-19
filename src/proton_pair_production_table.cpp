#include "gnuprop/physics/proton_pair_production_table.hpp"

#include "gnuprop/physics/constants.hpp"

#include <array>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace gnuprop::physics {
namespace {

void validate_grid(const std::vector<double> &nodes, bool positive,
                   const char *description) {
  if (nodes.size() < 2) {
    throw std::invalid_argument(std::string(description) +
                                " grid requires at least two nodes");
  }
  for (std::size_t index = 0; index < nodes.size(); ++index) {
    if (!std::isfinite(nodes[index]) ||
        (positive ? nodes[index] <= 0.0 : nodes[index] < 0.0) ||
        (index > 0 && nodes[index] <= nodes[index - 1])) {
      throw std::invalid_argument(
          std::string(description) +
          " grid must be finite and strictly increasing");
    }
  }
}

std::string numeric_string(double value) {
  std::ostringstream stream;
  stream << std::setprecision(17) << value;
  return stream.str();
}

} // namespace

data::Table make_proton_pair_production_table(
    const std::vector<double> &proton_energies_eV,
    const std::vector<double> &redshifts,
    const ProtonPairProductionContinuousLosses &losses,
    const std::vector<NamedPairProductionPhotonField> &photon_fields,
    data::Table::Metadata metadata) {
  validate_grid(proton_energies_eV, true, "proton energy");
  validate_grid(redshifts, false, "redshift");
  constexpr std::array<std::string_view, 3> required_components = {
      "cmb", "saldana2021", "dominguez2011"};
  if (photon_fields.size() != required_components.size()) {
    throw std::invalid_argument(
        "proton pair-production v1 requires CMB, Saldana2021, and "
        "Dominguez2011 components");
  }
  for (std::size_t index = 0; index < photon_fields.size(); ++index) {
    if (photon_fields[index].name != required_components[index]) {
      throw std::invalid_argument(
          "pair-production components must be ordered as cmb, saldana2021, "
          "dominguez2011");
    }
    const auto range = photon_fields[index].field.get().redshift_range();
    if (range.first > redshifts.front() || redshifts.back() > range.second) {
      throw std::out_of_range("redshift grid exceeds photon field '" +
                              photon_fields[index].name + "' domain");
    }
  }

  const auto cell_count = proton_energies_eV.size() * redshifts.size();
  std::vector<std::vector<double>> values(photon_fields.size());
  for (auto &component : values) {
    component.reserve(cell_count);
  }
  for (const auto proton_energy_eV : proton_energies_eV) {
    const auto lorentz_factor = proton_energy_eV / constants::proton_mass_eV;
    if (lorentz_factor < 1.0) {
      throw std::invalid_argument(
          "proton-energy grid cannot contain sub-rest-energy values");
    }
    for (const auto redshift : redshifts) {
      for (std::size_t component = 0; component < photon_fields.size();
           ++component) {
        values[component].push_back(losses.fractional_loss_rate(
            lorentz_factor, redshift, photon_fields[component].field.get()));
      }
    }
  }

  std::vector<data::Field> fields;
  fields.reserve(photon_fields.size());
  for (std::size_t component = 0; component < photon_fields.size();
       ++component) {
    fields.emplace_back("proton_beta_" + photon_fields[component].name, "s^-1",
                        std::move(values[component]));
  }

  metadata["schema"] = "proton-pair-production-continuous-loss-v1";
  metadata["quantity"] = "proton Bethe-Heitler fractional energy-loss rate";
  metadata["rate_convention"] = "beta_p=-(1/E_p)dE_p/dt in local proper time";
  metadata["proton_energy_convention"] = "local total proton energy";
  metadata["target_photon_convention"] =
      "local proper photon energy and physical spectral density at z";
  metadata["loss_kernel"] = losses.kernel_id();
  metadata["integration"] =
      "composite 8-point Gauss-Legendre in log target-photon energy; split "
      "at kappa=25";
  metadata["maximum_log_energy_step"] =
      numeric_string(losses.settings().maximum_log_energy_step);
  metadata["axis_order"] =
      "proton_energy_eV, redshift; redshift varies fastest";
  metadata["field_interpolation"] =
      "bilinear in log(beta) when all corners are positive; otherwise "
      "bilinear in beta";
  metadata["combination"] =
      "add proton_beta_cmb to one selected EBL model; EBL alternatives are "
      "not additive";

  return data::Table(
      {data::Axis("proton_energy", "eV", data::AxisScale::logarithmic,
                  proton_energies_eV),
       data::Axis("redshift", "1", data::AxisScale::linear, redshifts)},
      std::move(fields), std::move(metadata));
}

} // namespace gnuprop::physics
