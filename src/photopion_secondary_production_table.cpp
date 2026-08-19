#include "gnuprop/physics/photopion_secondary_production_table.hpp"

#include "gnuprop/physics/constants.hpp"

#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace gnuprop::physics {
namespace {

void validate_grid(const std::vector<double> &nodes, bool positive,
                   double maximum, const char *description) {
  if (nodes.size() < 2) {
    throw std::invalid_argument(std::string(description) +
                                " grid requires at least two nodes");
  }
  for (std::size_t index = 0; index < nodes.size(); ++index) {
    if (!std::isfinite(nodes[index]) ||
        (positive ? nodes[index] <= 0.0 : nodes[index] < 0.0) ||
        nodes[index] > maximum ||
        (index > 0 && nodes[index] <= nodes[index - 1])) {
      throw std::invalid_argument(
          std::string(description) +
          " grid must be finite, in its physical domain, and strictly "
          "increasing");
    }
  }
}

std::string numeric_string(double value) {
  std::ostringstream stream;
  stream << std::setprecision(17) << value;
  return stream.str();
}

std::size_t checked_product(std::size_t left, std::size_t right,
                            const char *description) {
  if (right != 0 && left > std::numeric_limits<std::size_t>::max() / right) {
    throw std::overflow_error(std::string(description) +
                              " grid exceeds addressable size");
  }
  return left * right;
}

} // namespace

data::Table make_photopion_secondary_production_table(
    const std::vector<double> &redshifts,
    const std::vector<double> &secondary_energy_fractions,
    const std::vector<double> &proton_energies_eV,
    const PhotoPionSecondaryProductionRates &rates,
    const std::vector<NamedPhotoPionProductionPhotonField> &photon_fields,
    data::Table::Metadata metadata) {
  validate_grid(redshifts, false, std::numeric_limits<double>::infinity(),
                "redshift");
  validate_grid(secondary_energy_fractions, true, 1.0,
                "secondary energy fraction");
  validate_grid(proton_energies_eV, true,
                std::numeric_limits<double>::infinity(), "proton energy");
  if (proton_energies_eV.front() < constants::proton_mass_eV) {
    throw std::invalid_argument(
        "proton-energy grid cannot contain sub-rest-energy values");
  }

  constexpr std::array<std::string_view, 3> required_components = {
      "cmb", "saldana2021", "dominguez2011"};
  if (photon_fields.size() != required_components.size()) {
    throw std::invalid_argument(
        "photopion secondary-production v1 requires CMB, Saldana2021, and "
        "Dominguez2011 components");
  }
  for (std::size_t component = 0; component < photon_fields.size();
       ++component) {
    if (photon_fields[component].name != required_components[component]) {
      throw std::invalid_argument(
          "photopion production components must be ordered as cmb, "
          "saldana2021, dominguez2011");
    }
    const auto range = photon_fields[component].field.get().redshift_range();
    if (range.first > redshifts.front() || redshifts.back() > range.second) {
      throw std::out_of_range("redshift grid exceeds photon field '" +
                              photon_fields[component].name + "' domain");
    }
  }

  const auto redshift_count = redshifts.size();
  const auto fraction_count = secondary_energy_fractions.size();
  const auto energy_count = proton_energies_eV.size();
  const auto cell_count =
      checked_product(checked_product(redshift_count, fraction_count,
                                      "photopion secondary-production"),
                      energy_count, "photopion secondary-production");
  std::array<std::vector<double>, 3> gamma_values;
  std::array<std::vector<double>, 3> neutrino_values;
  for (auto &values : gamma_values) {
    values.resize(cell_count);
  }
  for (auto &values : neutrino_values) {
    values.resize(cell_count);
  }

  const auto prepared = rates.prepare(secondary_energy_fractions);
  for (std::size_t redshift = 0; redshift < redshift_count; ++redshift) {
    for (std::size_t energy = 0; energy < energy_count; ++energy) {
      for (std::size_t component = 0; component < photon_fields.size();
           ++component) {
        const auto values = prepared.production_rates(
            proton_energies_eV[energy], redshifts[redshift],
            photon_fields[component].field.get());
        for (std::size_t fraction = 0; fraction < fraction_count; ++fraction) {
          const auto flat =
              (redshift * fraction_count + fraction) * energy_count + energy;
          gamma_values[component][flat] = values.gamma_s_inverse[fraction];
          neutrino_values[component][flat] =
              values.all_neutrino_s_inverse[fraction];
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
  }
  for (std::size_t component = 0; component < photon_fields.size();
       ++component) {
    fields.emplace_back("neutrino_rate_" + photon_fields[component].name,
                        "s^-1", std::move(neutrino_values[component]));
  }

  metadata["schema"] = "photopion-secondary-production-rate-v1";
  metadata["quantity"] =
      "inclusive gamma and flavour-summed neutrino photopion production rate";
  metadata["rate_definition"] =
      "R_i(E_p,x,z)=integral d epsilon n(epsilon,z) Phi_i(eta,x)";
  metadata["rate_convention"] =
      "local proper-time rate; no comoving-density factor removed";
  metadata["proton_energy_convention"] = "local total proton energy";
  metadata["secondary_energy_fraction"] =
      "x=E_secondary/E_proton using local energies";
  metadata["target_photon_convention"] =
      "local proper photon energy and physical spectral density at z";
  metadata["eta_definition"] = "eta=4*epsilon*E_proton/proton_mass^2";
  metadata["production_kernel"] = rates.model_id();
  metadata["integration"] =
      "composite 8-point Gauss-Legendre in log eta, split at every breakpoint "
      "the kernel model reports";
  metadata["maximum_log_eta_step"] =
      numeric_string(rates.settings().maximum_log_eta_step);
  metadata["axis_order"] =
      "redshift, secondary_energy_fraction, proton_energy_eV; proton energy "
      "varies fastest";
  metadata["field_interpolation"] =
      "trilinear in log(rate), log(x), log(E_p), and linear z when all "
      "corners are positive; otherwise trilinear in rate";
  metadata["neutrino_definition"] =
      "nu_e+anti_nu_e+nu_mu+anti_nu_mu at production";
  metadata["combination"] =
      "add one CMB field to one selected EBL field for a total production "
      "rate; EBL alternatives are not additive";

  return data::Table(
      {data::Axis("redshift", "1", data::AxisScale::linear, redshifts),
       data::Axis("secondary_energy_fraction", "1",
                  data::AxisScale::logarithmic, secondary_energy_fractions),
       data::Axis("proton_energy", "eV", data::AxisScale::logarithmic,
                  proton_energies_eV)},
      std::move(fields), std::move(metadata));
}

} // namespace gnuprop::physics
