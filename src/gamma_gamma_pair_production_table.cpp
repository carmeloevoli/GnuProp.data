#include "gnuprop/physics/gamma_gamma_pair_production_table.hpp"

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

std::size_t checked_product(std::size_t left, std::size_t right) {
  if (right != 0 && left > std::numeric_limits<std::size_t>::max() / right) {
    throw std::overflow_error(
        "gamma-gamma pair-production grid exceeds addressable size");
  }
  return left * right;
}

} // namespace

data::Table make_gamma_gamma_pair_production_table(
    const std::vector<double> &redshifts,
    const std::vector<double> &symmetric_lepton_energy_fractions,
    const std::vector<double> &gamma_energies_eV,
    const GammaGammaPairProductionRates &rates,
    const std::vector<NamedGammaGammaPairProductionPhotonField> &photon_fields,
    data::Table::Metadata metadata) {
  validate_grid(redshifts, false, std::numeric_limits<double>::infinity(),
                "redshift");
  validate_grid(symmetric_lepton_energy_fractions, true, 0.5,
                "symmetric lepton energy fraction");
  validate_grid(gamma_energies_eV, true,
                std::numeric_limits<double>::infinity(), "gamma energy");

  constexpr std::array<std::string_view, 4> required_components = {
      "cmb", "saldana2021", "dominguez2011", "nitu2021"};
  if (photon_fields.size() != required_components.size()) {
    throw std::invalid_argument(
        "gamma-gamma pair-production v1 requires CMB, Saldana2021, "
        "Dominguez2011, and Nitu2021 components");
  }
  for (std::size_t component = 0; component < photon_fields.size();
       ++component) {
    if (photon_fields[component].name != required_components[component]) {
      throw std::invalid_argument(
          "gamma-gamma pair-production components must be ordered as cmb, "
          "saldana2021, dominguez2011, nitu2021");
    }
    const auto range = photon_fields[component].field.get().redshift_range();
    if (range.first > redshifts.front() || redshifts.back() > range.second) {
      throw std::out_of_range("redshift grid exceeds photon field '" +
                              photon_fields[component].name + "' domain");
    }
  }

  const auto redshift_count = redshifts.size();
  const auto fraction_count = symmetric_lepton_energy_fractions.size();
  const auto energy_count = gamma_energies_eV.size();
  const auto cell_count = checked_product(
      checked_product(redshift_count, fraction_count), energy_count);
  std::array<std::vector<double>, 4> values;
  for (auto &component_values : values) {
    component_values.resize(cell_count);
  }

  for (std::size_t redshift = 0; redshift < redshift_count; ++redshift) {
    for (std::size_t energy = 0; energy < energy_count; ++energy) {
      for (std::size_t component = 0; component < photon_fields.size();
           ++component) {
        const auto component_rates = rates.combined_lepton_production_rates(
            symmetric_lepton_energy_fractions, gamma_energies_eV[energy],
            redshifts[redshift], photon_fields[component].field.get());
        for (std::size_t fraction = 0; fraction < fraction_count; ++fraction) {
          const auto flat =
              (redshift * fraction_count + fraction) * energy_count + energy;
          values[component][flat] = component_rates[fraction];
        }
      }
    }
  }

  std::vector<data::Field> fields;
  fields.reserve(photon_fields.size());
  for (std::size_t component = 0; component < photon_fields.size();
       ++component) {
    fields.emplace_back("electron_positron_rate_" +
                            photon_fields[component].name,
                        "s^-1", std::move(values[component]));
  }

  metadata["schema"] = "gamma-gamma-pair-production-rate-v1";
  metadata["quantity"] =
      "inclusive electron plus positron gamma-gamma production rate";
  metadata["rate_definition"] =
      "R_e+e-(E_gamma,x,z)=2*c*integral d epsilon n(epsilon,z) "
      "d sigma/dx";
  metadata["transport_convolution"] =
      "Q_e+e-(E)=integral dE_gamma/E_gamma N_gamma(E_gamma) "
      "R_e+e-(E_gamma,E/E_gamma,z)";
  metadata["rate_convention"] =
      "local proper-time rate; electron and positron multiplicity included";
  metadata["lepton_multiplicity"] =
      "2: combined electron plus positron spectrum";
  metadata["gamma_energy_convention"] = "local total gamma-ray energy";
  metadata["target_photon_convention"] =
      "local proper photon energy and physical spectral density at z";
  metadata["fraction_definition"] =
      "u=min(x,1-x), x=E_lepton/E_gamma; evaluate either branch by symmetry";
  metadata["fraction_symmetry"] =
      "R(x)=R(1-x); only 0<u<=0.5 is stored";
  metadata["differential_cross_section"] = rates.model_id();
  metadata["integration"] =
      "composite 8-point Gauss-Legendre in log target-photon energy from "
      "the exact fraction-dependent kinematic threshold, with compensated "
      "summation";
  metadata["maximum_log_energy_step"] =
      numeric_string(rates.settings().maximum_log_energy_step);
  metadata["axis_order"] =
      "redshift, symmetric_lepton_energy_fraction, gamma_energy; gamma "
      "energy varies fastest";
  metadata["field_interpolation"] =
      "trilinear in log(rate), log(u), log(E_gamma), and linear z when all "
      "corners are positive; otherwise trilinear in rate";
  metadata["normalization_check"] =
      "integral_0^1 dx R_e+e-=2*gamma_gamma_absorption_rate";
  metadata["combination"] =
      "add CMB, one selected EBL, and optional radio components exactly "
      "once; EBL alternatives are not additive";

  return data::Table(
      {data::Axis("redshift", "1", data::AxisScale::linear, redshifts),
       data::Axis("symmetric_lepton_energy_fraction", "1",
                  data::AxisScale::logarithmic,
                  symmetric_lepton_energy_fractions),
       data::Axis("gamma_energy", "eV", data::AxisScale::logarithmic,
                  gamma_energies_eV)},
      std::move(fields), std::move(metadata));
}

} // namespace gnuprop::physics
