#include "gnuprop/physics/gamma_gamma_optical_depth_table.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <unordered_set>
#include <utility>

namespace gnuprop::physics {
namespace {

void validate_grid(const std::vector<double> &nodes, bool positive,
                   const char *description) {
  if (nodes.size() < 2) {
    throw std::invalid_argument(std::string(description) +
                                " grid needs at least two nodes");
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

void validate_photon_fields(
    const std::vector<NamedOpticalDepthPhotonField> &photon_fields,
    const std::vector<double> &redshifts) {
  constexpr std::array<std::string_view, 4> required_components = {
      "cmb", "saldana2021", "dominguez2011", "nitu2021"};
  if (photon_fields.size() != required_components.size()) {
    throw std::invalid_argument(
        "gamma-gamma v1 tables require CMB, Saldana2021, Dominguez2011, "
        "and Nitu2021 components");
  }

  std::unordered_set<std::string> names;
  for (std::size_t index = 0; index < photon_fields.size(); ++index) {
    const auto &component = photon_fields[index];
    if (component.name != required_components[index] ||
        !names.insert(component.name).second) {
      throw std::invalid_argument(
          "gamma-gamma components must be ordered as cmb, saldana2021, "
          "dominguez2011, nitu2021");
    }
    const auto range = component.field.get().redshift_range();
    if (range.first > redshifts.front() || redshifts.back() > range.second) {
      throw std::out_of_range("redshift grid exceeds photon field '" +
                              component.name + "' domain");
    }
  }
}

std::string numeric_string(double value) {
  std::ostringstream stream;
  stream << std::setprecision(17) << value;
  return stream.str();
}

std::vector<double> cumulative_optical_depth(
    double observed_energy_eV, const std::vector<double> &source_redshifts,
    const GammaGammaOpticalDepth &calculator, const PhotonField &photon_field) {
  std::vector<double> values;
  values.reserve(source_redshifts.size());

  double current_redshift = 0.0;
  double cumulative = 0.0;
  auto lower_value = calculator.differential_optical_depth(
      observed_energy_eV, current_redshift, photon_field);
  const auto maximum_step = calculator.settings().maximum_redshift_step;

  for (const auto target_redshift : source_redshifts) {
    if (target_redshift == current_redshift) {
      values.push_back(cumulative);
      continue;
    }
    const auto interval_count = std::max<std::size_t>(
        1, static_cast<std::size_t>(
               std::ceil((target_redshift - current_redshift) / maximum_step)));
    const auto width = (target_redshift - current_redshift) /
                       static_cast<double>(interval_count);
    for (std::size_t interval = 0; interval < interval_count; ++interval) {
      const auto upper = current_redshift + width;
      const auto midpoint = 0.5 * (current_redshift + upper);
      const auto midpoint_value = calculator.differential_optical_depth(
          observed_energy_eV, midpoint, photon_field);
      const auto upper_value = calculator.differential_optical_depth(
          observed_energy_eV, upper, photon_field);
      cumulative +=
          width / 6.0 * (lower_value + 4.0 * midpoint_value + upper_value);
      current_redshift = upper;
      lower_value = upper_value;
    }
    current_redshift = target_redshift;
    values.push_back(cumulative);
  }
  return values;
}

} // namespace

data::Table make_gamma_gamma_optical_depth_table(
    const std::vector<double> &observed_gamma_energies_eV,
    const std::vector<double> &source_redshifts,
    const GammaGammaOpticalDepth &optical_depth,
    const std::vector<NamedOpticalDepthPhotonField> &photon_fields,
    data::Table::Metadata metadata) {
  validate_grid(observed_gamma_energies_eV, true, "observed gamma-ray energy");
  validate_grid(source_redshifts, false, "source redshift");
  if (source_redshifts.front() != 0.0) {
    throw std::invalid_argument(
        "gamma-gamma optical-depth redshift grid must begin at zero");
  }
  validate_photon_fields(photon_fields, source_redshifts);

  std::vector<std::vector<double>> component_values(photon_fields.size());
  const auto cell_count =
      observed_gamma_energies_eV.size() * source_redshifts.size();
  for (auto &values : component_values) {
    values.reserve(cell_count);
  }

  for (const auto energy : observed_gamma_energies_eV) {
    for (std::size_t component = 0; component < photon_fields.size();
         ++component) {
      auto values =
          cumulative_optical_depth(energy, source_redshifts, optical_depth,
                                   photon_fields[component].field.get());
      component_values[component].insert(component_values[component].end(),
                                         values.begin(), values.end());
    }
  }

  std::vector<data::Field> fields;
  fields.reserve(photon_fields.size());
  for (std::size_t component = 0; component < photon_fields.size();
       ++component) {
    fields.emplace_back("tau_" + photon_fields[component].name, "1",
                        std::move(component_values[component]));
  }

  metadata["schema"] = "gamma-gamma-optical-depth-v2";
  metadata["quantity"] =
      "line-of-sight gamma-gamma pair-production optical depth";
  metadata["gamma_energy_convention"] =
      "observed at z=0; local energy is E_observed*(1+z)";
  metadata["target_photon_convention"] =
      "local proper photon energy and physical spectral density at z";
  metadata["cross_section"] = optical_depth.cross_section_id();
  metadata["cosmology"] = optical_depth.cosmology_id();
  metadata["integration"] = "8-point Gauss-Legendre in angle and log target "
                            "energy; composite Simpson in redshift";
  metadata["maximum_log_energy_step"] =
      numeric_string(optical_depth.settings().maximum_log_energy_step);
  metadata["maximum_redshift_step"] =
      numeric_string(optical_depth.settings().maximum_redshift_step);
  metadata["axis_order"] = "observed_gamma_energy_eV, source_redshift; source "
                           "redshift varies fastest";
  metadata["field_interpolation"] = "bilinear in log(tau) when all corners are "
                                    "positive; otherwise bilinear in tau";
  metadata["combination"] =
      "add tau_cmb, exactly one selected EBL model, and optionally "
      "tau_nitu2021; EBL alternatives are not additive";

  return data::Table(
      {data::Axis("observed_gamma_energy", "eV", data::AxisScale::logarithmic,
                  observed_gamma_energies_eV),
       data::Axis("source_redshift", "1", data::AxisScale::linear,
                  source_redshifts)},
      std::move(fields), std::move(metadata));
}

data::Table make_gamma_gamma_absorption_rate_table(
    const std::vector<double> &local_gamma_energies_eV,
    const std::vector<double> &redshifts,
    const GammaGammaOpticalDepth &interaction,
    const std::vector<NamedOpticalDepthPhotonField> &photon_fields,
    data::Table::Metadata metadata) {
  validate_grid(local_gamma_energies_eV, true, "local gamma-ray energy");
  validate_grid(redshifts, false, "redshift");
  validate_photon_fields(photon_fields, redshifts);

  std::vector<std::vector<double>> component_values(photon_fields.size());
  const auto cell_count = local_gamma_energies_eV.size() * redshifts.size();
  for (auto &values : component_values) {
    values.reserve(cell_count);
  }

  for (const auto energy : local_gamma_energies_eV) {
    for (std::size_t component = 0; component < photon_fields.size();
         ++component) {
      for (const auto redshift : redshifts) {
        component_values[component].push_back(
            interaction.absorption_rate_s_inverse(
                energy, redshift, photon_fields[component].field.get()));
      }
    }
  }

  std::vector<data::Field> fields;
  fields.reserve(photon_fields.size());
  for (std::size_t component = 0; component < photon_fields.size();
       ++component) {
    fields.emplace_back("gamma_absorption_rate_" +
                            photon_fields[component].name,
                        "s^-1", std::move(component_values[component]));
  }

  metadata["schema"] = "gamma-gamma-absorption-rate-v1";
  metadata["quantity"] =
      "local gamma-gamma pair-production absorption rate";
  metadata["gamma_energy_convention"] = "local gamma-ray energy at redshift z";
  metadata["target_photon_convention"] =
      "local proper photon energy and physical spectral density at z";
  metadata["rate_convention"] =
      "local proper-time destruction rate Gamma=c/lambda; no dt/dz factor";
  metadata["cross_section"] = interaction.cross_section_id();
  metadata["integration"] =
      "8-point Gauss-Legendre in angle and log target energy";
  metadata["maximum_log_energy_step"] =
      numeric_string(interaction.settings().maximum_log_energy_step);
  metadata["axis_order"] =
      "local_gamma_energy_eV, redshift; redshift varies fastest";
  metadata["field_interpolation"] =
      "bilinear in log(rate) when all corners are positive; otherwise "
      "bilinear in rate";
  metadata["combination"] =
      "add the CMB rate, exactly one selected EBL model, and optionally the "
      "Nitu2021 radio rate; EBL alternatives are not additive";

  return data::Table(
      {data::Axis("local_gamma_energy", "eV", data::AxisScale::logarithmic,
                  local_gamma_energies_eV),
       data::Axis("redshift", "1", data::AxisScale::linear, redshifts)},
      std::move(fields), std::move(metadata));
}

} // namespace gnuprop::physics
