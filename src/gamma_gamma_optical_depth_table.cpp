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
  if (nodes.empty()) {
    throw std::invalid_argument(std::string(description) + " grid is empty");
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
  constexpr std::array<std::string_view, 3> required_components = {
      "cmb", "saldana2021", "dominguez2011"};
  if (photon_fields.size() != required_components.size()) {
    throw std::invalid_argument(
        "gamma-gamma optical-depth v1 requires CMB, Saldana2021, and "
        "Dominguez2011 components");
  }

  std::unordered_set<std::string> names;
  for (std::size_t index = 0; index < photon_fields.size(); ++index) {
    const auto &component = photon_fields[index];
    if (component.name != required_components[index] ||
        !names.insert(component.name).second) {
      throw std::invalid_argument(
          "gamma-gamma components must be ordered as cmb, saldana2021, "
          "dominguez2011");
    }
    const auto range = component.field.get().redshift_range();
    if (range.first > 0.0 || source_redshifts.back() > range.second) {
      throw std::out_of_range("source-redshift grid exceeds photon field '" +
                              component.name + "' domain");
    }
  }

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

  metadata["schema"] = "gamma-gamma-optical-depth-v1";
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
  metadata["combination"] = "add tau_cmb to one selected EBL model; EBL "
                            "alternatives are not additive";

  return data::Table(
      {data::Axis("observed_gamma_energy", "eV", data::AxisScale::logarithmic,
                  observed_gamma_energies_eV),
       data::Axis("source_redshift", "1", data::AxisScale::linear,
                  source_redshifts)},
      std::move(fields), std::move(metadata));
}

} // namespace gnuprop::physics
