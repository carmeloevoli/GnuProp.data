#include "gnuprop/physics/photopion_table.hpp"

#include "gnuprop/physics/constants.hpp"

#include <cmath>
#include <stdexcept>
#include <unordered_set>
#include <utility>

namespace gnuprop::physics {
namespace {

const char* projectile_name(Nucleon projectile) noexcept {
  return projectile == Nucleon::proton ? "proton" : "neutron";
}

double projectile_mass(Nucleon projectile) noexcept {
  return projectile == Nucleon::proton ? constants::proton_mass_eV
                                        : constants::neutron_mass_eV;
}

} // namespace

data::Table make_photopion_continuous_loss_table(
    const std::vector<double>& nucleon_energies_eV,
    const std::vector<double>& redshifts,
    const PhotoPionContinuousLosses& losses,
    const std::vector<NamedPhotonField>& photon_fields,
    data::Table::Metadata metadata) {
  if (photon_fields.empty()) {
    throw std::invalid_argument("at least one photon field is required");
  }
  std::unordered_set<std::string> names;
  for (const auto& component : photon_fields) {
    if (component.name.empty() || !names.insert(component.name).second) {
      throw std::invalid_argument("photon-field component names must be non-empty and unique");
    }
  }

  metadata["schema"] = "photopion-continuous-loss-v1";
  metadata["quantity"] = "beta=-(1/E)dE/dt in local proper time";
  metadata["cross_section"] = losses.cross_section_id();
  metadata["inelasticity"] = losses.inelasticity_id();
  metadata["integration"] =
      "composite Simpson rule on every native cross-section interval";
  metadata["axis_order"] =
      "nucleon_energy_eV, redshift; redshift varies fastest";
  metadata["field_interpolation"] =
      "bilinear in log(rate) when all corners are positive; otherwise bilinear in rate";

  std::vector<data::Field> fields;
  for (const auto projectile : {Nucleon::proton, Nucleon::neutron}) {
    std::vector<std::vector<double>> component_values(photon_fields.size());
    std::vector<double> total_values;
    const auto cell_count = nucleon_energies_eV.size() * redshifts.size();
    for (auto& values : component_values) {
      values.reserve(cell_count);
    }
    total_values.reserve(cell_count);

    for (const auto energy : nucleon_energies_eV) {
      if (!std::isfinite(energy) || energy < projectile_mass(projectile)) {
        throw std::invalid_argument("nucleon energies must be finite and no smaller than the rest energy");
      }
      const auto lorentz_factor = energy / projectile_mass(projectile);
      for (const auto redshift : redshifts) {
        double total = 0.0;
        for (std::size_t component = 0; component < photon_fields.size(); ++component) {
          const auto value = losses.fractional_loss_rate(
              projectile, lorentz_factor, redshift,
              photon_fields[component].field.get());
          component_values[component].push_back(value);
          total += value;
        }
        total_values.push_back(total);
      }
    }

    for (std::size_t component = 0; component < photon_fields.size(); ++component) {
      fields.emplace_back(std::string(projectile_name(projectile)) + "_beta_" +
                              photon_fields[component].name,
                          "s^-1", std::move(component_values[component]));
    }
    fields.emplace_back(std::string(projectile_name(projectile)) + "_beta_total",
                        "s^-1", std::move(total_values));
  }

  return data::Table(
      {data::Axis("nucleon_energy", "eV", data::AxisScale::logarithmic,
                  nucleon_energies_eV),
       data::Axis("redshift", "1", data::AxisScale::linear, redshifts)},
      std::move(fields), std::move(metadata));
}

} // namespace gnuprop::physics
