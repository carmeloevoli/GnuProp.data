#include "gnuprop/physics/dominguez_2011_ebl.hpp"

#include "ebl_conversion_detail.hpp"
#include "text_input.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace gnuprop::physics {
namespace {

constexpr std::array<double, 18> redshift_nodes{{
    0.0,
    0.01,
    0.03,
    0.05,
    0.1,
    0.2,
    0.3,
    0.4,
    0.5,
    0.6,
    0.8,
    1.0,
    1.25,
    1.5,
    2.0,
    2.5,
    3.0,
    3.9,
}};
constexpr std::size_t expected_wavelength_nodes = 50;

bool close(double left, double right) {
  return std::abs(left - right) <=
         1.0e-12 * std::max({1.0, std::abs(left), std::abs(right)});
}

void validate_source(const std::vector<std::vector<double>> &rows,
                     const std::filesystem::path &path) {
  if (rows.size() != expected_wavelength_nodes) {
    throw std::runtime_error("expected 50 Dominguez 2011 wavelength rows in '" +
                             path.string() + "', got " +
                             std::to_string(rows.size()));
  }
  if (!close(rows.front()[0], 0.101) || !close(rows.back()[0], 1000.0)) {
    throw std::runtime_error(
        "unexpected Dominguez 2011 wavelength domain in '" + path.string() +
        "'");
  }
  double previous_wavelength = 0.0;
  for (const auto &row : rows) {
    if (row[0] <= previous_wavelength) {
      throw std::runtime_error(
          "Dominguez 2011 wavelengths are not strictly increasing in '" +
          path.string() + "'");
    }
    if (std::any_of(row.begin() + 1, row.end(),
                    [](double value) { return value < 0.0; })) {
      throw std::runtime_error("negative Dominguez 2011 intensity in '" +
                               path.string() + "'");
    }
    previous_wavelength = row[0];
  }
}

} // namespace

data::Table convert_dominguez_2011_ebl(
    const std::filesystem::path &fiducial_intensity_path) {
  constexpr auto source_columns = redshift_nodes.size() + 1;
  const auto source = gnuprop::detail::read_numeric_whitespace(
      fiducial_intensity_path, source_columns);
  validate_source(source, fiducial_intensity_path);

  const auto energy_count = source.size();
  std::vector<double> energies;
  energies.reserve(energy_count);
  for (auto row = source.rbegin(); row != source.rend(); ++row) {
    energies.push_back(
        detail::photon_energy_from_wavelength_micrometre((*row)[0]));
  }

  std::vector<double> densities(redshift_nodes.size() * energy_count);
  for (std::size_t z = 0; z < redshift_nodes.size(); ++z) {
    for (std::size_t e = 0; e < energy_count; ++e) {
      const auto source_row = energy_count - 1 - e;
      densities[z * energy_count + e] =
          detail::physical_density_from_comoving_intensity(
              source[source_row][z + 1], energies[e], redshift_nodes[z]);
    }
  }
  auto integrals = detail::integrate_density_over_energy_squared(
      energies, densities, redshift_nodes.size());

  auto metadata = data::Table::Metadata{
      {"conversion",
       "E=hc/lambda; n_physical=(1+z)^3*(4*pi/c)*(lambda*I_lambda)/E^2"},
      {"density_convention", "physical number density"},
      {"model", "Dominguez et al. 2011"},
      {"model_doi", "10.1111/j.1365-2966.2010.17631.x"},
      {"model_variant", "fiducial"},
      {"photon_energy_convention",
       "local proper photon energy at the tabulated redshift"},
      {"schema", "tabulated-photon-field-v1"},
      {"source_file", fiducial_intensity_path.filename().string()},
      {"source_intensity_convention", "comoving lambda*I_lambda"},
      {"source_intensity_unit", "nW m^-2 sr^-1"},
      {"source_url", "http://side.iaa.es/EBL/files/ebl_dominguez11.out"},
  };

  return data::Table(
      {data::Axis(
           "redshift", "1", data::AxisScale::linear,
           std::vector<double>(redshift_nodes.begin(), redshift_nodes.end())),
       data::Axis("photon_energy", "eV", data::AxisScale::logarithmic,
                  std::move(energies))},
      {data::Field("spectral_number_density", "m^-3 eV^-1",
                   std::move(densities)),
       data::Field("integrated_number_density_over_energy_squared",
                   "m^-3 eV^-2", std::move(integrals))},
      std::move(metadata));
}

} // namespace gnuprop::physics
