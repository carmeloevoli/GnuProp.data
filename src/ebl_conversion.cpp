#include "gnuprop/physics/ebl_conversion.hpp"

#include "ebl_conversion_detail.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <string>

namespace gnuprop::physics {
namespace {

constexpr double speed_of_light_m_per_s = 299792458.0;
constexpr double electronvolt_J = 1.602176634e-19;
constexpr double hc_eV_micrometre = 1.2398419843320026;
constexpr double nanowatt_in_watt = 1.0e-9;
constexpr double pi = 3.141592653589793238462643383279502884;

void require_component(const std::string &actual, const char *expected,
                       const char *kind) {
  if (actual != expected) {
    throw std::invalid_argument(std::string("EBL table ") + kind +
                                " must be '" + expected + "', got '" + actual +
                                "'");
  }
}

void require_single_line(const std::string &text, const std::string &what) {
  if (text.find_first_of("\r\n") != std::string::npos) {
    throw std::invalid_argument(what + " cannot contain a newline");
  }
}

double integrate_positive_power_law(double first_energy, double last_energy,
                                    double first_density, double last_density) {
  const auto ratio = last_energy / first_energy;
  const auto power = std::log(last_density / first_density) / std::log(ratio);
  const auto exponent = power - 1.0;
  if (std::abs(exponent) < 1.0e-10) {
    return first_density / first_energy * std::log(ratio);
  }
  return first_density / first_energy * (std::pow(ratio, exponent) - 1.0) /
         exponent;
}

double segment_integral(double first_energy, double last_energy,
                        double first_density, double last_density) {
  if (first_density > 0.0 && last_density > 0.0) {
    return integrate_positive_power_law(first_energy, last_energy,
                                        first_density, last_density);
  }
  return 0.5 * (first_density / first_energy + last_density / last_energy) *
         std::log(last_energy / first_energy);
}

} // namespace

namespace detail {

double photon_energy_from_wavelength_micrometre(double wavelength_micrometre) {
  if (!std::isfinite(wavelength_micrometre) || wavelength_micrometre <= 0.0) {
    throw std::invalid_argument(
        "photon wavelength must be finite and positive");
  }
  return hc_eV_micrometre / wavelength_micrometre;
}

double physical_density_from_comoving_intensity(double lambda_i_lambda_nW_m2_sr,
                                                double photon_energy_eV,
                                                double redshift) {
  if (!std::isfinite(lambda_i_lambda_nW_m2_sr) ||
      lambda_i_lambda_nW_m2_sr < 0.0 || !std::isfinite(photon_energy_eV) ||
      photon_energy_eV <= 0.0 || !std::isfinite(redshift) || redshift < 0.0) {
    throw std::invalid_argument(
        "invalid value in comoving-intensity to physical-density conversion");
  }
  const auto energy_density_J_m3 = 4.0 * pi / speed_of_light_m_per_s *
                                   nanowatt_in_watt * lambda_i_lambda_nW_m2_sr;
  const auto comoving_density = energy_density_J_m3 / electronvolt_J /
                                (photon_energy_eV * photon_energy_eV);
  const auto one_plus_redshift = 1.0 + redshift;
  return comoving_density * one_plus_redshift * one_plus_redshift *
         one_plus_redshift;
}

std::vector<double> integrate_density_over_energy_squared(
    const std::vector<double> &photon_energies_eV,
    const std::vector<double> &spectral_density_m3_eV,
    std::size_t redshift_count) {
  if (photon_energies_eV.size() < 2 || redshift_count == 0 ||
      spectral_density_m3_eV.size() !=
          redshift_count * photon_energies_eV.size()) {
    throw std::invalid_argument("invalid rectangular EBL density grid");
  }

  std::vector<double> result(spectral_density_m3_eV.size(), 0.0);
  const auto energy_count = photon_energies_eV.size();
  for (std::size_t z = 0; z < redshift_count; ++z) {
    const auto offset = z * energy_count;
    for (std::size_t e = energy_count - 1; e-- > 0;) {
      result[offset + e] =
          result[offset + e + 1] +
          segment_integral(photon_energies_eV[e], photon_energies_eV[e + 1],
                           spectral_density_m3_eV[offset + e],
                           spectral_density_m3_eV[offset + e + 1]);
    }
  }
  return result;
}

} // namespace detail

void write_ebl_photon_field(const std::filesystem::path &path,
                            const data::Table &table) {
  if (table.axes().size() != 2 || table.fields().size() != 2) {
    throw std::invalid_argument(
        "canonical EBL table requires two axes and two fields");
  }
  const auto &redshift = table.axes()[0];
  const auto &energy = table.axes()[1];
  const auto &density = table.fields()[0];
  const auto &integral = table.fields()[1];
  require_component(redshift.name(), "redshift", "first axis name");
  require_component(redshift.unit(), "1", "first axis unit");
  require_component(energy.name(), "photon_energy", "second axis name");
  require_component(energy.unit(), "eV", "second axis unit");
  require_component(density.name(), "spectral_number_density",
                    "first field name");
  require_component(density.unit(), "m^-3 eV^-1", "first field unit");
  require_component(integral.name(),
                    "integrated_number_density_over_energy_squared",
                    "second field name");
  require_component(integral.unit(), "m^-3 eV^-2", "second field unit");
  if (redshift.scale() != data::AxisScale::linear ||
      energy.scale() != data::AxisScale::logarithmic) {
    throw std::invalid_argument("canonical EBL table requires linear redshift "
                                "and logarithmic energy axes");
  }
  if (redshift.nodes().front() < 0.0 ||
      std::any_of(density.values().begin(), density.values().end(),
                  [](double value) { return value < 0.0; }) ||
      std::any_of(integral.values().begin(), integral.values().end(),
                  [](double value) { return value < 0.0; })) {
    throw std::invalid_argument(
        "canonical EBL table contains a negative physical value");
  }
  const auto schema = table.metadata().find("schema");
  if (schema == table.metadata().end() ||
      schema->second != "tabulated-photon-field-v1") {
    throw std::invalid_argument("canonical EBL table metadata schema must be "
                                "tabulated-photon-field-v1");
  }
  const auto energy_convention =
      table.metadata().find("photon_energy_convention");
  if (energy_convention == table.metadata().end() ||
      energy_convention->second !=
          "local proper photon energy at the tabulated redshift") {
    throw std::invalid_argument(
        "canonical EBL table photon_energy_convention must be 'local proper "
        "photon energy at the tabulated redshift'");
  }
  const auto energy_count = energy.nodes().size();
  for (std::size_t z = 0; z < redshift.nodes().size(); ++z) {
    for (std::size_t e = 1; e < energy_count; ++e) {
      if (integral.values()[z * energy_count + e] >
          integral.values()[z * energy_count + e - 1]) {
        throw std::invalid_argument("canonical EBL integrated density must be "
                                    "non-increasing in energy");
      }
    }
  }
  for (const auto &item : table.metadata()) {
    require_single_line(item.first, "metadata key");
    require_single_line(item.second, "metadata value");
  }

  std::ofstream output(path);
  if (!output) {
    throw std::runtime_error("cannot open output file '" + path.string() + "'");
  }
  output << "# GnuProp.data canonical EBL photon field v1\n";
  for (const auto &item : table.metadata()) {
    output << "# " << item.first << ": " << item.second << '\n';
  }
  output << "# columns: redshift, photon_energy_eV, "
            "spectral_number_density_m^-3_eV^-1, "
            "integral_n_over_E2_m^-3_eV^-2\n";
  output << std::scientific
         << std::setprecision(std::numeric_limits<double>::max_digits10);

  for (std::size_t z = 0; z < redshift.nodes().size(); ++z) {
    for (std::size_t e = 0; e < energy_count; ++e) {
      const auto index = z * energy_count + e;
      output << redshift.nodes()[z] << ", " << energy.nodes()[e] << ", "
             << density.values()[index] << ", " << integral.values()[index]
             << '\n';
    }
  }
  if (!output) {
    throw std::runtime_error("failed while writing output file '" +
                             path.string() + "'");
  }
}

} // namespace gnuprop::physics
