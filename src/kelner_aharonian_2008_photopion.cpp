#include "gnuprop/physics/kelner_aharonian_2008_photopion.hpp"

#include "gnuprop/physics/constants.hpp"

#include "text_input.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

namespace gnuprop::physics {
namespace {

constexpr double log_two = 0.693147180559945309417232121458176568;

struct Bracket {
  std::size_t lower;
  double fraction;
};

Bracket bracket(double value, const std::vector<double> &nodes) {
  if (value == nodes.back()) {
    return {nodes.size() - 2, 1.0};
  }
  const auto upper = std::upper_bound(nodes.begin(), nodes.end(), value);
  const auto lower = static_cast<std::size_t>(upper - nodes.begin() - 1);
  return {lower, (value - nodes[lower]) / (nodes[lower + 1] - nodes[lower])};
}

double mix(double lower, double upper, double fraction) {
  return lower + fraction * (upper - lower);
}

double nonnegative_sqrt(double value) {
  if (value < 0.0 && value > -1.0e-14) {
    return 0.0;
  }
  if (value < 0.0) {
    throw std::runtime_error(
        "Kelner-Aharonian kinematic square root became negative");
  }
  return std::sqrt(value);
}

double spectral_shape(double x, double x_minimum, double x_maximum,
                      const KelnerAharonianFitParameters &parameters,
                      double psi) {
  if (!(x_minimum > 0.0) || !(x_maximum > x_minimum) || psi < 0.0) {
    throw std::runtime_error(
        "Kelner-Aharonian model produced invalid kinematic bounds");
  }
  if (x < x_minimum) {
    return parameters.normalization_cm3_per_s * std::pow(log_two, psi);
  }
  if (x >= x_maximum) {
    return 0.0;
  }

  const auto y = (x - x_minimum) / (x_maximum - x_minimum);
  const auto log_energy_ratio = std::log(x / x_minimum);
  const auto cutoff = std::log(2.0 / (1.0 + y * y));
  const auto result =
      parameters.normalization_cm3_per_s *
      std::exp(-parameters.shape_s *
               std::pow(log_energy_ratio, parameters.shape_delta)) *
      std::pow(cutoff, psi);
  if (!std::isfinite(result) || result < 0.0) {
    throw std::runtime_error(
        "Kelner-Aharonian spectral shape produced an invalid value");
  }
  return result;
}

} // namespace

std::size_t
KelnerAharonian2008PhotoPionModel::table_index(PhotoPionSecondary secondary) {
  switch (secondary) {
  case PhotoPionSecondary::gamma:
    return 0;
  case PhotoPionSecondary::electron:
    return 1;
  case PhotoPionSecondary::positron:
    return 2;
  case PhotoPionSecondary::electron_neutrino:
    return 3;
  case PhotoPionSecondary::electron_antineutrino:
    return 4;
  case PhotoPionSecondary::muon_neutrino:
    return 5;
  case PhotoPionSecondary::muon_antineutrino:
    return 6;
  case PhotoPionSecondary::all_neutrinos:
    break;
  }
  throw std::invalid_argument(
      "the aggregate neutrino channel has no parameter table");
}

KelnerAharonian2008PhotoPionModel::ParameterTable
KelnerAharonian2008PhotoPionModel::load_parameter_table(
    const std::filesystem::path &path, PhotoPionSecondary secondary) {
  const auto rows = detail::read_numeric_csv(path, 4);
  if (rows.size() < 2) {
    throw std::runtime_error("Kelner-Aharonian parameter table '" +
                             path.string() + "' requires at least two rows");
  }

  ParameterTable result;
  result.rho.reserve(rows.size());
  result.log_rho.reserve(rows.size());
  result.shape_s.reserve(rows.size());
  result.shape_delta.reserve(rows.size());
  result.log_normalization.reserve(rows.size());
  for (const auto &row : rows) {
    const auto rho = row[0];
    if (!(rho > 1.0) || (!result.rho.empty() && rho <= result.rho.back()) ||
        row[1] < 0.0 || row[2] < 0.0 || !(row[3] > 0.0)) {
      throw std::runtime_error(
          "invalid Kelner-Aharonian parameters for '" +
          std::string(photo_pion_secondary_name(secondary)) + "' in '" +
          path.string() + "'");
    }
    result.rho.push_back(rho);
    result.log_rho.push_back(std::log(rho));
    result.shape_s.push_back(row[1]);
    result.shape_delta.push_back(row[2]);
    result.log_normalization.push_back(std::log(row[3]));
  }
  return result;
}

KelnerAharonian2008PhotoPionModel::KelnerAharonian2008PhotoPionModel(
    const std::filesystem::path &parameter_directory)
    : tables_{load_parameter_table(parameter_directory /
                                       "xsecs_KA2018_gamma.txt",
                                   PhotoPionSecondary::gamma),
              load_parameter_table(parameter_directory /
                                       "xsecs_KA2018_electron.txt",
                                   PhotoPionSecondary::electron),
              load_parameter_table(parameter_directory /
                                       "xsecs_KA2018_positron.txt",
                                   PhotoPionSecondary::positron),
              load_parameter_table(parameter_directory /
                                       "xsecs_KA2018_nuElectron.txt",
                                   PhotoPionSecondary::electron_neutrino),
              load_parameter_table(parameter_directory /
                                       "xsecs_KA2018_antiNuElectron.txt",
                                   PhotoPionSecondary::electron_antineutrino),
              load_parameter_table(parameter_directory /
                                       "xsecs_KA2018_nuMu.txt",
                                   PhotoPionSecondary::muon_neutrino),
              load_parameter_table(parameter_directory /
                                       "xsecs_KA2018_antiNuMu.txt",
                                   PhotoPionSecondary::muon_antineutrino)},
      mass_ratio_(constants::neutral_pion_mass_eV / constants::proton_mass_eV),
      eta_threshold_(2.0 * mass_ratio_ + mass_ratio_ * mass_ratio_) {}

KelnerAharonianFitParameters
KelnerAharonian2008PhotoPionModel::fit_parameters(PhotoPionSecondary secondary,
                                                  double rho) const {
  if (!std::isfinite(rho) || rho <= 0.0) {
    throw std::invalid_argument("Kelner-Aharonian rho must be positive");
  }
  const auto &table = tables_[table_index(secondary)];
  if (rho < table.rho.front() || rho > table.rho.back()) {
    return {0.0, 0.0, 0.0};
  }
  const auto location = bracket(std::log(rho), table.log_rho);
  return {mix(table.shape_s[location.lower], table.shape_s[location.lower + 1],
              location.fraction),
          mix(table.shape_delta[location.lower],
              table.shape_delta[location.lower + 1], location.fraction),
          std::exp(mix(table.log_normalization[location.lower],
                       table.log_normalization[location.lower + 1],
                       location.fraction))};
}

const std::vector<double> &KelnerAharonian2008PhotoPionModel::rho_nodes(
    PhotoPionSecondary secondary) const {
  return tables_[table_index(secondary)].rho;
}

double KelnerAharonian2008PhotoPionModel::primitive_kernel_cm3_per_s(
    PhotoPionSecondary secondary, double eta, double energy_fraction) const {
  const auto rho = eta / eta_threshold_;
  const auto parameters = fit_parameters(secondary, rho);
  if (parameters.normalization_cm3_per_s == 0.0) {
    return 0.0;
  }

  const auto r_squared = mass_ratio_ * mass_ratio_;
  const auto pion_discriminant = (eta - r_squared - 2.0 * mass_ratio_) *
                                 (eta - r_squared + 2.0 * mass_ratio_);
  const auto pion_root = nonnegative_sqrt(pion_discriminant);
  const auto denominator = 2.0 * (1.0 + eta);
  const auto x_minus = (eta + r_squared - pion_root) / denominator;
  const auto x_plus = (eta + r_squared + pion_root) / denominator;

  double x_minimum{};
  double x_maximum{};
  double psi{};
  switch (secondary) {
  case PhotoPionSecondary::gamma:
    x_minimum = x_minus;
    x_maximum = x_plus;
    psi = 2.5 + 0.4 * std::log(rho);
    break;
  case PhotoPionSecondary::positron:
  case PhotoPionSecondary::electron_neutrino:
  case PhotoPionSecondary::muon_antineutrino:
    x_minimum = x_minus / 4.0;
    x_maximum = x_plus;
    psi = 2.5 + 1.4 * std::log(rho);
    break;
  case PhotoPionSecondary::muon_neutrino:
    x_minimum = 0.427 * x_minus;
    if (rho < 2.14) {
      x_maximum = 0.427 * x_plus;
    } else if (rho < 10.0) {
      x_maximum = (0.427 + 0.0729 * (rho - 2.14)) * x_plus;
    } else {
      x_maximum = x_plus;
    }
    psi = 2.5 + 1.4 * std::log(rho);
    break;
  case PhotoPionSecondary::electron:
  case PhotoPionSecondary::electron_antineutrino: {
    const auto pair_root =
        nonnegative_sqrt(eta * (eta - 4.0 * mass_ratio_ * (1.0 + mass_ratio_)));
    // The factor 1/2 in x'_-=x_min/2 is correction (2) of the
    // 2010 erratum; the original article printed the same bound for +/-.
    x_minimum = (eta - 2.0 * mass_ratio_ - pair_root) / (4.0 * (1.0 + eta));
    x_maximum = (eta - 2.0 * mass_ratio_ + pair_root) / denominator;
    psi = rho > 4.0 ? 6.0 * (1.0 - std::exp(1.5 * (4.0 - rho))) : 0.0;
    break;
  }
  case PhotoPionSecondary::all_neutrinos:
    throw std::invalid_argument(
        "aggregate neutrinos must be evaluated through the public kernel");
  }
  return spectral_shape(energy_fraction, x_minimum, x_maximum, parameters, psi);
}

double KelnerAharonian2008PhotoPionModel::production_kernel_cm3_per_s(
    PhotoPionSecondary secondary, double eta, double energy_fraction) const {
  if (!std::isfinite(eta) || eta < 0.0) {
    throw std::invalid_argument(
        "Kelner-Aharonian eta must be finite and non-negative");
  }
  if (!std::isfinite(energy_fraction) || energy_fraction < 0.0 ||
      energy_fraction > 1.0) {
    throw std::invalid_argument(
        "secondary energy fraction must be finite and in [0,1]");
  }
  if (eta < eta_threshold_) {
    return 0.0;
  }
  if (secondary == PhotoPionSecondary::all_neutrinos) {
    return primitive_kernel_cm3_per_s(PhotoPionSecondary::electron_neutrino,
                                      eta, energy_fraction) +
           primitive_kernel_cm3_per_s(PhotoPionSecondary::electron_antineutrino,
                                      eta, energy_fraction) +
           primitive_kernel_cm3_per_s(PhotoPionSecondary::muon_neutrino, eta,
                                      energy_fraction) +
           primitive_kernel_cm3_per_s(PhotoPionSecondary::muon_antineutrino,
                                      eta, energy_fraction);
  }
  return primitive_kernel_cm3_per_s(secondary, eta, energy_fraction);
}

std::vector<double>
KelnerAharonian2008PhotoPionModel::integration_breakpoints_eta() const {
  std::vector<double> rho_breakpoints{2.14, 4.0, 10.0};
  for (const auto &table : tables_) {
    rho_breakpoints.insert(rho_breakpoints.end(), table.rho.begin(),
                           table.rho.end());
  }
  std::sort(rho_breakpoints.begin(), rho_breakpoints.end());
  rho_breakpoints.erase(
      std::unique(rho_breakpoints.begin(), rho_breakpoints.end()),
      rho_breakpoints.end());
  std::vector<double> result;
  result.reserve(rho_breakpoints.size());
  for (const auto rho : rho_breakpoints) {
    result.push_back(rho * eta_threshold_);
  }
  return result;
}

} // namespace gnuprop::physics
