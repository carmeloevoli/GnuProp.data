#include "gnuprop/physics/tabulated_photopion_secondary_model.hpp"

#include "text_input.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <stdexcept>

namespace gnuprop::physics {
namespace {

std::string read_source_model(const std::filesystem::path &path) {
  std::ifstream stream(path);
  std::string line;
  while (std::getline(stream, line)) {
    if (line.empty() || line.front() != '#') {
      break;
    }
    const auto key = line.find("model:");
    if (key != std::string::npos) {
      auto value = line.substr(key + 6);
      const auto first = value.find_first_not_of(" \t");
      const auto last = value.find_last_not_of(" \t\r");
      if (first != std::string::npos) {
        return value.substr(first, last - first + 1);
      }
    }
  }
  return "unrecorded";
}

} // namespace

TabulatedPhotoPionSecondaryModel::TabulatedPhotoPionSecondaryModel(
    const std::filesystem::path &path) {
  const auto rows = detail::read_numeric_csv(path, 4);
  if (rows.size() < 4) {
    throw std::runtime_error("photopion kernel table '" + path.string() +
                             "' requires at least four rows");
  }

  // The file is written with eta varying slowest, so the first eta block fixes
  // the energy-fraction grid that every later block has to repeat exactly.
  for (const auto &row : rows) {
    if (!fraction_.empty() && row[0] != eta_.front()) {
      break;
    }
    if (!fraction_.empty() && row[1] <= fraction_.back()) {
      throw std::runtime_error("energy-fraction nodes are not increasing in '" +
                               path.string() + "'");
    }
    if (eta_.empty()) {
      eta_.push_back(row[0]);
    }
    fraction_.push_back(row[1]);
  }
  const auto fraction_count = fraction_.size();
  if (fraction_count < 2 || rows.size() % fraction_count != 0) {
    throw std::runtime_error("photopion kernel table '" + path.string() +
                             "' is not a rectangular (eta, x) grid");
  }

  eta_.clear();
  const auto eta_count = rows.size() / fraction_count;
  gamma_.reserve(rows.size());
  neutrino_.reserve(rows.size());
  for (std::size_t block = 0; block < eta_count; ++block) {
    const auto &first = rows[block * fraction_count];
    if (!(first[0] > 0.0) || (!eta_.empty() && first[0] <= eta_.back())) {
      throw std::runtime_error("eta nodes are not increasing in '" +
                               path.string() + "'");
    }
    eta_.push_back(first[0]);
    for (std::size_t index = 0; index < fraction_count; ++index) {
      const auto &row = rows[block * fraction_count + index];
      if (row[0] != first[0] || row[1] != fraction_[index] || row[2] < 0.0 ||
          row[3] < 0.0) {
        throw std::runtime_error("photopion kernel table '" + path.string() +
                                 "' is not a rectangular (eta, x) grid");
      }
      gamma_.push_back(row[2]);
      neutrino_.push_back(row[3]);
    }
  }
  if (eta_.size() < 2 || !(fraction_.front() > 0.0)) {
    throw std::runtime_error("photopion kernel table '" + path.string() +
                             "' has an unusable grid");
  }

  log_eta_.reserve(eta_.size());
  for (const auto value : eta_) {
    log_eta_.push_back(std::log(value));
  }
  log_fraction_.reserve(fraction_.size());
  for (const auto value : fraction_) {
    log_fraction_.push_back(std::log(value));
  }
  id_ = "tabulated-photopion-kernel-v1(" + read_source_model(path) + ")";
}

double TabulatedPhotoPionSecondaryModel::interpolate(
    const std::vector<double> &values, double eta,
    double energy_fraction) const {
  const auto log_eta = std::log(eta);
  const auto eta_position =
      std::upper_bound(log_eta_.begin(), log_eta_.end(), log_eta);
  const auto row = static_cast<std::size_t>(
      std::min<std::ptrdiff_t>(std::max<std::ptrdiff_t>(
                                   eta_position - log_eta_.begin() - 1, 0),
                               static_cast<std::ptrdiff_t>(eta_.size()) - 2));
  const auto eta_fraction =
      (log_eta - log_eta_[row]) / (log_eta_[row + 1] - log_eta_[row]);

  // Below the tabulated x range the kernel is on its plateau, so the first
  // column is the value, not a boundary to fall off.
  std::size_t column = 0;
  double column_fraction = 0.0;
  if (energy_fraction > fraction_.front()) {
    const auto log_fraction = std::log(energy_fraction);
    const auto position =
        std::upper_bound(log_fraction_.begin(), log_fraction_.end(),
                         log_fraction);
    column = static_cast<std::size_t>(std::min<std::ptrdiff_t>(
        position - log_fraction_.begin() - 1,
        static_cast<std::ptrdiff_t>(fraction_.size()) - 2));
    column_fraction = (log_fraction - log_fraction_[column]) /
                      (log_fraction_[column + 1] - log_fraction_[column]);
  }

  const auto stride = fraction_.size();
  const auto lower_left = values[row * stride + column];
  const auto lower_right = values[row * stride + column + 1];
  const auto upper_left = values[(row + 1) * stride + column];
  const auto upper_right = values[(row + 1) * stride + column + 1];
  const auto at_lower_eta =
      lower_left + column_fraction * (lower_right - lower_left);
  const auto at_upper_eta =
      upper_left + column_fraction * (upper_right - upper_left);
  return std::max(0.0,
                  at_lower_eta + eta_fraction * (at_upper_eta - at_lower_eta));
}

double TabulatedPhotoPionSecondaryModel::production_kernel_cm3_per_s(
    PhotoPionSecondary secondary, double eta, double energy_fraction) const {
  if (!std::isfinite(eta) || eta < 0.0) {
    throw std::invalid_argument("eta must be finite and non-negative");
  }
  if (!std::isfinite(energy_fraction) || energy_fraction < 0.0 ||
      energy_fraction > 1.0) {
    throw std::invalid_argument(
        "secondary energy fraction must be finite and in [0,1]");
  }
  if (eta < eta_.front() || eta > eta_.back() || energy_fraction == 0.0) {
    return 0.0;
  }
  switch (secondary) {
  case PhotoPionSecondary::gamma:
    return interpolate(gamma_, eta, energy_fraction);
  case PhotoPionSecondary::all_neutrinos:
    return interpolate(neutrino_, eta, energy_fraction);
  default:
    break;
  }
  throw std::invalid_argument(
      "the tabulated kernel stores only gamma and flavour-summed neutrinos");
}

std::vector<double>
TabulatedPhotoPionSecondaryModel::integration_breakpoints_eta() const {
  return eta_;
}

} // namespace gnuprop::physics
