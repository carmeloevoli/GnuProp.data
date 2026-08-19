#include "gnuprop/physics/sophia_tabulated_inelasticity.hpp"

#include "text_input.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace gnuprop::physics {
namespace {

constexpr double gigaelectronvolt_in_eV = 1.0e9;

} // namespace

SophiaTabulatedPhotoPionInelasticity::SophiaTabulatedPhotoPionInelasticity(
    const std::filesystem::path& path) {
  // Columns are eps' [GeV], kappa, and kappa's statistical error. The error is
  // provenance for the table and is not used in the interpolation.
  const auto rows = detail::read_numeric_csv(path, 3);
  if (rows.size() < 2) {
    throw std::runtime_error("photopion inelasticity needs at least two nodes in '" +
                             path.string() + "'");
  }

  rest_frame_energy_eV_.reserve(rows.size());
  inelasticity_.reserve(rows.size());
  for (const auto& row : rows) {
    const auto energy = row[0] * gigaelectronvolt_in_eV;
    const auto inelasticity = row[1];
    if (!std::isfinite(energy) || energy <= 0.0 ||
        !std::isfinite(inelasticity) || inelasticity <= 0.0 ||
        inelasticity >= 1.0) {
      throw std::runtime_error("invalid photopion inelasticity value in '" +
                               path.string() + "'");
    }
    if (!rest_frame_energy_eV_.empty() &&
        energy <= rest_frame_energy_eV_.back()) {
      throw std::runtime_error("photopion inelasticity nodes are not increasing in '" +
                               path.string() + "'");
    }
    rest_frame_energy_eV_.push_back(energy);
    inelasticity_.push_back(inelasticity);
  }
}

double SophiaTabulatedPhotoPionInelasticity::mean_inelasticity(
    Nucleon, double rest_frame_photon_energy_eV) const {
  if (!std::isfinite(rest_frame_photon_energy_eV) ||
      rest_frame_photon_energy_eV <= 0.0) {
    throw std::invalid_argument(
        "rest-frame photon energy must be finite and positive");
  }
  if (rest_frame_photon_energy_eV <= rest_frame_energy_eV_.front()) {
    return inelasticity_.front();
  }
  if (rest_frame_photon_energy_eV >= rest_frame_energy_eV_.back()) {
    return inelasticity_.back();
  }

  const auto upper = std::upper_bound(rest_frame_energy_eV_.begin(),
                                      rest_frame_energy_eV_.end(),
                                      rest_frame_photon_energy_eV);
  const auto lower =
      static_cast<std::size_t>(upper - rest_frame_energy_eV_.begin() - 1);
  const auto fraction =
      (rest_frame_photon_energy_eV - rest_frame_energy_eV_[lower]) /
      (rest_frame_energy_eV_[lower + 1] - rest_frame_energy_eV_[lower]);
  return inelasticity_[lower] +
         fraction * (inelasticity_[lower + 1] - inelasticity_[lower]);
}

} // namespace gnuprop::physics
