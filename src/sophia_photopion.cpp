#include "gnuprop/physics/sophia_photopion.hpp"

#include "gnuprop/physics/constants.hpp"
#include "text_input.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace gnuprop::physics {
namespace {

constexpr double gigaelectronvolt_in_eV = 1.0e9;
constexpr double millibarn_in_cm2 = 1.0e-27;

} // namespace

SophiaPhotoPionCrossSection::SophiaPhotoPionCrossSection(
    const std::filesystem::path& path) {
  load(path, proton_, neutron_);
}

void SophiaPhotoPionCrossSection::load(const std::filesystem::path& path,
                                       Data& proton, Data& neutron) {
  const auto rows = detail::read_numeric_csv(path, 4);
  if (rows.size() < 2) {
    throw std::runtime_error("photopion cross section needs at least two nodes in '" +
                             path.string() + "'");
  }

  proton.rest_frame_energy_eV.reserve(rows.size());
  proton.cross_section_cm2.reserve(rows.size());
  neutron.rest_frame_energy_eV.reserve(rows.size());
  neutron.cross_section_cm2.reserve(rows.size());
  for (const auto& row : rows) {
    // Column 1 is the invariant mass squared. It is built with a single fixed
    // nucleon mass and is not used here; the rest-frame photon energy in column
    // 0 is shared exactly by both nucleons.
    const auto rest_frame_energy = row[0] * gigaelectronvolt_in_eV;
    const auto proton_cross_section = row[2] * millibarn_in_cm2;
    const auto neutron_cross_section = row[3] * millibarn_in_cm2;
    if (rest_frame_energy <= 0.0 || proton_cross_section < 0.0 ||
        neutron_cross_section < 0.0) {
      throw std::runtime_error("invalid photopion cross-section value in '" +
                               path.string() + "'");
    }
    if (!proton.rest_frame_energy_eV.empty() &&
        rest_frame_energy <= proton.rest_frame_energy_eV.back()) {
      throw std::runtime_error("photopion energy nodes are not increasing in '" +
                               path.string() + "'");
    }
    proton.rest_frame_energy_eV.push_back(rest_frame_energy);
    proton.cross_section_cm2.push_back(proton_cross_section);
    neutron.rest_frame_energy_eV.push_back(rest_frame_energy);
    neutron.cross_section_cm2.push_back(neutron_cross_section);
  }
}

const SophiaPhotoPionCrossSection::Data& SophiaPhotoPionCrossSection::data(
    Nucleon projectile) const noexcept {
  return projectile == Nucleon::proton ? proton_ : neutron_;
}

const std::vector<double>& SophiaPhotoPionCrossSection::rest_frame_energy_nodes(
    Nucleon projectile) const noexcept {
  return data(projectile).rest_frame_energy_eV;
}

double SophiaPhotoPionCrossSection::cross_section_cm2(
    Nucleon projectile, double rest_frame_photon_energy_eV) const {
  if (!std::isfinite(rest_frame_photon_energy_eV) ||
      rest_frame_photon_energy_eV <= 0.0) {
    throw std::invalid_argument("rest-frame photon energy must be finite and positive");
  }

  const auto& values = data(projectile);
  if (rest_frame_photon_energy_eV < values.rest_frame_energy_eV.front() ||
      rest_frame_photon_energy_eV > values.rest_frame_energy_eV.back()) {
    return 0.0;
  }
  if (rest_frame_photon_energy_eV == values.rest_frame_energy_eV.back()) {
    return values.cross_section_cm2.back();
  }

  const auto upper = std::upper_bound(values.rest_frame_energy_eV.begin(),
                                      values.rest_frame_energy_eV.end(),
                                      rest_frame_photon_energy_eV);
  const auto lower =
      static_cast<std::size_t>(upper - values.rest_frame_energy_eV.begin() - 1);
  const auto fraction =
      (rest_frame_photon_energy_eV - values.rest_frame_energy_eV[lower]) /
      (values.rest_frame_energy_eV[lower + 1] -
       values.rest_frame_energy_eV[lower]);
  return values.cross_section_cm2[lower] +
         fraction * (values.cross_section_cm2[lower + 1] -
                     values.cross_section_cm2[lower]);
}

} // namespace gnuprop::physics
