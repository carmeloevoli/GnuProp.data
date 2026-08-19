#pragma once

#include "gnuprop/physics/photopion_model.hpp"

#include <filesystem>
#include <string_view>
#include <vector>

namespace gnuprop::physics {

class SophiaPhotoPionCrossSection final : public PhotoPionCrossSection {
public:
  // Reads the shared table: eps_prime [GeV], s [GeV^2], sigma_proton [mb],
  // sigma_neutron [mb]. The rest-frame photon energy is taken from the first
  // column; the s column is informational and is built with one fixed mass.
  explicit SophiaPhotoPionCrossSection(const std::filesystem::path& path);

  std::string_view id() const noexcept override {
    return "SOPHIA-tabulated-cross-section-v1";
  }
  const std::vector<double>& rest_frame_energy_nodes(
      Nucleon projectile) const noexcept override;
  double cross_section_cm2(Nucleon projectile,
                           double rest_frame_photon_energy_eV) const override;

private:
  struct Data {
    std::vector<double> rest_frame_energy_eV;
    std::vector<double> cross_section_cm2;
  };

  static void load(const std::filesystem::path& path, Data& proton,
                   Data& neutron);
  const Data& data(Nucleon projectile) const noexcept;

  Data proton_;
  Data neutron_;
};

} // namespace gnuprop::physics
