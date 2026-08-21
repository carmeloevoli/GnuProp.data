#pragma once

#include "gnuprop/physics/photon_field.hpp"

#include <filesystem>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace gnuprop::physics {

// Reads the GnuProp.data canonical four-column EBL representation:
//   z, E [eV], n(E,z) [m^-3 eV^-1], integral n/E^2 [m^-3 eV^-2].
// E is local proper photon energy at z. Values in the file are interpreted as
// physical densities exactly once.
class TabulatedPhotonField final : public PhotonField {
public:
  TabulatedPhotonField(std::string id, const std::filesystem::path &path);

  std::string_view id() const noexcept override { return id_; }
  double spectral_number_density(double photon_energy_eV,
                                 double redshift) const override;
  double
  integrated_number_density_over_energy_squared(double minimum_photon_energy_eV,
                                                double redshift) const override;
  std::pair<double, double>
  interaction_energy_range_eV(double redshift) const override;
  void append_interaction_energy_breakpoints_eV(
      double redshift, double minimum_energy_eV, double maximum_energy_eV,
      std::vector<double> &breakpoints) const override;
  std::pair<double, double> redshift_range() const noexcept override;

  const std::vector<double> &redshift_nodes() const noexcept {
    return redshifts_;
  }
  const std::vector<double> &photon_energy_nodes_eV() const noexcept {
    return photon_energies_eV_;
  }

private:
  std::size_t offset(std::size_t redshift_index,
                     std::size_t energy_index) const noexcept;
  double interpolate_quantity(const std::vector<double> &values,
                              double photon_energy_eV, double redshift) const;
  double interpolate_at_energy_node(const std::vector<double> &values,
                                    std::size_t energy_index,
                                    double redshift) const;
  void require_supported_redshift(double redshift) const;

  std::string id_;
  std::vector<double> redshifts_;
  std::vector<double> photon_energies_eV_;
  std::vector<double> log_photon_energies_eV_;
  std::vector<double> density_cm3_eV_;
  std::vector<double> integral_cm3_eV2_;
};

} // namespace gnuprop::physics
