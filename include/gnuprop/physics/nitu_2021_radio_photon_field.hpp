#pragma once

#include "gnuprop/physics/photon_field.hpp"

#include <string_view>
#include <utility>

namespace gnuprop::physics {

// Universal radio background fit of Nitu et al. (2021), as parameterized by
// CRPropa3-data. The comoving spectral density at fixed local photon energy is
// held constant: physical densities therefore scale as (1+z)^3.
class Nitu2021RadioPhotonField final : public PhotonField {
public:
  std::string_view id() const noexcept override { return "URB-Nitu2021"; }

  double spectral_number_density(double photon_energy_eV,
                                 double redshift) const override;
  double integrated_number_density_over_energy_squared(
      double minimum_photon_energy_eV, double redshift) const override;
  std::pair<double, double>
  interaction_energy_range_eV(double redshift) const override;
  std::pair<double, double> redshift_range() const noexcept override;

  static constexpr double minimum_frequency_Hz() noexcept { return 1.0e3; }
  static constexpr double maximum_frequency_Hz() noexcept { return 1.0e12; }
};

} // namespace gnuprop::physics
