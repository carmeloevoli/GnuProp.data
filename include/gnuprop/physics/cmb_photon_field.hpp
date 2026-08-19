#pragma once

#include "gnuprop/physics/photon_field.hpp"

#include <string_view>
#include <utility>

namespace gnuprop::physics {

class CmbPhotonField final : public PhotonField {
public:
  explicit CmbPhotonField(double present_temperature_K = 2.72548);

  std::string_view id() const noexcept override { return "CMB-Fixsen2009"; }
  double spectral_number_density(double photon_energy_eV,
                                 double redshift) const override;
  double
  integrated_number_density_over_energy_squared(double minimum_photon_energy_eV,
                                                double redshift) const override;
  std::pair<double, double>
  interaction_energy_range_eV(double redshift) const override;
  std::pair<double, double> redshift_range() const noexcept override;

  double present_temperature_K() const noexcept {
    return present_temperature_K_;
  }

private:
  double present_temperature_K_;
};

} // namespace gnuprop::physics
