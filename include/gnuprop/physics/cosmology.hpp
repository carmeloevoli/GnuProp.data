#pragma once

#include <string>
#include <string_view>

namespace gnuprop::physics {

class Cosmology {
public:
  virtual ~Cosmology() = default;

  virtual std::string_view id() const noexcept = 0;
  virtual double hubble_rate_s_inverse(double redshift) const = 0;

  // Absolute value of dt/dz in seconds.
  double proper_time_per_redshift_s(double redshift) const;
};

class FlatLambdaCdmCosmology final : public Cosmology {
public:
  FlatLambdaCdmCosmology(double hubble_constant_km_s_Mpc,
                         double matter_density_parameter,
                         std::string id = "flat-LambdaCDM");

  static FlatLambdaCdmCosmology planck_2018();

  std::string_view id() const noexcept override { return id_; }
  double hubble_rate_s_inverse(double redshift) const override;

  double hubble_constant_km_s_Mpc() const noexcept {
    return hubble_constant_km_s_Mpc_;
  }
  double matter_density_parameter() const noexcept { return omega_matter_; }
  double dark_energy_density_parameter() const noexcept {
    return 1.0 - omega_matter_;
  }

private:
  double hubble_constant_km_s_Mpc_;
  double hubble_constant_s_inverse_;
  double omega_matter_;
  std::string id_;
};

} // namespace gnuprop::physics
