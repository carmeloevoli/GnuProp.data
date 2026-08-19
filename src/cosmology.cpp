#include "gnuprop/physics/cosmology.hpp"

#include "gnuprop/physics/constants.hpp"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace gnuprop::physics {

double Cosmology::proper_time_per_redshift_s(double redshift) const {
  if (!std::isfinite(redshift) || redshift < 0.0) {
    throw std::invalid_argument("redshift must be finite and non-negative");
  }
  const auto hubble_rate = hubble_rate_s_inverse(redshift);
  if (!std::isfinite(hubble_rate) || hubble_rate <= 0.0) {
    throw std::runtime_error("cosmology returned an invalid Hubble rate");
  }
  return 1.0 / ((1.0 + redshift) * hubble_rate);
}

FlatLambdaCdmCosmology::FlatLambdaCdmCosmology(double hubble_constant_km_s_Mpc,
                                               double matter_density_parameter,
                                               std::string id)
    : hubble_constant_km_s_Mpc_(hubble_constant_km_s_Mpc),
      hubble_constant_s_inverse_(hubble_constant_km_s_Mpc * 1.0e5 /
                                 constants::megaparsec_cm),
      omega_matter_(matter_density_parameter), id_(std::move(id)) {
  if (!std::isfinite(hubble_constant_km_s_Mpc_) ||
      hubble_constant_km_s_Mpc_ <= 0.0 || !std::isfinite(omega_matter_) ||
      omega_matter_ < 0.0 || omega_matter_ > 1.0 || id_.empty()) {
    throw std::invalid_argument("invalid flat Lambda-CDM parameters");
  }
}

FlatLambdaCdmCosmology FlatLambdaCdmCosmology::planck_2018() {
  return FlatLambdaCdmCosmology(67.4, 0.315, "Planck-2018-flat-LambdaCDM");
}

double FlatLambdaCdmCosmology::hubble_rate_s_inverse(double redshift) const {
  if (!std::isfinite(redshift) || redshift < 0.0) {
    throw std::invalid_argument("redshift must be finite and non-negative");
  }
  const auto one_plus_redshift = 1.0 + redshift;
  const auto expansion_squared = omega_matter_ * one_plus_redshift *
                                     one_plus_redshift * one_plus_redshift +
                                 (1.0 - omega_matter_);
  return hubble_constant_s_inverse_ * std::sqrt(expansion_squared);
}

} // namespace gnuprop::physics
