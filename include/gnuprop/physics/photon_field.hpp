#pragma once

#include <string_view>
#include <utility>

namespace gnuprop::physics {

// Isotropic differential photon number density dn/dE.
//
// Canonical units at this interface are:
//   photon_energy: local proper energy at redshift z, in eV
//   redshift: dimensionless
//   return value: cm^-3 eV^-1 (physical, not comoving, density)
class PhotonField {
public:
  virtual ~PhotonField() = default;

  virtual std::string_view id() const noexcept = 0;
  virtual double spectral_number_density(double photon_energy,
                                         double redshift) const = 0;

  // Integral from minimum_photon_energy to infinity of n(E,z)/E^2 dE.
  // The result is in cm^-3 eV^-2. A tabulated field returns zero above its
  // documented support and includes all of its support when the lower bound
  // lies below it.
  virtual double
  integrated_number_density_over_energy_squared(double minimum_photon_energy,
                                                double redshift) const = 0;

  // Finite numerical support used for interaction integrals. The lower bound
  // may be zero; the upper bound must be finite and positive. An analytic
  // field may truncate a negligible tail and must document that choice.
  virtual std::pair<double, double>
  interaction_energy_range_eV(double redshift) const = 0;

  // Closed redshift interval supported by the model. The upper endpoint may
  // be positive infinity for an analytic model.
  virtual std::pair<double, double> redshift_range() const noexcept = 0;
};

} // namespace gnuprop::physics
