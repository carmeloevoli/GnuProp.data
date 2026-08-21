#pragma once

#include <string_view>
#include <utility>
#include <vector>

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

  // Append internal photon-energy points at which an interaction integrator
  // should split. Analytic fields normally need none; tabulated fields expose
  // their interpolation knots so quadrature panels never straddle them.
  virtual void append_interaction_energy_breakpoints_eV(
      double redshift, double minimum_energy_eV, double maximum_energy_eV,
      std::vector<double> &breakpoints) const {
    static_cast<void>(redshift);
    static_cast<void>(minimum_energy_eV);
    static_cast<void>(maximum_energy_eV);
    static_cast<void>(breakpoints);
  }

  // Closed redshift interval supported by the model. The upper endpoint may
  // be positive infinity for an analytic model.
  virtual std::pair<double, double> redshift_range() const noexcept = 0;
};

} // namespace gnuprop::physics
