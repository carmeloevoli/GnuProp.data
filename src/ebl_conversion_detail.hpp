#pragma once

#include <cstddef>
#include <vector>

namespace gnuprop::physics::detail {

double photon_energy_from_wavelength_micrometre(double wavelength_micrometre);

double physical_density_from_comoving_intensity(double lambda_i_lambda_nW_m2_sr,
                                                double photon_energy_eV,
                                                double redshift);

std::vector<double> integrate_density_over_energy_squared(
    const std::vector<double> &photon_energies_eV,
    const std::vector<double> &spectral_density_m3_eV,
    std::size_t redshift_count);

} // namespace gnuprop::physics::detail
