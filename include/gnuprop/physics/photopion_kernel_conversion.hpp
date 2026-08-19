#pragma once

#include "gnuprop/physics/photopion_secondary_model.hpp"

#include <cstddef>
#include <filesystem>
#include <string>
#include <vector>

namespace gnuprop::physics {

// Grid on which a photopion production kernel is tabulated. The eta grid is
// logarithmic over the model's supported range and always contains the model's
// own integration breakpoints, so every kink the fit has -- native parameter
// nodes and analytic branch boundaries -- lands exactly on a node.
struct PhotoPionKernelGrid {
  // Phi is flat below x_minus, whose smallest value over the eta domain is
  // about 3e-4, so nothing is lost by starting the grid at 1e-4 as long as the
  // consumer clamps rather than zeroes below it.
  double minimum_energy_fraction = 1.0e-4;
  double maximum_energy_fraction = 1.0;
  std::size_t energy_fraction_nodes = 200;
  std::size_t eta_nodes = 200;
};

std::vector<double> photopion_kernel_eta_nodes(
    const PhotoPionSecondaryProductionModel &model,
    const PhotoPionKernelGrid &grid);

std::vector<double> photopion_kernel_energy_fraction_nodes(
    const PhotoPionKernelGrid &grid);

// Writes the canonical two-channel kernel table: gamma rays and the
// flavour-summed neutrinos, nu_e + anti_nu_e + nu_mu + anti_nu_mu. The four
// neutrino channels have different fit parameters and different kinematic
// limits, so they can only be combined once the kernel has been evaluated;
// there is no such thing as a summed parameter row.
void write_photopion_kernel_table(
    const std::filesystem::path &output,
    const PhotoPionSecondaryProductionModel &model,
    const PhotoPionKernelGrid &grid, const std::string &source_description);

} // namespace gnuprop::physics
