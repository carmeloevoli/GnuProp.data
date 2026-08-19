#include "gnuprop/physics/photopion_kernel_conversion.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace gnuprop::physics {
namespace {

std::vector<double> logarithmic_grid(double minimum, double maximum,
                                     std::size_t size) {
  if (!(minimum > 0.0) || !(maximum > minimum) || size < 2) {
    throw std::invalid_argument(
        "a logarithmic grid needs 0 < minimum < maximum and two nodes");
  }
  std::vector<double> result;
  result.reserve(size);
  const auto first = std::log(minimum);
  const auto width = std::log(maximum / minimum);
  for (std::size_t index = 0; index < size; ++index) {
    result.push_back(std::exp(first + width * static_cast<double>(index) /
                                          static_cast<double>(size - 1)));
  }
  result.front() = minimum;
  result.back() = maximum;
  return result;
}

} // namespace

std::vector<double> photopion_kernel_eta_nodes(
    const PhotoPionSecondaryProductionModel &model,
    const PhotoPionKernelGrid &grid) {
  auto breakpoints = model.integration_breakpoints_eta();
  if (breakpoints.size() < 2) {
    throw std::runtime_error(
        "the production model does not expose a usable eta domain");
  }
  std::sort(breakpoints.begin(), breakpoints.end());

  auto nodes =
      logarithmic_grid(breakpoints.front(), breakpoints.back(), grid.eta_nodes);
  nodes.insert(nodes.end(), breakpoints.begin(), breakpoints.end());
  std::sort(nodes.begin(), nodes.end());
  // Two nodes closer than this in log(eta) carry no information and would only
  // make the table longer; the breakpoint is the one that is kept.
  const auto tolerance = 1.0e-9;
  nodes.erase(std::unique(nodes.begin(), nodes.end(),
                          [tolerance](double left, double right) {
                            return std::abs(right / left - 1.0) < tolerance;
                          }),
              nodes.end());
  return nodes;
}

std::vector<double> photopion_kernel_energy_fraction_nodes(
    const PhotoPionKernelGrid &grid) {
  if (!(grid.maximum_energy_fraction <= 1.0)) {
    throw std::invalid_argument("the energy fraction cannot exceed one");
  }
  return logarithmic_grid(grid.minimum_energy_fraction,
                          grid.maximum_energy_fraction,
                          grid.energy_fraction_nodes);
}

void write_photopion_kernel_table(const std::filesystem::path &output,
                                  const PhotoPionSecondaryProductionModel &model,
                                  const PhotoPionKernelGrid &grid,
                                  const std::string &source_description) {
  const auto eta = photopion_kernel_eta_nodes(model, grid);
  const auto fractions = photopion_kernel_energy_fraction_nodes(grid);

  std::ofstream stream(output, std::ios::trunc);
  if (!stream) {
    throw std::runtime_error("cannot open '" + output.string() +
                             "' for writing");
  }

  stream << "# GnuProp.data canonical photopion production kernel v1\n"
         << "# quantity: angle-averaged inclusive production kernel Phi(eta,x)\n"
         << "# model: " << model.id() << '\n'
         << "# source: " << source_description << '\n'
         << "# eta_definition: eta=4*epsilon*E_proton/proton_mass^2\n"
         << "# energy_fraction_definition: x=E_secondary/E_proton, local energies\n"
         << "# neutrino_definition: nu_e+anti_nu_e+nu_mu+anti_nu_mu at production\n"
         << "# combination_note: the four neutrino channels have different fit "
            "parameters and kinematic limits, so they are summed after "
            "evaluation, not as parameters\n"
         << "# eta_grid: logarithmic, containing every model integration "
            "breakpoint so each kink lands on a node\n"
         << "# eta_domain: Phi is zero outside the tabulated eta range\n"
         << "# x_domain: below the tabulated x range Phi is not zero but "
            "constant, the Kelner-Aharonian plateau at x<x_minus; a consumer "
            "must clamp to the first column there, not return zero\n"
         << "# columns: eta, x, Phi_gamma [cm^3 s^-1], Phi_neutrino [cm^3 s^-1]\n";

  // Nine digits is already far beyond the three the fitted
  // parameters carry; it only has to keep the interpolation smooth.
  stream << std::scientific << std::setprecision(9);
  for (const auto eta_value : eta) {
    for (const auto fraction : fractions) {
      const auto gamma = model.production_kernel_cm3_per_s(
          PhotoPionSecondary::gamma, eta_value, fraction);
      const auto neutrino = model.production_kernel_cm3_per_s(
          PhotoPionSecondary::all_neutrinos, eta_value, fraction);
      if (!std::isfinite(gamma) || !std::isfinite(neutrino) || gamma < 0.0 ||
          neutrino < 0.0) {
        throw std::runtime_error(
            "the production model returned an invalid kernel value");
      }
      stream << eta_value << ", " << fraction << ", " << gamma << ", "
             << neutrino << '\n';
    }
  }

  stream.close();
  if (!stream) {
    throw std::runtime_error("failed to finalize '" + output.string() + "'");
  }
}

} // namespace gnuprop::physics
