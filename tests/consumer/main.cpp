// Reads generated tables through the installed public headers only. If this
// compiles, links, and runs, an external C++17 code can consume GnuProp.data.
#include "gnuprop/physics/gamma_gamma_optical_depth_table_reader.hpp"
#include "gnuprop/physics/photopion_loss_table.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>

int main(int argc, char **argv) {
  if (argc != 3) {
    std::cerr << "usage: gnuprop_consumer PHOTOPION_TABLE OPTICAL_DEPTH_TABLE\n";
    return 2;
  }
  try {
    using namespace gnuprop::physics;

    const auto losses = PhotoPionLossTable::read(argv[1]);
    const auto energy = losses.nucleon_energy_range_eV().second;
    const auto beta =
        losses.fractional_loss_rate(Nucleon::proton, "total", energy, 0.0);
    if (!std::isfinite(beta) || beta <= 0.0) {
      throw std::runtime_error("photopion loss rate is not usable");
    }

    const auto depth = GammaGammaOpticalDepthTable::read(argv[2]);
    const auto redshift = depth.source_redshift_range().second;
    const auto tau =
        depth.optical_depth("cmb", depth.observed_gamma_energy_range_eV().second,
                            redshift) +
        depth.optical_depth("dominguez2011",
                            depth.observed_gamma_energy_range_eV().second, redshift);
    if (!std::isfinite(tau) || tau < 0.0) {
      throw std::runtime_error("optical depth is not usable");
    }

    std::cout << "consumer read beta=" << beta << " s^-1 and tau=" << tau
              << '\n';
    return 0;
  } catch (const std::exception &error) {
    std::cerr << "gnuprop_consumer: " << error.what() << '\n';
    return 1;
  }
}
