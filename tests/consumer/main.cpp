// Reads the scalar files actually distributed to propagation codes through the
// installed public header only. If this compiles, links, and runs, a release's
// public artifacts and its public reader agree.
#include "gnuprop/data/scalar_transport_table.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>

int main(int argc, char **argv) {
  if (argc != 7) {
    std::cerr << "usage: gnuprop_consumer PHOTOPION_LOSS PAIR_LOSS "
                 "SECONDARY GAMMA_PAIR_PRODUCTION OPTICAL_DEPTH "
                 "ABSORPTION_RATE\n";
    return 2;
  }
  try {
    using gnuprop::data::ScalarTransportTable;

    const auto losses = ScalarTransportTable::read(argv[1]);
    losses.require_identity("photopion_fractional_energy_loss_rate", "proton",
                            "CMB_Dominguez2011");
    const auto beta = losses.value(losses.axis_range(0).second, 0.0);
    if (!std::isfinite(beta) || beta <= 0.0) {
      throw std::runtime_error("photopion loss rate is not usable");
    }

    const auto pair = ScalarTransportTable::read(argv[2]);
    pair.require_identity("bethe_heitler_fractional_energy_loss_rate", "proton",
                          "CMB_Dominguez2011");
    const auto pair_beta = pair.value(pair.axis_range(0).second, 0.0);
    if (!std::isfinite(pair_beta) || pair_beta <= 0.0) {
      throw std::runtime_error("pair-production loss rate is not usable");
    }

    const auto secondary = ScalarTransportTable::read(argv[3]);
    secondary.require_identity("photopion_secondary_production_rate", "proton",
                               "CMB_Dominguez2011", "gamma");
    const auto fraction_range = secondary.axis_range(1);
    const auto fraction =
        std::sqrt(fraction_range.first * fraction_range.second);
    const auto production =
        secondary.value(secondary.axis_range(0).first,
                        fraction,
                        secondary.axis_range(2).second);
    if (!std::isfinite(production) || production <= 0.0) {
      throw std::runtime_error("photopion production rate is not usable");
    }

    const auto gamma_pairs = ScalarTransportTable::read(argv[4]);
    gamma_pairs.require_identity("gamma_gamma_pair_production_rate", "gamma",
                                 "CMB_Dominguez2011_Nitu2021",
                                 "electron_positron");
    const auto pair_fraction = std::sqrt(
        gamma_pairs.axis_range(1).first * gamma_pairs.axis_range(1).second);
    const auto gamma_pair_rate = gamma_pairs.value(
        gamma_pairs.axis_range(0).first, pair_fraction,
        gamma_pairs.axis_range(2).second);
    if (!std::isfinite(gamma_pair_rate) || gamma_pair_rate <= 0.0) {
      throw std::runtime_error("gamma-gamma pair-production rate is not usable");
    }

    const auto depth = ScalarTransportTable::read(argv[5]);
    depth.require_identity("gamma_gamma_optical_depth", "gamma",
                           "CMB_Dominguez2011_Nitu2021");
    const auto tau =
        depth.value(depth.axis_range(0).second, depth.axis_range(1).second);
    if (!std::isfinite(tau) || tau < 0.0) {
      throw std::runtime_error("optical depth is not usable");
    }

    const auto absorption = ScalarTransportTable::read(argv[6]);
    absorption.require_identity("gamma_gamma_absorption_rate", "gamma",
                                "CMB_Dominguez2011_Nitu2021");
    const auto gamma_rate = absorption.value(
        absorption.axis_range(0).second, absorption.axis_range(1).second);
    if (!std::isfinite(gamma_rate) || gamma_rate <= 0.0) {
      throw std::runtime_error("gamma absorption rate is not usable");
    }

    std::cout << "consumer read beta=" << beta << " s^-1, pair_beta="
              << pair_beta << " s^-1, production=" << production
              << " s^-1, gamma_pair_rate=" << gamma_pair_rate
              << " s^-1, tau=" << tau << ", and gamma_rate=" << gamma_rate
              << " s^-1\n";
    return 0;
  } catch (const std::exception &error) {
    std::cerr << "gnuprop_consumer: " << error.what() << '\n';
    return 1;
  }
}
