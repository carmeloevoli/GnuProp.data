#include "test_support.hpp"

#include "gnuprop/physics/chodorowski_1992_pair_production.hpp"
#include "gnuprop/physics/cmb_photon_field.hpp"
#include "gnuprop/physics/constants.hpp"
#include "gnuprop/physics/proton_pair_production_loss_table.hpp"
#include "gnuprop/physics/proton_pair_production_losses.hpp"
#include "gnuprop/physics/proton_pair_production_table.hpp"
#include "gnuprop/physics/tabulated_photon_field.hpp"

#include <cmath>
#include <filesystem>
#include <functional>
#include <stdexcept>
#include <vector>

using namespace gnuprop::physics;

namespace {

std::filesystem::path pair_data_path(const char *filename) {
  return std::filesystem::path(GNUPROP_TEST_DATA_DIR) / filename;
}

} // namespace

void test_pair_production() {
  const Chodorowski1992PairProductionKernel kernel;
  check(kernel.dimensionless_loss_kernel(1.999) == 0.0,
        "pair-production kernel is nonzero below threshold");
  check(kernel.dimensionless_loss_kernel(2.0) == 0.0,
        "pair-production kernel is nonzero at threshold");
  check_relative(kernel.dimensionless_loss_kernel(3.0), 0.13413000577888515,
                 2.0e-15, "Chodorowski low-energy fit changed");
  check_relative(kernel.dimensionless_loss_kernel(10.0), 61.83338062644988,
                 2.0e-15, "Chodorowski intermediate-energy fit changed");
  check_relative(kernel.dimensionless_loss_kernel(25.0), 670.4642664780048,
                 2.0e-15, "Chodorowski fit-boundary value changed");
  check_relative(kernel.dimensionless_loss_kernel(1000.0), 456784.38234187744,
                 2.0e-15, "Chodorowski high-energy fit changed");
  check_throws<std::invalid_argument>(
      [&kernel] { static_cast<void>(kernel.dimensionless_loss_kernel(-1.0)); },
      "pair-production kernel accepted a negative kappa");
  check_throws<std::invalid_argument>(
      [&kernel] {
        static_cast<void>(ProtonPairProductionContinuousLosses(kernel, {0.0}));
      },
      "pair-production integrator accepted a zero integration step");

  const CmbPhotonField cmb;
  const ProtonPairProductionContinuousLosses losses(kernel, {0.25});
  const ProtonPairProductionContinuousLosses refined_losses(kernel, {0.1});
  check_throws<std::invalid_argument>(
      [&losses, &cmb] {
        static_cast<void>(losses.fractional_loss_rate(0.99, 0.0, cmb));
      },
      "pair-production integrator accepted a sub-unity Lorentz factor");
  check_throws<std::invalid_argument>(
      [&losses, &cmb] {
        static_cast<void>(losses.fractional_loss_rate(1.0e10, -0.1, cmb));
      },
      "pair-production integrator accepted a negative redshift");
  const auto gamma = 1.0e10;
  const auto cmb_rate_zero = losses.fractional_loss_rate(2.0 * gamma, 0.0, cmb);
  const auto cmb_rate_one = losses.fractional_loss_rate(gamma, 1.0, cmb);
  check(cmb_rate_zero > 0.0, "CMB proton pair-production rate is not positive");
  check_relative(cmb_rate_one, 8.0 * cmb_rate_zero, 2.0e-12,
                 "CMB pair-production redshift scaling is incorrect");
  check_relative(losses.fractional_loss_rate(gamma, 0.0, cmb),
                 refined_losses.fractional_loss_rate(gamma, 0.0, cmb), 5.0e-11,
                 "pair-production target-photon integration did not converge");
  const auto gamma_at_1e19_eV = 1.0e19 / constants::proton_mass_eV;
  check_relative(losses.fractional_loss_rate(gamma_at_1e19_eV, 0.0, cmb),
                 7.1413179423879685e-18, 2.0e-10,
                 "CMB proton pair-production loss-rate regression changed");

  const TabulatedPhotonField saldana(
      "EBL-Saldana-Lopez-2021-fiducial",
      pair_data_path("ebl_Saldana2021_fiducial.txt"));
  const TabulatedPhotonField dominguez(
      "EBL-Dominguez-2011-fiducial",
      pair_data_path("ebl_Dominguez2011_fiducial.txt"));
  check(losses.fractional_loss_rate(1.0e9, 0.0, saldana) > 0.0,
        "Saldana-Lopez pair-production rate is not positive");
  check(losses.fractional_loss_rate(1.0e9, 0.0, dominguez) > 0.0,
        "Dominguez pair-production rate is not positive");

  const auto table = make_proton_pair_production_table(
      {1.0e18, 1.0e20}, {0.0, 1.0}, losses,
      {{"cmb", std::cref(cmb)},
       {"saldana2021", std::cref(saldana)},
       {"dominguez2011", std::cref(dominguez)}});
  check(table.shape() == std::vector<std::size_t>({2, 2}),
        "proton pair-production table shape is incorrect");
  check(table.fields().size() == 3,
        "proton pair-production component count is incorrect");
  check(table.metadata().at("proton_energy_convention") ==
            "local total proton energy",
        "proton pair-production energy convention is not explicit");
  for (const auto &field : table.fields()) {
    for (const auto value : field.values()) {
      check(std::isfinite(value) && value >= 0.0,
            "proton pair-production table contains an invalid rate");
    }
  }

  const ProtonPairProductionLossTable consumer(table);
  check_relative(consumer.fractional_loss_rate("dominguez2011", 1.0e20, 1.0),
                 table.fields()[2].values()[3], 1.0e-14,
                 "pair-production consumer changed a table node");
  const auto interpolated =
      consumer.fractional_loss_rate("cmb", std::sqrt(1.0e18 * 1.0e20), 0.5);
  check(std::isfinite(interpolated) && interpolated > 0.0,
        "pair-production consumer returned an invalid interpolated rate");
  check_throws<std::invalid_argument>(
      [&consumer] {
        static_cast<void>(
            consumer.fractional_loss_rate("all-ebl", 1.0e19, 0.5));
      },
      "pair-production consumer accepted an unknown component");
}
