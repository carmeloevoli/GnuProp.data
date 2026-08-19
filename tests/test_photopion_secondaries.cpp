#include "test_support.hpp"

#include "gnuprop/physics/cmb_photon_field.hpp"
#include "gnuprop/physics/kelner_aharonian_2008_photopion.hpp"
#include "gnuprop/physics/photopion_secondary_production.hpp"
#include "gnuprop/physics/photopion_secondary_production_table.hpp"
#include "gnuprop/physics/photopion_secondary_production_table_reader.hpp"
#include "gnuprop/physics/tabulated_photon_field.hpp"
#include "gnuprop/physics/tabulated_photopion_secondary_model.hpp"

#include <cmath>
#include <filesystem>
#include <functional>
#include <stdexcept>
#include <vector>

using namespace gnuprop::physics;

namespace {

std::filesystem::path kelner_parameter_path() {
  return std::filesystem::path(GNUPROP_TEST_DATA_DIR) / "original" /
         "xsecs_kelner_2018";
}

std::filesystem::path data_path(const char *filename) {
  return std::filesystem::path(GNUPROP_TEST_DATA_DIR) / filename;
}

} // namespace

void test_photopion_secondaries() {
  const KelnerAharonian2008PhotoPionModel model(kelner_parameter_path());
  check(model.id() == "Kelner-Aharonian-2008-erratum-2010",
        "Kelner-Aharonian model id changed");
  check(model.rho_nodes(PhotoPionSecondary::gamma).size() == 22,
        "Kelner-Aharonian gamma parameter count is incorrect");
  check(model.rho_nodes(PhotoPionSecondary::electron).size() == 10,
        "Kelner-Aharonian electron parameter count is incorrect");
  check_relative(model.fit_parameters(PhotoPionSecondary::gamma, 1.1)
                     .normalization_cm3_per_s,
                 2.86e-19, 5.0e-15,
                 "gamma fit is not defined at its lower endpoint");
  check_relative(model.fit_parameters(PhotoPionSecondary::gamma, 100.0)
                     .normalization_cm3_per_s,
                 2.73e-15, 5.0e-15,
                 "gamma fit is not defined at its upper endpoint");
  check_relative(model.fit_parameters(PhotoPionSecondary::electron, 10.0)
                     .normalization_cm3_per_s,
                 4.78e-16, 5.0e-15,
                 "the 2010 erratum correction to electron B(rho=10) is absent");
  check(model.fit_parameters(PhotoPionSecondary::gamma, 1.0)
                .normalization_cm3_per_s == 0.0,
        "Kelner-Aharonian fit extrapolated below its tabulated domain");
  check(model.fit_parameters(PhotoPionSecondary::gamma, 101.0)
                .normalization_cm3_per_s == 0.0,
        "Kelner-Aharonian fit extrapolated above its tabulated domain");
  check_throws<std::invalid_argument>(
      [&model] {
        static_cast<void>(
            model.fit_parameters(PhotoPionSecondary::all_neutrinos, 3.0));
      },
      "aggregate neutrinos unexpectedly exposed a primitive fit table");

  const auto eta = 5.0 * model.eta_threshold();
  const auto fraction = 1.0e-2;
  check(model.production_kernel_cm3_per_s(PhotoPionSecondary::gamma, eta,
                                          fraction) > 0.0,
        "Kelner-Aharonian gamma kernel is not positive in its support");
  double neutrino_sum = 0.0;
  for (const auto secondary : {PhotoPionSecondary::electron_neutrino,
                               PhotoPionSecondary::electron_antineutrino,
                               PhotoPionSecondary::muon_neutrino,
                               PhotoPionSecondary::muon_antineutrino}) {
    neutrino_sum += model.production_kernel_cm3_per_s(secondary, eta, fraction);
  }
  check_relative(model.production_kernel_cm3_per_s(
                     PhotoPionSecondary::all_neutrinos, eta, fraction),
                 neutrino_sum, 2.0e-15,
                 "flavour-summed neutrino kernel is inconsistent");
  check(model.production_kernel_cm3_per_s(PhotoPionSecondary::gamma,
                                          0.99 * model.eta_threshold(),
                                          fraction) == 0.0,
        "Kelner-Aharonian kernel is nonzero below threshold");
  check(model.production_kernel_cm3_per_s(PhotoPionSecondary::gamma, eta,
                                          1.0) == 0.0,
        "Kelner-Aharonian kernel is nonzero above its kinematic endpoint");
  check_throws<std::invalid_argument>(
      [&model] {
        static_cast<void>(model.production_kernel_cm3_per_s(
            PhotoPionSecondary::gamma, 1.0, 1.1));
      },
      "Kelner-Aharonian kernel accepted x>1");

  const CmbPhotonField cmb;
  const PhotoPionSecondaryProductionRates rates(model, {0.25});
  const PhotoPionSecondaryProductionRates refined_rates(model, {0.1});
  const auto gamma_rate = rates.production_rate(PhotoPionSecondary::gamma,
                                                1.0e-5, 1.0e20, 0.0, cmb);
  const auto neutrino_rate = rates.production_rate(
      PhotoPionSecondary::all_neutrinos, 1.0e-5, 1.0e20, 0.0, cmb);
  check(gamma_rate > 0.0 && neutrino_rate > gamma_rate,
        "CMB photopion secondary rates are not physical");
  // Independent regression from the former PhotoPionCached CMB output at
  // z=0, x=1e-5, and E_p=1e20 eV. Its Gyr^-1 values are converted to s^-1;
  // the tolerance covers the old adaptive integration and endpoint handling.
  check_relative(gamma_rate, 1.5401345476208584e-15, 5.0e-2,
                 "CMB gamma rate is incompatible with PhotoPionCached");
  check_relative(neutrino_rate, 1.0924518974826983e-14, 5.0e-2,
                 "CMB neutrino rate is incompatible with PhotoPionCached");
  check_relative(gamma_rate,
                 refined_rates.production_rate(PhotoPionSecondary::gamma,
                                               1.0e-5, 1.0e20, 0.0, cmb),
                 2.0e-7, "gamma production integration did not converge");
  check_relative(
      neutrino_rate,
      refined_rates.production_rate(PhotoPionSecondary::all_neutrinos, 1.0e-5,
                                    1.0e20, 0.0, cmb),
      2.0e-7, "neutrino production integration did not converge");

  const auto prepared = rates.prepare({1.0e-5, 1.0e-3});
  const auto prepared_at_zero = prepared.production_rates(1.0e20, 0.0, cmb);
  check_relative(prepared_at_zero.gamma_s_inverse[0], gamma_rate, 2.0e-15,
                 "prepared gamma grid differs from direct integration");
  check_relative(prepared_at_zero.all_neutrino_s_inverse[0], neutrino_rate,
                 2.0e-15,
                 "prepared neutrino grid differs from direct integration");
  const auto prepared_at_one = prepared.production_rates(5.0e19, 1.0, cmb);
  check_relative(prepared_at_one.gamma_s_inverse[0], 8.0 * gamma_rate, 2.0e-12,
                 "CMB gamma production redshift scaling is wrong");
  check_relative(prepared_at_one.all_neutrino_s_inverse[0], 8.0 * neutrino_rate,
                 2.0e-12, "CMB neutrino production redshift scaling is wrong");

  const TabulatedPhotonField saldana("EBL-Saldana-Lopez-2021-fiducial",
                                     data_path("ebl_Saldana2021_fiducial.txt"));
  const TabulatedPhotonField dominguez(
      "EBL-Dominguez-2011-fiducial",
      data_path("ebl_Dominguez2011_fiducial.txt"));
  check(rates.production_rate(PhotoPionSecondary::gamma, 1.0e-3, 1.0e19, 0.0,
                              saldana) > 0.0,
        "Saldana-Lopez gamma photopion production rate is not positive");
  check(rates.production_rate(PhotoPionSecondary::all_neutrinos, 1.0e-3, 1.0e19,
                              0.0, dominguez) > 0.0,
        "Dominguez neutrino photopion production rate is not positive");

  const auto table = make_photopion_secondary_production_table(
      {0.0, 1.0}, {1.0e-5, 1.0e-3}, {1.0e19, 1.0e20}, rates,
      {{"cmb", std::cref(cmb)},
       {"saldana2021", std::cref(saldana)},
       {"dominguez2011", std::cref(dominguez)}});
  check(table.shape() == std::vector<std::size_t>({2, 2, 2}),
        "photopion secondary-production table shape is incorrect");
  check(table.fields().size() == 6,
        "photopion secondary-production field count is incorrect");
  check(table.metadata().at("rate_convention") ==
            "local proper-time rate; no comoving-density factor removed",
        "photopion production rate convention is not explicit");
  check(
      table.metadata().at("axis_order").find("proton energy varies fastest") !=
          std::string::npos,
      "PhotoPionCached-compatible axis order is not explicit");
  for (const auto &field : table.fields()) {
    for (const auto value : field.values()) {
      check(std::isfinite(value) && value >= 0.0,
            "photopion secondary-production table contains an invalid rate");
    }
  }

  const PhotoPionSecondaryProductionTable consumer(table);
  check_relative(consumer.production_rate(PhotoPionSecondary::gamma, "cmb",
                                          1.0e20, 1.0e-5, 0.0),
                 table.fields()[0].values()[1], 1.0e-14,
                 "photopion production consumer changed a table node");
  const auto interpolated = consumer.production_rate(
      PhotoPionSecondary::all_neutrinos, "dominguez2011",
      std::sqrt(1.0e19 * 1.0e20), 1.0e-4, 0.5);
  check(std::isfinite(interpolated) && interpolated > 0.0,
        "photopion production consumer returned an invalid interpolation");
  check_throws<std::invalid_argument>(
      [&consumer] {
        static_cast<void>(consumer.production_rate(PhotoPionSecondary::electron,
                                                   "cmb", 1.0e20, 1.0e-4, 0.5));
      },
      "v1 production consumer accepted an unavailable secondary");
  check_throws<std::invalid_argument>(
      [&consumer] {
        static_cast<void>(consumer.production_rate(
            PhotoPionSecondary::gamma, "all-ebl", 1.0e20, 1.0e-4, 0.5));
      },
      "production consumer accepted an unknown photon-field component");
}

void test_tabulated_photopion_kernel() {
  const KelnerAharonian2008PhotoPionModel analytic(kelner_parameter_path());
  const TabulatedPhotoPionSecondaryModel tabulated(
      data_path("kernels_photopion_kelner2008.txt"));
  check(tabulated.id() ==
            "tabulated-photopion-kernel-v1(Kelner-Aharonian-2008-erratum-2010)",
        "the tabulated kernel lost its source-model attribution");

  const auto &eta_nodes = tabulated.eta_nodes();
  const auto &fraction_nodes = tabulated.energy_fraction_nodes();
  check(eta_nodes.size() > 2 && fraction_nodes.size() > 2,
        "the tabulated kernel grid is too small");
  check(tabulated.integration_breakpoints_eta().size() == eta_nodes.size(),
        "the tabulated kernel must expose every node as a breakpoint");

  // On its own nodes the table is the analytic model, to the precision the
  // file was written with.
  for (const auto secondary :
       {PhotoPionSecondary::gamma, PhotoPionSecondary::all_neutrinos}) {
    for (std::size_t row = 1; row < eta_nodes.size(); row += 37) {
      for (std::size_t column = 0; column < fraction_nodes.size();
           column += 29) {
        const auto expected = analytic.production_kernel_cm3_per_s(
            secondary, eta_nodes[row], fraction_nodes[column]);
        const auto actual = tabulated.production_kernel_cm3_per_s(
            secondary, eta_nodes[row], fraction_nodes[column]);
        if (expected > 0.0) {
          check_relative(actual, expected, 1.0e-8,
                         "the tabulated kernel disagrees with the model on a node");
        } else {
          check(actual == 0.0,
                "the tabulated kernel is non-zero where the model vanishes");
        }
      }
    }
  }

  // Below the tabulated range the kernel is on the Kelner-Aharonian plateau,
  // so it must clamp rather than fall to zero.
  const auto eta = eta_nodes[eta_nodes.size() / 2];
  const auto plateau = tabulated.production_kernel_cm3_per_s(
      PhotoPionSecondary::gamma, eta, fraction_nodes.front());
  check(plateau > 0.0, "the tabulated kernel plateau is not positive");
  check(tabulated.production_kernel_cm3_per_s(PhotoPionSecondary::gamma, eta,
                                              1.0e-8) == plateau,
        "the tabulated kernel must clamp below its energy-fraction domain");
  check_relative(
      analytic.production_kernel_cm3_per_s(PhotoPionSecondary::gamma, eta,
                                           1.0e-8),
      plateau, 1.0e-8,
      "the clamped plateau does not match the analytic kernel");

  check(tabulated.production_kernel_cm3_per_s(
            PhotoPionSecondary::gamma, 0.5 * eta_nodes.front(), 0.01) == 0.0,
        "the tabulated kernel must vanish below its eta domain");
  check(tabulated.production_kernel_cm3_per_s(
            PhotoPionSecondary::gamma, 2.0 * eta_nodes.back(), 0.01) == 0.0,
        "the tabulated kernel must vanish above its eta domain");
  check_throws<std::invalid_argument>(
      [&tabulated, eta] {
        static_cast<void>(tabulated.production_kernel_cm3_per_s(
            PhotoPionSecondary::muon_neutrino, eta, 0.01));
      },
      "the tabulated kernel accepted a primitive channel it cannot store");
}
