#include "test_support.hpp"

#include "gnuprop/physics/cmb_photon_field.hpp"
#include "gnuprop/physics/inverse_compton_absorption.hpp"
#include "gnuprop/physics/inverse_compton_secondary_production.hpp"
#include "gnuprop/physics/inverse_compton_secondary_production_table.hpp"
#include "gnuprop/physics/jones_1968_inverse_compton.hpp"
#include "gnuprop/physics/klein_nishina.hpp"
#include "gnuprop/physics/nitu_2021_radio_photon_field.hpp"
#include "gnuprop/physics/tabulated_photon_field.hpp"

#include "../src/quadrature.hpp"

#include <array>
#include <cmath>
#include <functional>
#include <string>
#include <utility>
#include <vector>

using namespace gnuprop::physics;

namespace {

struct IntegratedKernel {
  double gamma_number = 0.0;
  double lepton_number = 0.0;
  double gamma_energy_fraction = 0.0;
  double lepton_energy_fraction = 0.0;
};

IntegratedKernel integrate_kernel(const PreparedInverseComptonTarget& prepared,
                                  double parent_energy_eV) {
  std::vector<double> odds;
  std::vector<double> weights;
  constexpr double lower = -50.0;
  constexpr double upper = 50.0;
  constexpr double maximum_step = 0.25;
  const auto intervals =
      static_cast<std::size_t>(std::ceil((upper - lower) / maximum_step));
  const auto width = (upper - lower) / static_cast<double>(intervals);
  for (std::size_t interval = 0; interval < intervals; ++interval) {
    const auto a = lower + width * static_cast<double>(interval);
    gnuprop::detail::for_each_gauss_legendre_8_point(
        [&](double log_odds, double weight) {
          odds.push_back(std::exp(log_odds));
          weights.push_back(weight);
        },
        a, a + width);
  }
  const auto rates = prepared.production_rates(odds, parent_energy_eV);
  IntegratedKernel result;
  for (std::size_t point = 0; point < odds.size(); ++point) {
    const auto y = odds[point] / (1.0 + odds[point]);
    const auto retained = 1.0 / (1.0 + odds[point]);
    const auto dy = weights[point] * y * retained;
    result.gamma_number += dy * rates.gamma_s_inverse[point];
    result.lepton_number += dy * rates.lepton_s_inverse[point];
    result.gamma_energy_fraction += dy * y * rates.gamma_s_inverse[point];
    result.lepton_energy_fraction +=
        dy * retained * rates.lepton_s_inverse[point];
  }
  return result;
}

void test_jones_kernel_matches_gnuprop_reference() {
  const Jones1968InverseComptonKernel model;
  check_relative(
      model.differential_cross_section_cm2_per_eV(1.0e15, 1.0e-3, 1.0e12),
      1.3012622772282552e-40, 3.0e-14,
      "Jones kernel disagrees with GnuProp at moderate recoil");
  check_relative(
      model.differential_cross_section_cm2_per_eV(1.0e20, 1.0e-6, 3.0e19),
      1.3809463513384133e-47, 3.0e-14,
      "Jones kernel disagrees with GnuProp in the KN regime");
  check(model.differential_cross_section_cm2_per_eV(1.0e15, 1.0e-3, 1.0e15) ==
            0.0,
        "Jones kernel did not vanish outside its endpoint");
}

void test_target_integral_converges() {
  const Jones1968InverseComptonKernel model;
  const InverseComptonSecondaryProduction standard(model);
  const InverseComptonSecondaryProduction precise(model, {0.1, 1.0e-13});
  const TabulatedPhotonField dominguez("EBL-Dominguez-2011-fiducial",
                                       std::string(GNUPROP_TEST_DATA_DIR) +
                                           "/ebl_Dominguez2011_fiducial.txt");
  constexpr std::array<double, 7> odds = {1.0e-12, 1.0e-6, 1.0e-2, 1.0,
                                          1.0e2,   1.0e6,  1.0e12};
  const std::vector<double> grid(odds.begin(), odds.end());
  for (const auto energy : {1.0e9, 1.0e15, 1.0e23}) {
    const auto result = standard.production_rates(grid, energy, 1.0, dominguez);
    const auto reference =
        precise.production_rates(grid, energy, 1.0, dominguez);
    for (std::size_t point = 0; point < grid.size(); ++point) {
      if (reference.gamma_s_inverse[point] > 0.0) {
        check_relative(
            result.gamma_s_inverse[point], reference.gamma_s_inverse[point],
            2.0e-8, "inverse-Compton gamma target integral did not converge");
      }
      if (reference.lepton_s_inverse[point] > 0.0) {
        check_relative(
            result.lepton_s_inverse[point], reference.lepton_s_inverse[point],
            2.0e-8, "inverse-Compton lepton target integral did not converge");
      }
    }
  }
}

void test_number_and_energy_closure() {
  const CmbPhotonField cmb;
  const Jones1968InverseComptonKernel model;
  const InverseComptonSecondaryProduction production(model);
  const KleinNishinaCrossSection total_cross_section;
  const InverseComptonAbsorptionRates absorption(total_cross_section);
  for (const auto energy : {1.0e9, 1.0e15, 1.0e23}) {
    const auto integrated =
        integrate_kernel(production.prepare_target(0.0, cmb), energy);
    const auto total = absorption.absorption_rate_s_inverse(energy, 0.0, cmb);
    check_relative(integrated.gamma_number, integrated.lepton_number, 2.0e-7,
                   "inverse-Compton photon and lepton number rates differ");
    check_relative(integrated.gamma_number, total, 2.0e-4,
                   "differential inverse-Compton kernel does not reproduce "
                   "the absorption rate");
    check_relative(
        integrated.gamma_energy_fraction + integrated.lepton_energy_fraction,
        total, 2.0e-4, "inverse-Compton outgoing energy does not close");
  }
}

void test_radio_scaling() {
  const Nitu2021RadioPhotonField radio;
  const Jones1968InverseComptonKernel model;
  const InverseComptonSecondaryProduction production(model);
  const std::vector<double> odds = {1.0e-4, 1.0, 1.0e4};
  const auto local = production.production_rates(odds, 1.0e15, 0.0, radio);
  const auto redshifted = production.production_rates(odds, 1.0e15, 2.0, radio);
  for (std::size_t point = 0; point < odds.size(); ++point) {
    if (local.gamma_s_inverse[point] > 0.0) {
      check_relative(redshifted.gamma_s_inverse[point],
                     27.0 * local.gamma_s_inverse[point], 3.0e-14,
                     "Nitu gamma source did not scale as (1+z)^3");
    }
    if (local.lepton_s_inverse[point] > 0.0) {
      check_relative(redshifted.lepton_s_inverse[point],
                     27.0 * local.lepton_s_inverse[point], 3.0e-14,
                     "Nitu lepton source did not scale as (1+z)^3");
    }
  }
}

void test_master_table_contract() {
  const CmbPhotonField cmb;
  const TabulatedPhotonField saldana("EBL-Saldana-Lopez-2021-fiducial",
                                     std::string(GNUPROP_TEST_DATA_DIR) +
                                         "/ebl_Saldana2021_fiducial.txt");
  const TabulatedPhotonField dominguez("EBL-Dominguez-2011-fiducial",
                                       std::string(GNUPROP_TEST_DATA_DIR) +
                                           "/ebl_Dominguez2011_fiducial.txt");
  const Nitu2021RadioPhotonField radio;
  const Jones1968InverseComptonKernel model;
  const InverseComptonSecondaryProduction production(model);
  const auto table = make_inverse_compton_secondary_production_table(
      {0.0, 0.1}, {1.0e-6, 1.0, 1.0e6}, {1.0e9, 1.0e12}, production,
      {{"cmb", std::cref(cmb)},
       {"saldana2021", std::cref(saldana)},
       {"dominguez2011", std::cref(dominguez)},
       {"nitu2021", std::cref(radio)}});
  check(table.metadata().at("schema") ==
                "inverse-compton-secondary-production-rate-v1" &&
            table.axes().size() == 3 && table.fields().size() == 8 &&
            table.fields()[0].name() == "gamma_rate_cmb" &&
            table.fields()[1].name() == "lepton_rate_cmb" &&
            table.fields()[7].name() == "lepton_rate_nitu2021",
        "inverse-Compton secondary master contract is incomplete");
  for (const auto& field : table.fields()) {
    for (const auto value : field.values()) {
      check(std::isfinite(value) && value >= 0.0,
            "inverse-Compton secondary master contains an invalid rate");
    }
  }
}

} // namespace

void test_inverse_compton_secondaries() {
  test_jones_kernel_matches_gnuprop_reference();
  test_target_integral_converges();
  test_number_and_energy_closure();
  test_radio_scaling();
  test_master_table_contract();
}
