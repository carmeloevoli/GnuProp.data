#include "test_support.hpp"

#include "gnuprop/physics/cmb_photon_field.hpp"
#include "gnuprop/physics/constants.hpp"
#include "gnuprop/physics/inverse_compton_absorption.hpp"
#include "gnuprop/physics/inverse_compton_absorption_table.hpp"
#include "gnuprop/physics/klein_nishina.hpp"
#include "gnuprop/physics/nitu_2021_radio_photon_field.hpp"
#include "gnuprop/physics/tabulated_photon_field.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

using namespace gnuprop::physics;

namespace {

class ConstantCrossSection final : public InverseComptonCrossSection {
public:
  std::string_view id() const noexcept override { return "constant-test"; }
  double cross_section_cm2(double rest_frame_photon_energy_eV) const override {
    if (!std::isfinite(rest_frame_photon_energy_eV) ||
        rest_frame_photon_energy_eV < 0.0) {
      throw std::invalid_argument("invalid test photon energy");
    }
    return constants::thomson_cross_section_cm2;
  }
};

class TopHatPhotonField final : public PhotonField {
public:
  TopHatPhotonField(double minimum_energy_eV, double maximum_energy_eV,
                    double integrated_density_cm3)
      : minimum_energy_eV_(minimum_energy_eV),
        maximum_energy_eV_(maximum_energy_eV),
        spectral_density_(integrated_density_cm3 /
                          (maximum_energy_eV - minimum_energy_eV)) {}

  std::string_view id() const noexcept override { return "top-hat-test"; }
  double spectral_number_density(double photon_energy_eV,
                                 double redshift) const override {
    if (redshift != 0.0) {
      throw std::out_of_range("test photon field only supports z=0");
    }
    return photon_energy_eV >= minimum_energy_eV_ &&
                   photon_energy_eV <= maximum_energy_eV_
               ? spectral_density_
               : 0.0;
  }
  double integrated_number_density_over_energy_squared(
      double minimum_photon_energy_eV, double redshift) const override {
    if (redshift != 0.0 || minimum_photon_energy_eV <= 0.0) {
      throw std::invalid_argument("invalid test integral query");
    }
    const auto lower = std::max(minimum_photon_energy_eV, minimum_energy_eV_);
    return lower >= maximum_energy_eV_
               ? 0.0
               : spectral_density_ * (1.0 / lower - 1.0 / maximum_energy_eV_);
  }
  std::pair<double, double>
  interaction_energy_range_eV(double redshift) const override {
    if (redshift != 0.0) {
      throw std::out_of_range("test photon field only supports z=0");
    }
    return {minimum_energy_eV_, maximum_energy_eV_};
  }
  std::pair<double, double> redshift_range() const noexcept override {
    return {0.0, 0.0};
  }

private:
  double minimum_energy_eV_;
  double maximum_energy_eV_;
  double spectral_density_;
};

void test_klein_nishina_cross_section() {
  const KleinNishinaCrossSection cross_section;
  const auto sigma_t = constants::thomson_cross_section_cm2;
  check(cross_section.cross_section_cm2(0.0) == sigma_t,
        "Klein-Nishina cross section misses the exact Thomson limit");
  check_relative(
      cross_section.cross_section_cm2(0.5 * constants::electron_mass_eV),
      0.5627857603804515 * sigma_t, 3.0e-15,
      "Klein-Nishina cross section disagrees with the GnuProp kernel");
  check_relative(
      cross_section.cross_section_cm2(4.5 * constants::electron_mass_eV),
      0.2029739181489503 * sigma_t, 3.0e-15,
      "Klein-Nishina high-energy reference value changed");
  check(cross_section.cross_section_cm2(1.0e12) > 0.0 &&
            cross_section.cross_section_cm2(1.0e12) < sigma_t,
        "Klein-Nishina tail is outside its physical range");
  check_throws<std::invalid_argument>(
      [&cross_section] {
        static_cast<void>(cross_section.cross_section_cm2(-1.0));
      },
      "Klein-Nishina cross section accepted a negative photon energy");
}

void test_angular_integral_converges() {
  const KleinNishinaCrossSection cross_section;
  const InverseComptonAbsorptionRates standard(cross_section);
  const InverseComptonAbsorptionRates precise(cross_section,
                                              {0.5, 0.25, 1.0e-12});
  constexpr std::array<double, 4> energies = {1.0e9, 1.0e15, 1.0e20, 1.0e23};
  constexpr std::array<double, 3> target_energies = {1.0e-10, 1.0e-3, 10.0};
  for (const auto energy : energies) {
    for (const auto target : target_energies) {
      const auto reference =
          precise.angle_averaged_cross_section_cm2(energy, target);
      check_relative(
          standard.angle_averaged_cross_section_cm2(energy, target), reference,
          2.0e-8,
          "inverse-Compton collision-angle integration did not converge");
    }
  }
}

void test_cmb_thomson_limit() {
  constexpr double zeta_three = 1.2020569031595942854;
  constexpr double pi = 3.14159265358979323846;
  const CmbPhotonField cmb;
  const KleinNishinaCrossSection cross_section;
  const InverseComptonAbsorptionRates rates(cross_section);
  const auto kT = constants::boltzmann_eV_per_K * cmb.present_temperature_K();
  const auto density =
      2.0 * zeta_three / (pi * pi) * std::pow(kT / constants::hbar_c_eV_cm, 3);
  const auto thomson_rate = constants::speed_of_light_cm_per_s *
                            constants::thomson_cross_section_cm2 * density;
  check_relative(
      rates.absorption_rate_s_inverse(constants::electron_mass_eV, 0.0, cmb),
      thomson_rate, 5.0e-9, "CMB scattering rate misses the Thomson limit");
}

void test_isotropic_flux_normalization() {
  constexpr double photon_density_cm3 = 123.5;
  const ConstantCrossSection cross_section;
  const InverseComptonAbsorptionRates rates(cross_section);
  const TopHatPhotonField photons(1.0e-8, 1.0e-2, photon_density_cm3);
  const auto expected = constants::speed_of_light_cm_per_s *
                        constants::thomson_cross_section_cm2 *
                        photon_density_cm3;
  for (const auto energy : {constants::electron_mass_eV, 1.0e9, 1.0e23}) {
    check_relative(rates.absorption_rate_s_inverse(energy, 0.0, photons),
                   expected, 5.0e-14,
                   "isotropic inverse-Compton rate has the wrong flux "
                   "normalization");
  }
}

void test_target_integral_converges_and_preserves_density_scaling() {
  const KleinNishinaCrossSection cross_section;
  const InverseComptonAbsorptionRates standard(cross_section);
  const InverseComptonAbsorptionRates precise(cross_section,
                                              {0.1, 0.5, 1.0e-13});
  const TabulatedPhotonField dominguez("EBL-Dominguez-2011-fiducial",
                                       std::string(GNUPROP_TEST_DATA_DIR) +
                                           "/ebl_Dominguez2011_fiducial.txt");
  const CmbPhotonField cmb;
  for (const auto energy : {1.0e9, 1.0e15, 1.0e20, 1.0e23}) {
    for (const auto redshift : {0.0, 1.0}) {
      check_relative(standard.absorption_rate_s_inverse(energy, redshift, cmb),
                     precise.absorption_rate_s_inverse(energy, redshift, cmb),
                     2.0e-8,
                     "CMB inverse-Compton target integral did not converge");
      check_relative(
          standard.absorption_rate_s_inverse(energy, redshift, dominguez),
          precise.absorption_rate_s_inverse(energy, redshift, dominguez),
          2.0e-8, "EBL inverse-Compton target integral did not converge");
    }
  }

  const Nitu2021RadioPhotonField radio;
  const auto local_rate =
      standard.absorption_rate_s_inverse(1.0e15, 0.0, radio);
  const auto redshifted_rate =
      standard.absorption_rate_s_inverse(1.0e15, 2.0, radio);
  check_relative(redshifted_rate, 27.0 * local_rate, 2.0e-14,
                 "constant-comoving radio density did not scale as (1+z)^3");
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
  const KleinNishinaCrossSection cross_section;
  const InverseComptonAbsorptionRates rates(cross_section);
  const auto table = make_inverse_compton_absorption_rate_table(
      {1.0e9, 1.0e12}, {0.0, 0.1}, rates,
      {{"cmb", std::cref(cmb)},
       {"saldana2021", std::cref(saldana)},
       {"dominguez2011", std::cref(dominguez)},
       {"nitu2021", std::cref(radio)}});

  check(table.metadata().at("schema") == "inverse-compton-absorption-rate-v1" &&
            table.metadata().at("cross_section") == "Klein-Nishina" &&
            table.metadata().at("particle_convention").find("no factor two") !=
                std::string::npos,
        "inverse-Compton master metadata is incomplete");
  check(table.axes().size() == 2 &&
            table.axes()[0].name() == "local_lepton_energy" &&
            table.fields().size() == 4 &&
            table.fields()[0].name() == "lepton_absorption_rate_cmb" &&
            table.fields()[3].name() == "lepton_absorption_rate_nitu2021",
        "inverse-Compton master layout is incorrect");
  for (const auto &field : table.fields()) {
    for (const auto value : field.values()) {
      check(std::isfinite(value) && value > 0.0,
            "inverse-Compton master contains an invalid rate");
    }
  }

  check_throws<std::invalid_argument>(
      [&] {
        static_cast<void>(make_inverse_compton_absorption_rate_table(
            {1.0e9, 1.0e12}, {0.0, 0.1}, rates,
            {{"cmb", std::cref(cmb)},
             {"dominguez2011", std::cref(dominguez)},
             {"saldana2021", std::cref(saldana)},
             {"nitu2021", std::cref(radio)}}));
      },
      "inverse-Compton table accepted misordered photon fields");
}

} // namespace

void test_inverse_compton_absorption() {
  test_klein_nishina_cross_section();
  test_angular_integral_converges();
  test_cmb_thomson_limit();
  test_isotropic_flux_normalization();
  test_target_integral_converges_and_preserves_density_scaling();
  test_master_table_contract();
}
