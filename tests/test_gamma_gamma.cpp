#include "test_support.hpp"

#include "gnuprop/physics/breit_wheeler.hpp"
#include "gnuprop/physics/cmb_photon_field.hpp"
#include "gnuprop/physics/constants.hpp"
#include "gnuprop/physics/cosmology.hpp"
#include "gnuprop/physics/gamma_gamma_optical_depth.hpp"
#include "gnuprop/physics/gamma_gamma_optical_depth_table.hpp"
#include "gnuprop/physics/gamma_gamma_optical_depth_table_reader.hpp"
#include "gnuprop/physics/nitu_2021_radio_photon_field.hpp"
#include "gnuprop/physics/tabulated_photon_field.hpp"

#include <filesystem>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

using namespace gnuprop::physics;

namespace {

std::filesystem::path gamma_data_path(const char *filename) {
  return std::filesystem::path(GNUPROP_TEST_DATA_DIR) / filename;
}

} // namespace

void test_gamma_gamma() {
  const BreitWheelerCrossSection cross_section;
  const auto threshold =
      4.0 * constants::electron_mass_eV * constants::electron_mass_eV;
  check(cross_section.cross_section_cm2(threshold) == 0.0,
        "Breit-Wheeler cross section is nonzero at threshold");
  check(cross_section.cross_section_cm2(0.99 * threshold) == 0.0,
        "Breit-Wheeler cross section is nonzero below threshold");
  check_relative(cross_section.cross_section_cm2(2.0 * threshold),
                 1.7002651631777625e-25, 2.0e-14,
                 "Breit-Wheeler reference value is incorrect");
  check_relative(cross_section.cross_section_cm2(1.0e6 * threshold),
                 3.5428880858404626e-30, 2.0e-12,
                 "Breit-Wheeler high-energy evaluation is unstable");
  check_throws<std::invalid_argument>(
      [&cross_section] {
        static_cast<void>(cross_section.cross_section_cm2(1.0e12, 1.0, 1.1));
      },
      "Breit-Wheeler accepted an invalid collision cosine");

  const FlatLambdaCdmCosmology author_cosmology(70.0, 0.3,
                                                "author-cosmology");
  check_relative(author_cosmology.hubble_rate_s_inverse(0.0),
                 70.0e5 / constants::megaparsec_cm, 1.0e-15,
                 "Hubble constant conversion is incorrect");
  check_relative(author_cosmology.proper_time_per_redshift_s(0.0),
                 1.0 / author_cosmology.hubble_rate_s_inverse(0.0), 1.0e-15,
                 "cosmological dt/dz is incorrect at z=0");

  const GammaGammaOpticalDepth calculator(author_cosmology, cross_section,
                                          {0.15, 0.01});
  const CmbPhotonField cmb;
  const TabulatedPhotonField saldana(
      "EBL-Saldana-Lopez-2021-fiducial",
      gamma_data_path("ebl_Saldana2021_fiducial.txt"));
  const TabulatedPhotonField dominguez(
      "EBL-Dominguez-2011-fiducial",
      gamma_data_path("ebl_Dominguez2011_fiducial.txt"));
  const Nitu2021RadioPhotonField nitu;

  check(calculator.optical_depth(1.0e12, 0.0, cmb) == 0.0,
        "zero-distance optical depth is not zero");
  check(calculator.optical_depth(1.0e15, 0.1, cmb) > 0.0,
        "CMB optical depth above threshold is not positive");
  const auto local_absorption =
      calculator.absorption_rate_s_inverse(1.0e15, 0.1, cmb);
  check(std::isfinite(local_absorption) && local_absorption > 0.0,
        "local CMB gamma-gamma absorption rate is not positive");
  check_relative(
      local_absorption,
      gnuprop::physics::constants::speed_of_light_cm_per_s *
          calculator.inverse_mean_free_path_cm_inverse(1.0e15, 0.1, cmb),
      2.0e-15, "gamma-gamma absorption rate is not c/lambda");

  // Values published with the archived fiducial author tables. The tolerance
  // includes interpolation and conversion differences from their generators.
  check_relative(
      calculator.optical_depth(1.01797e12, 1.0, dominguez), 14.2377, 1.0e-2,
      "Dominguez fiducial optical depth disagrees with author table");
  check_relative(
      calculator.optical_depth(0.990814e12, 1.0, saldana), 12.049419, 1.0e-2,
      "Saldana-Lopez fiducial optical depth disagrees with author table");
  const auto radio_absorption =
      calculator.absorption_rate_s_inverse(1.0e20, 0.0, nitu);
  check(std::isfinite(radio_absorption) && radio_absorption > 0.0,
        "Nitu2021 gamma-gamma absorption rate is not positive");
  check_relative(radio_absorption, 5.53086682489381e-15, 2.0e-6,
                 "Nitu2021 gamma-gamma absorption rate has changed");

  const auto table = make_gamma_gamma_optical_depth_table(
      {1.0e11, 1.0e12}, {0.0, 0.1}, calculator,
      {{"cmb", std::cref(cmb)},
       {"saldana2021", std::cref(saldana)},
       {"dominguez2011", std::cref(dominguez)},
       {"nitu2021", std::cref(nitu)}});
  check(table.shape() == std::vector<std::size_t>({2, 2}),
        "gamma-gamma table shape is incorrect");
  check(table.fields().size() == 4,
        "gamma-gamma component field count is incorrect");
  check(table.metadata().at("gamma_energy_convention") ==
            "observed at z=0; local energy is E_observed*(1+z)",
        "gamma-ray energy convention is not explicit");
  for (const auto &field : table.fields()) {
    check(field.values()[0] == 0.0 && field.values()[2] == 0.0,
          "gamma-gamma table is nonzero at source redshift zero");
    check(field.values()[1] >= 0.0 && field.values()[3] >= 0.0,
          "gamma-gamma table contains a negative optical depth");
  }
  const GammaGammaOpticalDepthTable consumer(table);
  check_relative(consumer.optical_depth("dominguez2011", 1.0e12, 0.1),
                 table.fields()[2].values()[3], 1.0e-14,
                 "gamma-gamma consumer changed a table node");
  check_relative(consumer.optical_depth("nitu2021", 1.0e12, 0.1),
                 table.fields()[3].values()[3], 1.0e-14,
                 "gamma-gamma consumer changed a Nitu2021 table node");
  check_throws<std::invalid_argument>(
      [&consumer] {
        static_cast<void>(consumer.optical_depth("all-ebl", 1.0e12, 0.1));
      },
      "gamma-gamma consumer accepted an unknown component");

  const auto absorption_table = make_gamma_gamma_absorption_rate_table(
      {1.0e14, 1.0e15}, {0.0, 0.1}, calculator,
      {{"cmb", std::cref(cmb)},
       {"saldana2021", std::cref(saldana)},
       {"dominguez2011", std::cref(dominguez)},
       {"nitu2021", std::cref(nitu)}});
  check(absorption_table.shape() == std::vector<std::size_t>({2, 2}) &&
            absorption_table.fields().size() == 4,
        "gamma-gamma absorption-rate table has the wrong layout");
  check(absorption_table.fields()[0].name() == "gamma_absorption_rate_cmb" &&
            absorption_table.fields()[0].unit() == "s^-1" &&
            absorption_table.metadata().at("schema") ==
                "gamma-gamma-absorption-rate-v1" &&
            absorption_table.metadata().at("rate_convention").find(
                "no dt/dz factor") != std::string::npos,
        "gamma-gamma absorption-rate schema is incomplete");
  check(absorption_table.fields()[3].name() ==
            "gamma_absorption_rate_nitu2021",
        "Nitu2021 absorption-rate field is missing");
  for (const auto &field : absorption_table.fields()) {
    for (const auto value : field.values()) {
      check(std::isfinite(value) && value >= 0.0,
            "gamma-gamma absorption table contains an invalid rate");
    }
  }
}
