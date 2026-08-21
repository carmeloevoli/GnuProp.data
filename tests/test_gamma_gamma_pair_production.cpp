#include "test_support.hpp"

#include "gnuprop/physics/aharonian_1983_gamma_gamma_pair_production.hpp"
#include "gnuprop/physics/breit_wheeler.hpp"
#include "gnuprop/physics/cmb_photon_field.hpp"
#include "gnuprop/physics/constants.hpp"
#include "gnuprop/physics/gamma_gamma_pair_production.hpp"
#include "gnuprop/physics/gamma_gamma_pair_production_table.hpp"
#include "gnuprop/physics/gamma_gamma_pair_production_table_reader.hpp"
#include "gnuprop/physics/nitu_2021_radio_photon_field.hpp"
#include "gnuprop/physics/tabulated_photon_field.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <functional>
#include <stdexcept>
#include <tuple>
#include <vector>

using namespace gnuprop::physics;

namespace {

template <typename Function>
double gauss_legendre_8(Function &&function, double lower, double upper) {
  constexpr std::array<double, 4> nodes{{
      0.1834346424956498,
      0.5255324099163290,
      0.7966664774136267,
      0.9602898564975363,
  }};
  constexpr std::array<double, 4> weights{{
      0.3626837833783620,
      0.3137066458778873,
      0.2223810344533745,
      0.1012285362903763,
  }};
  const auto midpoint = 0.5 * (lower + upper);
  const auto half_width = 0.5 * (upper - lower);
  double result = 0.0;
  for (std::size_t point = 0; point < nodes.size(); ++point) {
    const auto offset = half_width * nodes[point];
    result += half_width * weights[point] *
              (function(midpoint - offset) + function(midpoint + offset));
  }
  return result;
}

template <typename Function>
double integrate_composite(Function &&function, double lower, double upper,
                           double maximum_step) {
  const auto intervals = std::max<std::size_t>(
      1, static_cast<std::size_t>(std::ceil((upper - lower) / maximum_step)));
  const auto width = (upper - lower) / static_cast<double>(intervals);
  double result = 0.0;
  for (std::size_t interval = 0; interval < intervals; ++interval) {
    const auto a = lower + width * static_cast<double>(interval);
    result += gauss_legendre_8(function, a, a + width);
  }
  return result;
}

std::filesystem::path pair_data_path(const char *filename) {
  return std::filesystem::path(GNUPROP_TEST_DATA_DIR) / filename;
}

double precise_angle_averaged_cross_section(
    const BreitWheelerCrossSection &cross_section, double y) {
  if (y <= 1.0) {
    return 0.0;
  }
  constexpr double electron_mass_squared =
      constants::electron_mass_eV * constants::electron_mass_eV;
  // 2/y^2 integral_1^y chi sigma(chi) dchi, with ln(chi)=v^2.
  return 4.0 / (y * y) *
         integrate_composite(
             [&](double root_log_chi) {
               const auto chi = std::exp(root_log_chi * root_log_chi);
               return root_log_chi * chi * chi *
                      cross_section.cross_section_cm2(
                          4.0 * electron_mass_squared * chi);
             },
             0.0, std::sqrt(std::log(y)), 0.01);
}

} // namespace

void test_gamma_gamma_pair_production() {
  const Aharonian1983GammaGammaPairProduction model;
  check(model.id() == "Aharonian-Atoyan-Nagapetyan-1983",
        "gamma-gamma pair-production model id changed");

  constexpr double gamma_energy = 1.0e15;
  constexpr double target_energy = 1.0e-3;
  constexpr double fraction = 0.1;
  const auto differential_fraction =
      model.differential_cross_section_cm2_per_fraction(
          gamma_energy, target_energy, fraction);
  check(std::isfinite(differential_fraction) && differential_fraction > 0.0,
        "differential gamma-gamma pair cross section is not positive");
  check_relative(
      differential_fraction,
      model.differential_cross_section_cm2_per_fraction(
          gamma_energy, target_energy, 1.0 - fraction),
      2.0e-15, "differential pair spectrum lost x <-> 1-x symmetry");
  check_relative(
      model.differential_cross_section_cm2_per_eV(
          gamma_energy, target_energy, fraction * gamma_energy) *
          gamma_energy,
      differential_fraction, 2.0e-15,
      "d sigma/dE and d sigma/dx use inconsistent units");

  const auto threshold = model.minimum_target_photon_energy_eV(
      gamma_energy, fraction);
  check(model.differential_cross_section_cm2_per_fraction(
            gamma_energy, 0.999 * threshold, fraction) == 0.0,
        "differential pair cross section is nonzero below its moving "
        "threshold");
  check(model.differential_cross_section_cm2_per_fraction(
            gamma_energy, 1.001 * threshold, fraction) > 0.0,
        "differential pair cross section is zero above its moving threshold");

  // Integrating the differential spectrum over either lepton energy must give
  // the independently evaluated angle-averaged Breit-Wheeler cross section.
  const BreitWheelerCrossSection breit_wheeler;
  constexpr double electron_mass_squared =
      constants::electron_mass_eV * constants::electron_mass_eV;
  for (const auto y : {1.0001, 1.01, 1.1, 2.0, 100.0, 1.0e8}) {
    const auto epsilon = y * electron_mass_squared / gamma_energy;
    const auto beta = std::sqrt(1.0 - 1.0 / y);
    // Stable form of (1-beta)/2 when beta is close to one.
    const auto minimum_fraction = 1.0 / (2.0 * y * (1.0 + beta));
    const auto half_integral = integrate_composite(
        [&](double log_fraction) {
          const auto x = std::exp(log_fraction);
          return x * model.differential_cross_section_cm2_per_fraction(
                         gamma_energy, epsilon, x);
        },
        std::log(minimum_fraction), std::log(0.5), 0.005);
    const auto integrated_cross_section = 2.0 * half_integral;
    const auto angle_averaged_reference =
        precise_angle_averaged_cross_section(breit_wheeler, y);
    check_relative(
        integrated_cross_section, angle_averaged_reference, 5.0e-10,
        "differential pair cross section does not normalize to "
        "Breit-Wheeler absorption");
  }

  const CmbPhotonField cmb;
  const TabulatedPhotonField saldana(
      "EBL-Saldana-Lopez-2021-fiducial",
      pair_data_path("ebl_Saldana2021_fiducial.txt"));
  const TabulatedPhotonField dominguez(
      "EBL-Dominguez-2011-fiducial",
      pair_data_path("ebl_Dominguez2011_fiducial.txt"));
  const Nitu2021RadioPhotonField nitu;
  const GammaGammaPairProductionRates rates(model, {0.25});
  const GammaGammaPairProductionRates refined(model, {0.05});
  for (const auto &sample :
       std::vector<std::tuple<double, double, double,
                              std::reference_wrapper<const PhotonField>>>{
           {1.0e15, 0.1, 0.0, std::cref(cmb)},
           {1.0e20, 1.0e-5, 2.0, std::cref(cmb)},
           {1.0e13, 0.01, 0.0, std::cref(dominguez)},
           {1.0e18, 1.0e-5, 1.0, std::cref(dominguez)},
           {1.0e14, 0.1, 0.0, std::cref(saldana)},
           {1.0e18, 1.0e-4, 1.5, std::cref(saldana)},
           {1.0e20, 1.0e-3, 0.0, std::cref(nitu)},
           {1.0e22, 1.0e-4, 3.0, std::cref(nitu)}}) {
    const auto energy = std::get<0>(sample);
    const auto x = std::get<1>(sample);
    const auto redshift = std::get<2>(sample);
    const auto &field = std::get<3>(sample).get();
    const auto value = rates.combined_lepton_production_rate(
        x, energy, redshift, field);
    const auto reference = refined.combined_lepton_production_rate(
        x, energy, redshift, field);
    check(std::isfinite(value) && value > 0.0,
          "gamma-gamma pair-production rate is not positive");
    check_relative(value, reference, 2.0e-7,
                   "target-photon integral did not converge");
  }

  check_relative(
      rates.combined_lepton_production_rate(0.1, 1.0e15, 0.0, cmb),
      rates.combined_lepton_production_rate(0.9, 1.0e15, 0.0, cmb),
      1.0e-14, "integrated pair rate lost fraction symmetry");
  check_relative(
      rates.combined_lepton_production_rate(0.1, 5.0e14, 1.0, cmb),
      8.0 * rates.combined_lepton_production_rate(0.1, 1.0e15, 0.0,
                                                  cmb),
      2.0e-12, "CMB pair-production redshift scaling is wrong");

  // A second normalization check after convolution with a broad photon field.
  const auto support = cmb.interaction_energy_range_eV(0.0);
  const auto maximum_y = gamma_energy * support.second /
                         electron_mass_squared;
  const auto beta = std::sqrt(1.0 - 1.0 / maximum_y);
  const auto minimum_fraction =
      1.0 / (2.0 * maximum_y * (1.0 + beta));
  const auto half_combined_rate = integrate_composite(
      [&](double log_fraction) {
        const auto x = std::exp(log_fraction);
        return x * refined.combined_lepton_production_rate(
                       x, gamma_energy, 0.0, cmb);
      },
      std::log(minimum_fraction), std::log(0.5), 0.05);
  const auto integrated_combined_rate = 2.0 * half_combined_rate;
  const auto target_minimum =
      std::max(support.first, electron_mass_squared / gamma_energy);
  const auto precise_absorption_rate = constants::speed_of_light_cm_per_s *
      integrate_composite(
          [&](double log_target_energy) {
            const auto target = std::exp(log_target_energy);
            const auto y = gamma_energy * target / electron_mass_squared;
            return target * cmb.spectral_number_density(target, 0.0) *
                   precise_angle_averaged_cross_section(breit_wheeler, y);
          },
          std::log(target_minimum), std::log(support.second), 0.05);
  check_relative(integrated_combined_rate, 2.0 * precise_absorption_rate,
                 2.0e-6,
                 "pair source does not normalize to twice the gamma "
                 "absorption rate");

  const auto table = make_gamma_gamma_pair_production_table(
      {0.0, 0.1}, {0.1, 0.5}, {1.0e14, 1.0e15}, rates,
      {{"cmb", std::cref(cmb)},
       {"saldana2021", std::cref(saldana)},
       {"dominguez2011", std::cref(dominguez)},
       {"nitu2021", std::cref(nitu)}});
  check(table.shape() == std::vector<std::size_t>({2, 2, 2}) &&
            table.fields().size() == 4,
        "gamma-gamma pair-production table has the wrong layout");
  check(table.fields()[0].name() == "electron_positron_rate_cmb" &&
            table.metadata().at("lepton_multiplicity").find("2:") == 0,
        "gamma-gamma pair-production table does not identify its "
        "multiplicity");
  const GammaGammaPairProductionTable consumer(table);
  check_relative(consumer.production_rate("cmb", 1.0e15, 0.1, 0.0),
                 table.fields()[0].values()[1], 2.0e-15,
                 "pair-production consumer changed a table node");
  check_relative(consumer.production_rate("cmb", 1.0e15, 0.9,
                                          0.0),
                 table.fields()[0].values()[1], 1.0e-12,
                 "pair-production consumer did not apply fraction "
                 "symmetry");
  check(consumer.production_rate("cmb", 1.0e15, 0.0, 0.0) == 0.0,
        "pair-production consumer is nonzero at a fraction endpoint");
  check_throws<std::invalid_argument>(
      [&consumer] {
        static_cast<void>(
            consumer.production_rate("all-ebl", 1.0e15, 0.1, 0.0));
      },
      "pair-production consumer accepted an unknown photon component");

  // Reproduce one cell of each component on the default production spacing
  // and compare its trilinear midpoint with a fresh direct integration. This
  // tests the discretization error independently of quadrature convergence.
  const double fraction_log_step =
      std::log(0.5 / 1.0e-14) / 383.0;
  const double energy_log_step = std::log(1.0e14) / 140.0;
  for (const auto &sample :
       std::vector<std::tuple<const char *, double, double, double,
                              std::reference_wrapper<const PhotonField>>>{
           {"cmb", 1.0e15, 0.1, 0.525, std::cref(cmb)},
           {"dominguez2011", 1.0e13, 0.01, 0.525,
            std::cref(dominguez)},
           {"saldana2021", 1.0e18, 1.0e-4, 1.525,
            std::cref(saldana)},
           {"nitu2021", 1.0e20, 1.0e-3, 0.525, std::cref(nitu)}}) {
    const auto *component = std::get<0>(sample);
    const auto energy = std::get<1>(sample);
    const auto fraction_value = std::get<2>(sample);
    const auto redshift = std::get<3>(sample);
    const auto &field = std::get<4>(sample).get();
    const auto fraction_half_step = std::exp(0.5 * fraction_log_step);
    const auto energy_half_step = std::exp(0.5 * energy_log_step);
    const auto local = make_gamma_gamma_pair_production_table(
        {redshift - 0.025, redshift + 0.025},
        {fraction_value / fraction_half_step,
         fraction_value * fraction_half_step},
        {energy / energy_half_step, energy * energy_half_step}, rates,
        {{"cmb", std::cref(cmb)},
         {"saldana2021", std::cref(saldana)},
         {"dominguez2011", std::cref(dominguez)},
         {"nitu2021", std::cref(nitu)}});
    const GammaGammaPairProductionTable local_consumer(local);
    const auto interpolated = local_consumer.production_rate(
        component, energy, fraction_value, redshift);
    const auto direct = rates.combined_lepton_production_rate(
        fraction_value, energy, redshift, field);
    check_relative(interpolated, direct, 2.0e-2,
                   std::string("production-grid interpolation is too coarse ") +
                       "for " + component);
  }
}
