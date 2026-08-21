#include "gnuprop/data/binary_table.hpp"
#include "gnuprop/physics/aharonian_1983_gamma_gamma_pair_production.hpp"
#include "gnuprop/physics/cmb_photon_field.hpp"
#include "gnuprop/physics/gamma_gamma_pair_production.hpp"
#include "gnuprop/physics/gamma_gamma_pair_production_table.hpp"
#include "gnuprop/physics/nitu_2021_radio_photon_field.hpp"
#include "gnuprop/physics/tabulated_photon_field.hpp"

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct Options {
  std::filesystem::path output;
  std::filesystem::path data_directory = "data";
  double minimum_energy_eV = 1.0e9;
  double maximum_energy_eV = 1.0e23;
  std::size_t energy_nodes = 141;
  double minimum_symmetric_fraction = 1.0e-14;
  double maximum_symmetric_fraction = 0.5;
  std::size_t fraction_nodes = 384;
  double maximum_redshift = 3.9;
  std::size_t redshift_nodes = 79;
  double maximum_log_energy_step = 0.25;
};

void print_usage(std::ostream &stream) {
  stream
      << "usage: gnuprop-generate-gamma-gamma-pairs --output FILE [options]\n"
         "options:\n"
         "  --data-dir DIR       canonical input directory (default: data)\n"
         "  --energy-min EV      minimum local gamma energy (default: 1e9)\n"
         "  --energy-max EV      maximum local gamma energy (default: 1e23)\n"
         "  --energy-nodes N     logarithmic gamma-energy size (default: 141)\n"
         "  --x-min X            minimum symmetric lepton fraction (default: "
         "1e-14)\n"
         "  --x-max X            maximum symmetric fraction (default: 0.5)\n"
         "  --x-nodes N          logarithmic fraction-grid size (default: "
         "384)\n"
         "  --redshift-max Z     maximum redshift (default: 3.9)\n"
         "  --redshift-nodes N   linear redshift-grid size (default: 79)\n"
         "  --integration-log-step VALUE  maximum d ln(epsilon) (default: "
         "0.25)\n";
}

double parse_double(const char *text, const char *option) {
  const std::string input(text);
  std::size_t parsed = 0;
  const auto result = std::stod(input, &parsed);
  if (parsed != input.size() || !std::isfinite(result)) {
    throw std::invalid_argument(std::string("invalid value for ") + option);
  }
  return result;
}

std::size_t parse_size(const char *text, const char *option) {
  const std::string input(text);
  std::size_t parsed = 0;
  const auto result = std::stoull(input, &parsed);
  if (parsed != input.size() || result > 1000000ULL) {
    throw std::invalid_argument(std::string("invalid value for ") + option);
  }
  return static_cast<std::size_t>(result);
}

Options parse_options(int argc, char **argv) {
  Options options;
  for (int argument = 1; argument < argc; ++argument) {
    const std::string option(argv[argument]);
    if (option == "--help" || option == "-h") {
      print_usage(std::cout);
      std::exit(0);
    }
    if (argument + 1 >= argc) {
      throw std::invalid_argument("missing value for " + option);
    }
    const auto *value = argv[++argument];
    if (option == "--output") {
      options.output = value;
    } else if (option == "--data-dir") {
      options.data_directory = value;
    } else if (option == "--energy-min") {
      options.minimum_energy_eV = parse_double(value, "--energy-min");
    } else if (option == "--energy-max") {
      options.maximum_energy_eV = parse_double(value, "--energy-max");
    } else if (option == "--energy-nodes") {
      options.energy_nodes = parse_size(value, "--energy-nodes");
    } else if (option == "--x-min") {
      options.minimum_symmetric_fraction = parse_double(value, "--x-min");
    } else if (option == "--x-max") {
      options.maximum_symmetric_fraction = parse_double(value, "--x-max");
    } else if (option == "--x-nodes") {
      options.fraction_nodes = parse_size(value, "--x-nodes");
    } else if (option == "--redshift-max") {
      options.maximum_redshift = parse_double(value, "--redshift-max");
    } else if (option == "--redshift-nodes") {
      options.redshift_nodes = parse_size(value, "--redshift-nodes");
    } else if (option == "--integration-log-step") {
      options.maximum_log_energy_step =
          parse_double(value, "--integration-log-step");
    } else {
      throw std::invalid_argument("unknown option " + option);
    }
  }

  if (options.output.empty()) {
    throw std::invalid_argument("--output is required");
  }
  if (!(options.minimum_energy_eV > 0.0) ||
      !(options.maximum_energy_eV > options.minimum_energy_eV) ||
      options.energy_nodes < 2 ||
      !(options.minimum_symmetric_fraction > 0.0) ||
      !(options.maximum_symmetric_fraction >
        options.minimum_symmetric_fraction) ||
      options.maximum_symmetric_fraction > 0.5 || options.fraction_nodes < 2 ||
      !(options.maximum_redshift > 0.0) || options.redshift_nodes < 2 ||
      !(options.maximum_log_energy_step > 0.0)) {
    throw std::invalid_argument(
        "invalid gamma-gamma pair-production generation settings");
  }
  return options;
}

std::vector<double> logarithmic_grid(double minimum, double maximum,
                                     std::size_t size) {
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

std::vector<double> linear_grid(double minimum, double maximum,
                                std::size_t size) {
  std::vector<double> result;
  result.reserve(size);
  for (std::size_t index = 0; index < size; ++index) {
    result.push_back(minimum + (maximum - minimum) *
                                   static_cast<double>(index) /
                                   static_cast<double>(size - 1));
  }
  result.front() = minimum;
  result.back() = maximum;
  return result;
}

} // namespace

int main(int argc, char **argv) {
  try {
    const auto options = parse_options(argc, argv);
    const gnuprop::physics::CmbPhotonField cmb;
    const gnuprop::physics::TabulatedPhotonField saldana(
        "EBL-Saldana-Lopez-2021-fiducial",
        options.data_directory / "ebl_Saldana2021_fiducial.txt");
    const gnuprop::physics::TabulatedPhotonField dominguez(
        "EBL-Dominguez-2011-fiducial",
        options.data_directory / "ebl_Dominguez2011_fiducial.txt");
    const gnuprop::physics::Nitu2021RadioPhotonField nitu;
    const gnuprop::physics::Aharonian1983GammaGammaPairProduction model;
    const gnuprop::physics::GammaGammaPairProductionRates rates(
        model, {options.maximum_log_energy_step});

    auto table = gnuprop::physics::make_gamma_gamma_pair_production_table(
        linear_grid(0.0, options.maximum_redshift, options.redshift_nodes),
        logarithmic_grid(options.minimum_symmetric_fraction,
                         options.maximum_symmetric_fraction,
                         options.fraction_nodes),
        logarithmic_grid(options.minimum_energy_eV, options.maximum_energy_eV,
                         options.energy_nodes),
        rates,
        {{"cmb", std::cref(cmb)},
         {"saldana2021", std::cref(saldana)},
         {"dominguez2011", std::cref(dominguez)},
         {"nitu2021", std::cref(nitu)}},
        {{"differential_cross_section_source",
          "Aharonian, Atoyan and Nagapetyan 1983, "
          "doi:10.1007/BF01005624"},
         {"implementation_origin",
          "GnuProp Interactions::PhotoPair::dsigma_dE, algebraically "
          "stabilized"},
         {"cmb_source", "Fixsen 2009, doi:10.1088/0004-637X/707/2/916"},
         {"cmb_numerical_support", "Planck spectrum truncated at 100 kT"},
         {"saldana2021_source",
          "Saldana-Lopez et al. 2021, doi:10.1093/mnras/stab2393"},
         {"dominguez2011_source", "Dominguez et al. 2011, "
                                   "doi:10.1111/j.1365-2966.2010.17631.x"},
         {"nitu2021_source",
          "Nitu et al. 2021, doi:10.1016/j.astropartphys.2020.102532"},
         {"nitu2021_model",
          "CRPropa3-data URB_Nitu21 analytic polynomial, 1 kHz to 1 THz"},
         {"nitu2021_redshift_evolution",
          "none: comoving spectral density fixed at local photon energy; "
          "physical density scales as (1+z)^3"}});
    gnuprop::data::write_binary_table(options.output, table);
    std::cout << "wrote " << options.output << " with " << table.cell_count()
              << " (z,u,E_gamma) cells and " << table.fields().size()
              << " photon-field components\n";
  } catch (const std::exception &error) {
    std::cerr << "gnuprop-generate-gamma-gamma-pairs: " << error.what()
              << '\n';
    print_usage(std::cerr);
    return 1;
  }
}
