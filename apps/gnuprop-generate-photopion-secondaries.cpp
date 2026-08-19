#include "gnuprop/data/binary_table.hpp"
#include "gnuprop/physics/cmb_photon_field.hpp"
#include "gnuprop/physics/constants.hpp"
#include "gnuprop/physics/kelner_aharonian_2008_photopion.hpp"
#include "gnuprop/physics/photopion_secondary_production.hpp"
#include "gnuprop/physics/photopion_secondary_production_table.hpp"
#include "gnuprop/physics/tabulated_photon_field.hpp"

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct Options {
  std::filesystem::path output;
  std::filesystem::path data_directory = "data";
  std::filesystem::path parameter_directory;
  double minimum_energy_eV = 1.0e15;
  double maximum_energy_eV = 1.0e24;
  std::size_t energy_nodes = 144;
  double minimum_fraction = 1.0e-6;
  double maximum_fraction = 1.0;
  std::size_t fraction_nodes = 384;
  double maximum_redshift = std::numeric_limits<double>::quiet_NaN();
  std::size_t redshift_nodes = 0;
  double maximum_log_eta_step = 0.25;
};

void print_usage(std::ostream &stream) {
  stream
      << "usage: gnuprop-generate-photopion-secondaries --output FILE "
         "[options]\n"
         "options:\n"
         "  --data-dir DIR       canonical input directory (default: data)\n"
         "  --parameter-dir DIR  Kelner-Aharonian parameter directory\n"
         "                       (default: DATA/original/xsecs_kelner_2018)\n"
         "  --energy-min EV      minimum local proton energy (default: 1e15)\n"
         "  --energy-max EV      maximum local proton energy (default: 1e24)\n"
         "  --energy-nodes N     logarithmic proton-energy size (default: "
         "144)\n"
         "  --x-min X            minimum E_secondary/E_proton (default: 1e-6)\n"
         "  --x-max X            maximum E_secondary/E_proton (default: 1)\n"
         "  --x-nodes N          logarithmic fraction-grid size (default: "
         "384)\n"
         "  --redshift-max Z     maximum redshift for a linear custom grid\n"
         "  --redshift-nodes N   custom redshift-grid size; use with "
         "--redshift-max\n"
         "                       (default: native Dominguez redshift nodes)\n"
         "  --integration-log-step VALUE  maximum d ln(eta) (default: 0.25)\n";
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
    } else if (option == "--parameter-dir") {
      options.parameter_directory = value;
    } else if (option == "--energy-min") {
      options.minimum_energy_eV = parse_double(value, "--energy-min");
    } else if (option == "--energy-max") {
      options.maximum_energy_eV = parse_double(value, "--energy-max");
    } else if (option == "--energy-nodes") {
      options.energy_nodes = parse_size(value, "--energy-nodes");
    } else if (option == "--x-min") {
      options.minimum_fraction = parse_double(value, "--x-min");
    } else if (option == "--x-max") {
      options.maximum_fraction = parse_double(value, "--x-max");
    } else if (option == "--x-nodes") {
      options.fraction_nodes = parse_size(value, "--x-nodes");
    } else if (option == "--redshift-max") {
      options.maximum_redshift = parse_double(value, "--redshift-max");
    } else if (option == "--redshift-nodes") {
      options.redshift_nodes = parse_size(value, "--redshift-nodes");
    } else if (option == "--integration-log-step") {
      options.maximum_log_eta_step =
          parse_double(value, "--integration-log-step");
    } else {
      throw std::invalid_argument("unknown option " + option);
    }
  }

  if (options.output.empty()) {
    throw std::invalid_argument("--output is required");
  }
  const auto has_redshift_maximum = std::isfinite(options.maximum_redshift);
  const auto has_redshift_nodes = options.redshift_nodes != 0;
  if (has_redshift_maximum != has_redshift_nodes) {
    throw std::invalid_argument(
        "--redshift-max and --redshift-nodes must be specified together");
  }
  if (!(options.minimum_energy_eV > 0.0) ||
      !(options.maximum_energy_eV > options.minimum_energy_eV) ||
      options.energy_nodes < 2 || !(options.minimum_fraction > 0.0) ||
      !(options.maximum_fraction > options.minimum_fraction) ||
      options.maximum_fraction > 1.0 || options.fraction_nodes < 2 ||
      (has_redshift_maximum &&
       (!(options.maximum_redshift > 0.0) || options.redshift_nodes < 2)) ||
      !(options.maximum_log_eta_step > 0.0)) {
    throw std::invalid_argument(
        "invalid photopion secondary-production generation settings");
  }
  if (options.parameter_directory.empty()) {
    options.parameter_directory =
        options.data_directory / "original" / "xsecs_kelner_2018";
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

std::string numeric_string(double value) {
  std::ostringstream stream;
  stream << std::setprecision(17) << value;
  return stream.str();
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
    const gnuprop::physics::KelnerAharonian2008PhotoPionModel model(
        options.parameter_directory);
    const gnuprop::physics::PhotoPionSecondaryProductionRates rates(
        model, {options.maximum_log_eta_step});

    const auto redshifts =
        std::isfinite(options.maximum_redshift)
            ? linear_grid(0.0, options.maximum_redshift, options.redshift_nodes)
            : dominguez.redshift_nodes();
    auto table = gnuprop::physics::make_photopion_secondary_production_table(
        redshifts,
        logarithmic_grid(options.minimum_fraction, options.maximum_fraction,
                         options.fraction_nodes),
        logarithmic_grid(options.minimum_energy_eV, options.maximum_energy_eV,
                         options.energy_nodes),
        rates,
        {{"cmb", std::cref(cmb)},
         {"saldana2021", std::cref(saldana)},
         {"dominguez2011", std::cref(dominguez)}},
        {{"kelner_aharonian_source",
          "Kelner and Aharonian 2008, doi:10.1103/PhysRevD.78.034013"},
         {"kelner_aharonian_erratum",
          "Kelner and Aharonian 2010, doi:10.1103/PhysRevD.82.099901"},
         {"parameter_directory", options.parameter_directory.string()},
         {"pion_mass_eV",
          numeric_string(gnuprop::physics::constants::neutral_pion_mass_eV)},
         {"cmb_source", "Fixsen 2009, doi:10.1088/0004-637X/707/2/916"},
         {"saldana2021_source",
          "Saldana-Lopez et al. 2021, doi:10.1093/mnras/stab2393"},
         {"dominguez2011_source", "Dominguez et al. 2011, "
                                  "doi:10.1111/j.1365-2966.2010.17631.x"}});
    gnuprop::data::write_binary_table(options.output, table);
    std::cout << "wrote " << options.output << " with " << table.cell_count()
              << " (z,x,E_p) cells and " << table.fields().size()
              << " gamma/neutrino photon-field components\n";
  } catch (const std::exception &error) {
    std::cerr << "gnuprop-generate-photopion-secondaries: " << error.what()
              << '\n';
    print_usage(std::cerr);
    return 1;
  }
}
