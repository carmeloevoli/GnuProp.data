#include "gnuprop/physics/kelner_aharonian_2008_photopion.hpp"
#include "gnuprop/physics/photopion_kernel_conversion.hpp"

#include <cstdlib>
#include <exception>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

struct Options {
  std::filesystem::path source_directory = "data/original/xsecs_kelner_2018";
  std::filesystem::path output;
  gnuprop::physics::PhotoPionKernelGrid grid;
};

void print_usage(std::ostream &stream) {
  stream << "usage: gnuprop-convert-kelner2008 --output FILE [options]\n"
            "options:\n"
            "  --source-dir DIR  author-parameter directory\n"
            "                    (default: data/original/xsecs_kelner_2018)\n"
            "  --eta-nodes N     logarithmic eta-grid size before the model's\n"
            "                    own breakpoints are merged in (default: 200)\n"
            "  --x-nodes N       logarithmic x-grid size (default: 200)\n"
            "  --x-min X         smallest tabulated E_secondary/E_proton\n"
            "                    (default: 1e-4; below x_minus the kernels are\n"
            "                    flat, so a consumer clamps rather than zeroes)\n";
}

std::size_t parse_size(const std::string &text, const char *option) {
  std::size_t parsed = 0;
  const auto result = std::stoull(text, &parsed);
  if (parsed != text.size() || result < 2 || result > 1000000ULL) {
    throw std::invalid_argument(std::string("invalid value for ") + option);
  }
  return static_cast<std::size_t>(result);
}

double parse_double(const std::string &text, const char *option) {
  std::size_t parsed = 0;
  const auto result = std::stod(text, &parsed);
  if (parsed != text.size() || !(result > 0.0)) {
    throw std::invalid_argument(std::string("invalid value for ") + option);
  }
  return result;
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
    const auto value = std::string(argv[++argument]);
    if (option == "--source-dir") {
      options.source_directory = value;
    } else if (option == "--output") {
      options.output = value;
    } else if (option == "--eta-nodes") {
      options.grid.eta_nodes = parse_size(value, "--eta-nodes");
    } else if (option == "--x-nodes") {
      options.grid.energy_fraction_nodes = parse_size(value, "--x-nodes");
    } else if (option == "--x-min") {
      options.grid.minimum_energy_fraction = parse_double(value, "--x-min");
    } else {
      throw std::invalid_argument("unknown option " + option);
    }
  }
  if (options.output.empty()) {
    throw std::invalid_argument("--output is required");
  }
  if (!(options.grid.minimum_energy_fraction <
        options.grid.maximum_energy_fraction)) {
    throw std::invalid_argument("--x-min must be below one");
  }
  return options;
}

} // namespace

int main(int argc, char **argv) {
  try {
    const auto options = parse_options(argc, argv);
    const gnuprop::physics::KelnerAharonian2008PhotoPionModel model(
        options.source_directory);
    gnuprop::physics::write_photopion_kernel_table(
        options.output, model, options.grid,
        "Kelner and Aharonian 2008, doi:10.1103/PhysRevD.78.034013, with the "
        "2010 erratum doi:10.1103/PhysRevD.82.099901; fitted parameters from " +
            options.source_directory.string());

    const auto eta =
        gnuprop::physics::photopion_kernel_eta_nodes(model, options.grid);
    const auto fractions =
        gnuprop::physics::photopion_kernel_energy_fraction_nodes(options.grid);
    std::cout << "wrote " << options.output << " with " << eta.size() << " eta x "
              << fractions.size() << " x nodes for gamma and summed neutrinos\n";
  } catch (const std::exception &error) {
    std::cerr << "gnuprop-convert-kelner2008: " << error.what() << '\n';
    print_usage(std::cerr);
    return 1;
  }
}
