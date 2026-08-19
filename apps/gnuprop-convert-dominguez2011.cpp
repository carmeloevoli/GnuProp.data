#include "gnuprop/physics/dominguez_2011_ebl.hpp"
#include "gnuprop/physics/ebl_conversion.hpp"

#include <cstdlib>
#include <exception>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

struct Options {
  std::filesystem::path source_directory = "data/original/ebl_dominguez_2011";
  std::filesystem::path output;
};

void print_usage(std::ostream &stream) {
  stream << "usage: gnuprop-convert-dominguez2011 --output FILE [options]\n"
            "options:\n"
            "  --source-dir DIR  author-data directory "
            "(default: data/original/ebl_dominguez_2011)\n";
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
    } else {
      throw std::invalid_argument("unknown option " + option);
    }
  }
  if (options.output.empty()) {
    throw std::invalid_argument("--output is required");
  }
  return options;
}

} // namespace

int main(int argc, char **argv) {
  try {
    const auto options = parse_options(argc, argv);
    const auto source =
        options.source_directory / "ebl_dominguez2011_fiducial.txt";
    const auto table = gnuprop::physics::convert_dominguez_2011_ebl(source);
    gnuprop::physics::write_ebl_photon_field(options.output, table);
    std::cout << "wrote " << options.output << " with "
              << table.axes()[0].nodes().size() << " redshifts and "
              << table.axes()[1].nodes().size() << " photon energies\n";
  } catch (const std::exception &error) {
    std::cerr << "gnuprop-convert-dominguez2011: " << error.what() << '\n';
    print_usage(std::cerr);
    return 1;
  }
}
