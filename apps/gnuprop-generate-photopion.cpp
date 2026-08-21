#include "gnuprop/data/binary_table.hpp"
#include "gnuprop/physics/cmb_photon_field.hpp"
#include "gnuprop/physics/photopion_continuous_losses.hpp"
#include "gnuprop/physics/photopion_table.hpp"
#include "gnuprop/physics/sophia_tabulated_inelasticity.hpp"
#include "gnuprop/physics/sophia_photopion.hpp"
#include "gnuprop/physics/tabulated_photon_field.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct Options {
  std::filesystem::path output;
  std::filesystem::path data_directory = "data";
  double minimum_energy_eV = 1.0e15;
  double maximum_energy_eV = 1.0e23;
  std::size_t energy_nodes = 161;
  std::string ebl_model = "dominguez2011";
  // zero means "use the native redshift nodes of the selected EBL model"
  double maximum_redshift = 0.0;
  std::size_t redshift_nodes = 0;
};

// The EBL models are alternatives, never summed, so one table carries one of
// them; the file records which in its ebl_model metadata.
struct EblModel {
  const char* name;
  const char* file;
  const char* field_id;
  const char* source;
};

constexpr std::array<EblModel, 2> kEblModels = {{
    {"dominguez2011", "ebl_Dominguez2011_fiducial.txt",
     "EBL-Dominguez2011-fiducial",
     "Dominguez et al. 2011, doi:10.1111/j.1365-2966.2010.17631.x"},
    {"saldana2021", "ebl_Saldana2021_fiducial.txt",
     "EBL-Saldana-Lopez-2021-fiducial",
     "Saldana-Lopez et al. 2021, doi:10.1093/mnras/stab2393"},
}};

const EblModel& find_ebl_model(const std::string& name) {
  for (const auto& model : kEblModels) {
    if (name == model.name) {
      return model;
    }
  }
  throw std::invalid_argument("unknown EBL model '" + name +
                              "'; known models are dominguez2011, saldana2021");
}

void print_usage(std::ostream& stream) {
  stream << "usage: gnuprop-generate-photopion --output FILE [options]\n"
            "options:\n"
            "  --data-dir DIR       input directory (default: data)\n"
            "  --energy-min EV      minimum nucleon energy (default: 1e15)\n"
            "  --energy-max EV      maximum nucleon energy (default: 1e23)\n"
            "  --energy-nodes N     logarithmic grid size (default: 161)\n"
            "  --ebl MODEL          dominguez2011 | saldana2021\n"
            "                       (default: dominguez2011)\n"
            "  --redshift-max Z     maximum local redshift\n"
            "                       (default: native nodes of the EBL model)\n"
            "  --redshift-nodes N   linear redshift-grid size; use with\n"
            "                       --redshift-max\n";
}

double parse_double(const char* text, const char* option) {
  const std::string input(text);
  std::size_t parsed = 0;
  const auto result = std::stod(input, &parsed);
  if (parsed != input.size() || !std::isfinite(result)) {
    throw std::invalid_argument(std::string("invalid value for ") + option);
  }
  return result;
}

std::size_t parse_size(const char* text, const char* option) {
  const std::string input(text);
  std::size_t parsed = 0;
  const auto result = std::stoull(input, &parsed);
  if (parsed != input.size()) {
    throw std::invalid_argument(std::string("invalid value for ") + option);
  }
  if (result > 1000000ULL) {
    throw std::invalid_argument(std::string("value is too large for ") + option);
  }
  return static_cast<std::size_t>(result);
}

Options parse_options(int argc, char** argv) {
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
    const auto* value = argv[++argument];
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
    } else if (option == "--ebl") {
      options.ebl_model = value;
    } else if (option == "--redshift-max") {
      options.maximum_redshift = parse_double(value, "--redshift-max");
    } else if (option == "--redshift-nodes") {
      options.redshift_nodes = parse_size(value, "--redshift-nodes");
    } else {
      throw std::invalid_argument("unknown option " + option);
    }
  }
  if (options.output.empty()) {
    throw std::invalid_argument("--output is required");
  }
  if (!(options.minimum_energy_eV > 0.0) ||
      !(options.maximum_energy_eV > options.minimum_energy_eV) ||
      options.energy_nodes < 2) {
    throw std::invalid_argument("invalid energy grid");
  }
  find_ebl_model(options.ebl_model);
  if ((options.maximum_redshift > 0.0) != (options.redshift_nodes > 0)) {
    throw std::invalid_argument(
        "--redshift-max and --redshift-nodes must be given together");
  }
  if (options.redshift_nodes == 1) {
    throw std::invalid_argument("a redshift grid needs at least two nodes");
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
  const auto width = maximum - minimum;
  for (std::size_t index = 0; index < size; ++index) {
    result.push_back(minimum + width * static_cast<double>(index) /
                                   static_cast<double>(size - 1));
  }
  result.front() = minimum;
  result.back() = maximum;
  return result;
}

} // namespace

int main(int argc, char** argv) {
  try {
    const auto options = parse_options(argc, argv);
    const auto cross_section_path =
        options.data_directory / "xsecs_photopion_sophia.txt";
    const auto inelasticity_path =
        options.data_directory / "inelasticity_photopion_sophia.txt";
    const auto& ebl_model = find_ebl_model(options.ebl_model);
    const auto ebl_path = options.data_directory / ebl_model.file;

    const gnuprop::physics::SophiaPhotoPionCrossSection cross_section(
        cross_section_path);
    const gnuprop::physics::SophiaTabulatedPhotoPionInelasticity
        inelasticity(inelasticity_path);
    const gnuprop::physics::PhotoPionContinuousLosses losses(cross_section,
                                                              inelasticity);
    const gnuprop::physics::CmbPhotonField cmb;
    const gnuprop::physics::TabulatedPhotonField ebl(ebl_model.field_id,
                                                     ebl_path);

    const auto energies = logarithmic_grid(options.minimum_energy_eV,
                                           options.maximum_energy_eV,
                                           options.energy_nodes);
    const auto redshifts =
        options.redshift_nodes > 0
            ? linear_grid(0.0, options.maximum_redshift, options.redshift_nodes)
            : ebl.redshift_nodes();

    auto table = gnuprop::physics::make_photopion_continuous_loss_table(
        energies, redshifts, losses,
        {{"cmb", std::cref(cmb)}, {"ebl", std::cref(ebl)}},
        {{"cmb_source", "Fixsen 2009, doi:10.1088/0004-637X/707/2/916"},
         {"ebl_model", ebl_model.name},
         {"ebl_source", ebl_model.source},
         {"photopion_source", "Muecke et al. 2000, arXiv:astro-ph/9903478"},
         {"ebl_density_convention", "input contains physical density; no extra (1+z)^3 factor"}});
    gnuprop::data::write_binary_table(options.output, table);
    std::cout << "wrote " << options.output << " with " << table.cell_count()
              << " energy-redshift cells and " << table.fields().size()
              << " fields\n";
  } catch (const std::exception& error) {
    std::cerr << "gnuprop-generate-photopion: " << error.what() << '\n';
    print_usage(std::cerr);
    return 1;
  }
}
