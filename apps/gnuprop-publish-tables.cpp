// Packages the master generator outputs into the official table directory.
//
// The regrouping itself lives in gnuprop/data/published_tables.hpp; this is the
// command line around it, plus the one thing that needs a file system: a table
// that two masters both produce -- the CMB component, which is independent of
// the EBL model -- must agree between them, or the masters were generated on
// different grids and the set would be silently inconsistent.

#include "gnuprop/data/binary_table.hpp"
#include "gnuprop/data/published_tables.hpp"

#include <cstdint>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct Options {
  std::filesystem::path output_directory;
  std::vector<std::filesystem::path> inputs;
};

void print_usage(std::ostream& stream) {
  stream << "usage: gnuprop-publish-tables --output-dir DIR --input FILE "
            "[--input FILE ...]\n"
            "options:\n"
            "  --output-dir DIR     directory to write the published tables to\n"
            "  --input FILE         a master table; repeat for each one\n"
            "\n"
            "Each input is split into one scalar table per projectile,\n"
            "secondary (when present), and radiation field, named\n"
            "<process>_<projectile>[_to_<secondary>]_<target>.gpd.\n"
            "Only the scalar value payload is stored; regular axes are in\n"
            "the compact header. Each file has a descriptive .txt sidecar.\n";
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
    if (option == "--output-dir") {
      options.output_directory = value;
    } else if (option == "--input") {
      options.inputs.emplace_back(value);
    } else {
      throw std::invalid_argument("unknown option " + option);
    }
  }
  if (options.output_directory.empty()) {
    throw std::invalid_argument("--output-dir is required");
  }
  if (options.inputs.empty()) {
    throw std::invalid_argument("at least one --input is required");
  }
  return options;
}

void write_text(const std::filesystem::path& path, const std::string& text) {
  std::ofstream stream(path);
  stream << text;
  if (!stream.flush()) {
    throw std::runtime_error("cannot write " + path.string());
  }
}

// A 64-bit FNV-1a over the axes and payload, so a table published twice from
// two masters can be checked for agreement instead of silently overwritten.
std::uint64_t fingerprint(const gnuprop::data::Table& table) {
  std::uint64_t hash = 1469598103934665603ULL;
  const auto absorb = [&hash](const void* data, std::size_t size) {
    const auto* bytes = static_cast<const unsigned char*>(data);
    for (std::size_t index = 0; index < size; ++index) {
      hash = (hash ^ bytes[index]) * 1099511628211ULL;
    }
  };
  for (const auto& axis : table.axes()) {
    absorb(axis.nodes().data(), axis.nodes().size() * sizeof(double));
  }
  for (const auto& field : table.fields()) {
    absorb(field.name().data(), field.name().size());
    absorb(field.values().data(), field.values().size() * sizeof(double));
  }
  return hash;
}

} // namespace

int main(int argc, char** argv) {
  try {
    const auto options = parse_options(argc, argv);

    // Split everything before writing anything: a directory half replaced by a
    // run that then fails is worse than one left untouched.
    std::vector<gnuprop::data::PublishedTable> published;
    std::map<std::string, std::uint64_t> seen;
    for (const auto& input : options.inputs) {
      const auto master = gnuprop::data::read_binary_table(input);
      for (auto& table :
           gnuprop::data::publish_tables(master, input.filename().string())) {
        const auto mark = fingerprint(table.table);
        const auto previous = seen.find(table.stem);
        if (previous != seen.end()) {
          if (previous->second != mark) {
            throw std::invalid_argument(
                table.stem +
                ".gpd is produced by two masters with different values; they "
                "were most likely generated on different grids");
          }
          continue; // the same table, already collected
        }
        seen.emplace(table.stem, mark);
        published.push_back(std::move(table));
      }
    }

    std::filesystem::create_directories(options.output_directory);
    std::vector<std::uintmax_t> byte_counts;
    byte_counts.reserve(published.size());
    for (const auto& table : published) {
      const auto path =
          options.output_directory / (table.stem + ".gpd");
      gnuprop::data::write_binary_table(path, table.table);
      const auto byte_count = std::filesystem::file_size(path);
      byte_counts.push_back(byte_count);
      write_text(options.output_directory / (table.stem + ".txt"),
                 gnuprop::data::describe_published_table(table, byte_count));
      std::cout << "wrote " << path.filename().string() << " (" << byte_count
                << " bytes)\n";
    }

    write_text(
        options.output_directory / "README.md",
        gnuprop::data::describe_published_directory(published, byte_counts));
    std::cout << "published " << published.size() << " tables to "
              << options.output_directory.string() << "\n";
  } catch (const std::exception& error) {
    std::cerr << "gnuprop-publish-tables: " << error.what() << '\n';
    print_usage(std::cerr);
    return 1;
  }
}
