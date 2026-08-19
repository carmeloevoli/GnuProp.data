#include "gnuprop/data/binary_table.hpp"

#include <exception>
#include <iostream>
#include <string>

namespace {

const char* scale_name(gnuprop::data::AxisScale scale) {
  return scale == gnuprop::data::AxisScale::linear ? "linear" : "logarithmic";
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::cerr << "usage: gnuprop-table-info TABLE\n";
    return 2;
  }

  try {
    const auto table = gnuprop::data::read_binary_table(argv[1]);
    std::cout << "table: " << argv[1] << '\n';
    std::cout << "shape:";
    for (const auto extent : table.shape()) {
      std::cout << ' ' << extent;
    }
    std::cout << " (" << table.cell_count() << " cells)\n";

    std::cout << "axes:\n";
    for (const auto& axis : table.axes()) {
      std::cout << "  " << axis.name() << " [" << axis.unit() << "]: "
                << axis.nodes().size() << " nodes, " << scale_name(axis.scale())
                << ", [" << axis.nodes().front() << ", "
                << axis.nodes().back() << "]\n";
    }

    std::cout << "fields:\n";
    for (const auto& field : table.fields()) {
      std::cout << "  " << field.name() << " [" << field.unit() << "]\n";
    }

    if (!table.metadata().empty()) {
      std::cout << "metadata:\n";
      for (const auto& item : table.metadata()) {
        std::cout << "  " << item.first << ": " << item.second << '\n';
      }
    }
  } catch (const std::exception& error) {
    std::cerr << "gnuprop-table-info: " << error.what() << '\n';
    return 1;
  }
}

