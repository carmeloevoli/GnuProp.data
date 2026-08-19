#pragma once

#include "gnuprop/data/table.hpp"

#include <cstddef>
#include <filesystem>
#include <iosfwd>

namespace gnuprop::data {

struct BinaryReadLimits {
  std::size_t max_string_bytes = 1024 * 1024;
  std::size_t max_metadata_entries = 10000;
  std::size_t max_axes = 32;
  std::size_t max_fields = 10000;
  std::size_t max_axis_nodes = 100000000;
  std::size_t max_total_values = 1000000000;
};

// The stream functions never close the stream supplied by the caller.
void write_binary_table(std::ostream& output, const Table& table);
Table read_binary_table(std::istream& input,
                        const BinaryReadLimits& limits = {});

void write_binary_table(const std::filesystem::path& path, const Table& table);
Table read_binary_table(const std::filesystem::path& path,
                        const BinaryReadLimits& limits = {});

} // namespace gnuprop::data

