#pragma once

#include <cstddef>
#include <filesystem>
#include <vector>

namespace gnuprop::detail {

std::vector<std::vector<double>>
read_numeric_csv(const std::filesystem::path &path,
                 std::size_t expected_columns);

std::vector<std::vector<double>>
read_numeric_whitespace(const std::filesystem::path &path,
                        std::size_t expected_columns);

} // namespace gnuprop::detail
