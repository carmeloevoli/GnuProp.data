#include "text_input.hpp"

#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace gnuprop::detail {
namespace {

std::string trim(std::string value) {
  const auto first = value.find_first_not_of(" \t\r\n");
  if (first == std::string::npos) {
    return {};
  }
  const auto last = value.find_last_not_of(" \t\r\n");
  return value.substr(first, last - first + 1);
}

} // namespace

std::vector<std::vector<double>>
read_numeric_csv(const std::filesystem::path &path,
                 std::size_t expected_columns) {
  std::ifstream input(path);
  if (!input) {
    throw std::runtime_error("cannot open data file '" + path.string() + "'");
  }

  std::vector<std::vector<double>> rows;
  std::string line;
  std::size_t line_number = 0;
  while (std::getline(input, line)) {
    ++line_number;
    const auto stripped = trim(line);
    if (stripped.empty() || stripped.front() == '#') {
      continue;
    }

    std::istringstream stream(stripped);
    std::vector<double> row;
    std::string token;
    while (std::getline(stream, token, ',')) {
      token = trim(std::move(token));
      std::size_t parsed = 0;
      double value{};
      try {
        value = std::stod(token, &parsed);
      } catch (const std::exception &) {
        throw std::runtime_error("invalid number in '" + path.string() +
                                 "' at line " + std::to_string(line_number));
      }
      if (parsed != token.size() || !std::isfinite(value)) {
        throw std::runtime_error("invalid number in '" + path.string() +
                                 "' at line " + std::to_string(line_number));
      }
      row.push_back(value);
    }
    if (row.size() != expected_columns) {
      throw std::runtime_error("expected " + std::to_string(expected_columns) +
                               " columns in '" + path.string() + "' at line " +
                               std::to_string(line_number));
    }
    rows.push_back(std::move(row));
  }

  if (!input.eof()) {
    throw std::runtime_error("failed while reading data file '" +
                             path.string() + "'");
  }
  if (rows.empty()) {
    throw std::runtime_error("data file '" + path.string() + "' has no rows");
  }
  return rows;
}

std::vector<std::vector<double>>
read_numeric_whitespace(const std::filesystem::path &path,
                        std::size_t expected_columns) {
  std::ifstream input(path);
  if (!input) {
    throw std::runtime_error("cannot open data file '" + path.string() + "'");
  }

  std::vector<std::vector<double>> rows;
  std::string line;
  std::size_t line_number = 0;
  while (std::getline(input, line)) {
    ++line_number;
    const auto stripped = trim(line);
    if (stripped.empty() || stripped.front() == '#') {
      continue;
    }

    std::istringstream stream(stripped);
    std::vector<double> row;
    double value{};
    while (stream >> value) {
      if (!std::isfinite(value)) {
        throw std::runtime_error("invalid number in '" + path.string() +
                                 "' at line " + std::to_string(line_number));
      }
      row.push_back(value);
    }
    if (!stream.eof()) {
      throw std::runtime_error("invalid number in '" + path.string() +
                               "' at line " + std::to_string(line_number));
    }
    if (row.size() != expected_columns) {
      throw std::runtime_error("expected " + std::to_string(expected_columns) +
                               " columns in '" + path.string() + "' at line " +
                               std::to_string(line_number));
    }
    rows.push_back(std::move(row));
  }

  if (!input.eof()) {
    throw std::runtime_error("failed while reading data file '" +
                             path.string() + "'");
  }
  if (rows.empty()) {
    throw std::runtime_error("data file '" + path.string() + "' has no rows");
  }
  return rows;
}

} // namespace gnuprop::detail
