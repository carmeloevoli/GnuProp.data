#include "gnuprop/data/table.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <unordered_set>
#include <utility>

namespace gnuprop::data {
namespace {

void require_name_and_unit(const std::string& kind, const std::string& name,
                           const std::string& unit) {
  if (name.empty()) {
    throw std::invalid_argument(kind + " name cannot be empty");
  }
  if (unit.empty()) {
    throw std::invalid_argument(kind + " unit cannot be empty; use '1' for a dimensionless quantity");
  }
}

void require_finite(const std::vector<double>& values, const std::string& what) {
  const auto invalid = std::find_if(values.begin(), values.end(), [](double value) {
    return !std::isfinite(value);
  });
  if (invalid != values.end()) {
    throw std::invalid_argument(what + " contains a non-finite value");
  }
}

} // namespace

Axis::Axis(std::string name, std::string unit, AxisScale scale,
           std::vector<double> nodes)
    : name_(std::move(name)), unit_(std::move(unit)), scale_(scale),
      nodes_(std::move(nodes)) {
  require_name_and_unit("axis", name_, unit_);
  if (nodes_.empty()) {
    throw std::invalid_argument("axis '" + name_ + "' has no nodes");
  }
  require_finite(nodes_, "axis '" + name_ + "'");
  if (!std::is_sorted(nodes_.begin(), nodes_.end(), std::less<double>{}) ||
      std::adjacent_find(nodes_.begin(), nodes_.end()) != nodes_.end()) {
    throw std::invalid_argument("axis '" + name_ + "' must be strictly increasing");
  }
  if (scale_ == AxisScale::logarithmic && nodes_.front() <= 0.0) {
    throw std::invalid_argument("logarithmic axis '" + name_ + "' requires positive nodes");
  }
}

Field::Field(std::string name, std::string unit, std::vector<double> values)
    : name_(std::move(name)), unit_(std::move(unit)),
      values_(std::move(values)) {
  require_name_and_unit("field", name_, unit_);
  require_finite(values_, "field '" + name_ + "'");
}

Table::Table(std::vector<Axis> axes, std::vector<Field> fields,
             Metadata metadata)
    : axes_(std::move(axes)), fields_(std::move(fields)),
      metadata_(std::move(metadata)), cell_count_(1) {
  if (axes_.empty()) {
    throw std::invalid_argument("a table requires at least one axis");
  }
  if (fields_.empty()) {
    throw std::invalid_argument("a table requires at least one field");
  }

  std::unordered_set<std::string> names;
  for (const auto& axis : axes_) {
    if (!names.insert(axis.name()).second) {
      throw std::invalid_argument("duplicate table component name '" + axis.name() + "'");
    }
    const auto node_count = axis.nodes().size();
    if (cell_count_ > std::numeric_limits<std::size_t>::max() / node_count) {
      throw std::overflow_error("table shape exceeds addressable size");
    }
    cell_count_ *= node_count;
  }

  for (const auto& field : fields_) {
    if (!names.insert(field.name()).second) {
      throw std::invalid_argument("duplicate table component name '" + field.name() + "'");
    }
    if (field.values().size() != cell_count_) {
      throw std::invalid_argument("field '" + field.name() + "' has " +
                                  std::to_string(field.values().size()) +
                                  " values, expected " +
                                  std::to_string(cell_count_));
    }
  }

  for (const auto& item : metadata_) {
    if (item.first.empty()) {
      throw std::invalid_argument("metadata keys cannot be empty");
    }
  }
}

std::vector<std::size_t> Table::shape() const {
  std::vector<std::size_t> result;
  result.reserve(axes_.size());
  for (const auto& axis : axes_) {
    result.push_back(axis.nodes().size());
  }
  return result;
}

std::size_t Table::flat_index(const std::vector<std::size_t>& indices) const {
  if (indices.size() != axes_.size()) {
    throw std::out_of_range("table index rank does not match the table rank");
  }

  std::size_t result = 0;
  for (std::size_t dimension = 0; dimension < axes_.size(); ++dimension) {
    const auto extent = axes_[dimension].nodes().size();
    if (indices[dimension] >= extent) {
      throw std::out_of_range("table index is outside axis '" +
                              axes_[dimension].name() + "'");
    }
    result = result * extent + indices[dimension];
  }
  return result;
}

double Table::at(std::size_t field,
                 const std::vector<std::size_t>& indices) const {
  if (field >= fields_.size()) {
    throw std::out_of_range("table field index is out of range");
  }
  return fields_[field].values()[flat_index(indices)];
}

} // namespace gnuprop::data
