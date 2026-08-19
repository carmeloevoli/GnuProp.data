#pragma once

#include <cstddef>
#include <map>
#include <string>
#include <vector>

namespace gnuprop::data {

enum class AxisScale {
  linear,
  logarithmic,
};

class Axis {
public:
  Axis(std::string name, std::string unit, AxisScale scale,
       std::vector<double> nodes);

  const std::string& name() const noexcept { return name_; }
  const std::string& unit() const noexcept { return unit_; }
  AxisScale scale() const noexcept { return scale_; }
  const std::vector<double>& nodes() const noexcept { return nodes_; }

private:
  std::string name_;
  std::string unit_;
  AxisScale scale_;
  std::vector<double> nodes_;
};

class Field {
public:
  Field(std::string name, std::string unit, std::vector<double> values);

  const std::string& name() const noexcept { return name_; }
  const std::string& unit() const noexcept { return unit_; }
  const std::vector<double>& values() const noexcept { return values_; }

private:
  std::string name_;
  std::string unit_;
  std::vector<double> values_;
};

// A dense, rectangular table. The last axis varies fastest in each field.
class Table {
public:
  using Metadata = std::map<std::string, std::string>;

  Table(std::vector<Axis> axes, std::vector<Field> fields,
        Metadata metadata = {});

  const std::vector<Axis>& axes() const noexcept { return axes_; }
  const std::vector<Field>& fields() const noexcept { return fields_; }
  const Metadata& metadata() const noexcept { return metadata_; }

  std::size_t cell_count() const noexcept { return cell_count_; }
  std::vector<std::size_t> shape() const;
  std::size_t flat_index(const std::vector<std::size_t>& indices) const;
  double at(std::size_t field, const std::vector<std::size_t>& indices) const;

private:
  std::vector<Axis> axes_;
  std::vector<Field> fields_;
  Metadata metadata_;
  std::size_t cell_count_{};
};

} // namespace gnuprop::data

