#include "gnuprop/data/binary_table.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace gnuprop::data {
namespace {

constexpr std::array<std::uint8_t, 8> magic = {
    'G', 'N', 'U', 'P', 'R', 'O', 'P', 'D'};
constexpr std::uint16_t format_major = 1;
constexpr std::uint16_t format_minor = 1;
constexpr std::uint32_t checksum_flag = 1U;
constexpr std::uint32_t regular_axes_flag = 2U;
constexpr std::uint32_t supported_flags = checksum_flag | regular_axes_flag;
constexpr const char* scalar_transport_schema = "scalar-transport-table-v1";

static_assert(sizeof(double) == sizeof(std::uint64_t),
              "the binary table format requires 64-bit doubles");
static_assert(std::numeric_limits<double>::is_iec559,
              "the binary table format requires IEEE-754 doubles");

class Crc32 {
public:
  void update(const std::uint8_t* bytes, std::size_t count) noexcept {
    for (std::size_t index = 0; index < count; ++index) {
      state_ ^= bytes[index];
      for (unsigned bit = 0; bit < 8; ++bit) {
        const std::uint32_t mask =
            static_cast<std::uint32_t>(-(static_cast<std::int32_t>(state_ & 1U)));
        state_ = (state_ >> 1U) ^ (0xedb88320U & mask);
      }
    }
  }

  std::uint32_t value() const noexcept { return state_ ^ 0xffffffffU; }

private:
  std::uint32_t state_ = 0xffffffffU;
};

class Writer {
public:
  explicit Writer(std::ostream& output) : output_(output) {}

  void raw(const std::uint8_t* bytes, std::size_t count, bool checksum) {
    output_.write(reinterpret_cast<const char*>(bytes),
                  static_cast<std::streamsize>(count));
    if (!output_) {
      throw std::runtime_error("failed while writing binary table");
    }
    if (checksum) {
      crc_.update(bytes, count);
    }
  }

  void u8(std::uint8_t value, bool checksum = true) {
    raw(&value, 1, checksum);
  }

  void u16(std::uint16_t value, bool checksum = true) {
    std::array<std::uint8_t, 2> bytes{};
    for (std::size_t index = 0; index < bytes.size(); ++index) {
      bytes[index] = static_cast<std::uint8_t>(value >> (index * 8U));
    }
    raw(bytes.data(), bytes.size(), checksum);
  }

  void u32(std::uint32_t value, bool checksum = true) {
    std::array<std::uint8_t, 4> bytes{};
    for (std::size_t index = 0; index < bytes.size(); ++index) {
      bytes[index] = static_cast<std::uint8_t>(value >> (index * 8U));
    }
    raw(bytes.data(), bytes.size(), checksum);
  }

  void u64(std::uint64_t value, bool checksum = true) {
    std::array<std::uint8_t, 8> bytes{};
    for (std::size_t index = 0; index < bytes.size(); ++index) {
      bytes[index] = static_cast<std::uint8_t>(value >> (index * 8U));
    }
    raw(bytes.data(), bytes.size(), checksum);
  }

  void f64(double value) {
    std::uint64_t bits{};
    std::memcpy(&bits, &value, sizeof(bits));
    u64(bits);
  }

  void string(const std::string& value) {
    if (value.size() > std::numeric_limits<std::uint32_t>::max()) {
      throw std::length_error("string is too long for the binary table format");
    }
    u32(static_cast<std::uint32_t>(value.size()));
    raw(reinterpret_cast<const std::uint8_t*>(value.data()), value.size(), true);
  }

  std::uint32_t checksum() const noexcept { return crc_.value(); }

private:
  std::ostream& output_;
  Crc32 crc_;
};

class Reader {
public:
  explicit Reader(std::istream& input) : input_(input) {}

  void raw(std::uint8_t* bytes, std::size_t count, bool checksum) {
    input_.read(reinterpret_cast<char*>(bytes), static_cast<std::streamsize>(count));
    if (input_.gcount() != static_cast<std::streamsize>(count)) {
      throw std::runtime_error("unexpected end of binary table");
    }
    if (checksum) {
      crc_.update(bytes, count);
    }
  }

  std::uint8_t u8(bool checksum = true) {
    std::uint8_t value{};
    raw(&value, 1, checksum);
    return value;
  }

  std::uint16_t u16(bool checksum = true) {
    std::array<std::uint8_t, 2> bytes{};
    raw(bytes.data(), bytes.size(), checksum);
    std::uint16_t value{};
    for (std::size_t index = 0; index < bytes.size(); ++index) {
      value |= static_cast<std::uint16_t>(bytes[index]) << (index * 8U);
    }
    return value;
  }

  std::uint32_t u32(bool checksum = true) {
    std::array<std::uint8_t, 4> bytes{};
    raw(bytes.data(), bytes.size(), checksum);
    std::uint32_t value{};
    for (std::size_t index = 0; index < bytes.size(); ++index) {
      value |= static_cast<std::uint32_t>(bytes[index]) << (index * 8U);
    }
    return value;
  }

  std::uint64_t u64(bool checksum = true) {
    std::array<std::uint8_t, 8> bytes{};
    raw(bytes.data(), bytes.size(), checksum);
    std::uint64_t value{};
    for (std::size_t index = 0; index < bytes.size(); ++index) {
      value |= static_cast<std::uint64_t>(bytes[index]) << (index * 8U);
    }
    return value;
  }

  double f64() {
    const auto bits = u64();
    double value{};
    std::memcpy(&value, &bits, sizeof(value));
    return value;
  }

  std::string string(std::size_t maximum) {
    const auto size = static_cast<std::size_t>(u32());
    if (size > maximum) {
      throw std::runtime_error("binary table string exceeds configured read limit");
    }
    std::string result(size, '\0');
    raw(reinterpret_cast<std::uint8_t*>(result.data()), result.size(), true);
    return result;
  }

  std::uint32_t checksum() const noexcept { return crc_.value(); }
  std::istream& stream() noexcept { return input_; }

private:
  std::istream& input_;
  Crc32 crc_;
};

std::uint32_t checked_u32(std::size_t value, const char* description) {
  if (value > std::numeric_limits<std::uint32_t>::max()) {
    throw std::length_error(std::string(description) +
                            " exceeds the binary table format limit");
  }
  return static_cast<std::uint32_t>(value);
}

std::size_t checked_size(std::uint64_t value, const char* description) {
  if (value > std::numeric_limits<std::size_t>::max()) {
    throw std::runtime_error(std::string(description) +
                             " exceeds this platform's addressable size");
  }
  return static_cast<std::size_t>(value);
}

AxisScale decode_axis_scale(std::uint8_t encoded) {
  switch (encoded) {
  case 0:
    return AxisScale::linear;
  case 1:
    return AxisScale::logarithmic;
  default:
    throw std::runtime_error("binary table contains an unknown axis scale");
  }
}

std::uint8_t encode_axis_scale(AxisScale scale) {
  switch (scale) {
  case AxisScale::linear:
    return 0;
  case AxisScale::logarithmic:
    return 1;
  }
  throw std::logic_error("cannot encode an unknown axis scale");
}

double interpolation_coordinate(AxisScale scale, double value) {
  return scale == AxisScale::logarithmic ? std::log(value) : value;
}

struct RegularAxis {
  double minimum;
  double maximum;
  double step;
};

RegularAxis regular_axis(const Axis& axis) {
  if (axis.nodes().size() < 2) {
    throw std::invalid_argument(
        "compact regular-axis encoding requires at least two nodes");
  }
  const auto minimum = axis.nodes().front();
  const auto maximum = axis.nodes().back();
  const auto coordinate_minimum =
      interpolation_coordinate(axis.scale(), minimum);
  const auto coordinate_maximum =
      interpolation_coordinate(axis.scale(), maximum);
  const auto step =
      (coordinate_maximum - coordinate_minimum) /
      static_cast<double>(axis.nodes().size() - 1);
  const auto tolerance = 256.0 * std::numeric_limits<double>::epsilon();
  for (std::size_t index = 1; index + 1 < axis.nodes().size(); ++index) {
    const auto actual =
        interpolation_coordinate(axis.scale(), axis.nodes()[index]);
    const auto expected =
        coordinate_minimum + step * static_cast<double>(index);
    if (std::abs(actual - expected) >
        tolerance * std::max({1.0, std::abs(actual), std::abs(expected)})) {
      throw std::invalid_argument(
          "compact scalar tables require axes regular in their declared "
          "interpolation coordinates");
    }
  }
  return {minimum, maximum, step};
}

std::vector<double> reconstruct_regular_axis(AxisScale scale,
                                             std::size_t count,
                                             double minimum,
                                             double maximum,
                                             double step) {
  if (count < 2 || !std::isfinite(minimum) || !std::isfinite(maximum) ||
      !std::isfinite(step) || step <= 0.0 || maximum <= minimum ||
      (scale == AxisScale::logarithmic && minimum <= 0.0)) {
    throw std::runtime_error(
        "binary table contains an invalid regular-axis descriptor");
  }
  const auto coordinate_minimum = interpolation_coordinate(scale, minimum);
  const auto coordinate_maximum = interpolation_coordinate(scale, maximum);
  const auto expected_step =
      (coordinate_maximum - coordinate_minimum) /
      static_cast<double>(count - 1);
  const auto tolerance = 256.0 * std::numeric_limits<double>::epsilon();
  if (std::abs(step - expected_step) >
      tolerance * std::max({1.0, std::abs(step), std::abs(expected_step)})) {
    throw std::runtime_error(
        "binary table regular-axis step is inconsistent with its range");
  }

  std::vector<double> nodes;
  nodes.reserve(count);
  for (std::size_t index = 0; index < count; ++index) {
    const auto coordinate =
        coordinate_minimum + step * static_cast<double>(index);
    nodes.push_back(scale == AxisScale::logarithmic ? std::exp(coordinate)
                                                    : coordinate);
  }
  nodes.front() = minimum;
  nodes.back() = maximum;
  return nodes;
}

} // namespace

void write_binary_table(std::ostream& output, const Table& table) {
  const auto schema = table.metadata().find("schema");
  const auto compact_axes =
      schema != table.metadata().end() && schema->second == scalar_transport_schema;
  std::vector<RegularAxis> regular_axes;
  if (compact_axes) {
    if (table.fields().size() != 1 || table.fields()[0].name() != "value") {
      throw std::invalid_argument(
          "a compact scalar transport table must contain exactly one 'value' field");
    }
    regular_axes.reserve(table.axes().size());
    for (const auto& axis : table.axes()) {
      regular_axes.push_back(regular_axis(axis));
    }
  }

  Writer writer(output);
  writer.raw(magic.data(), magic.size(), false);
  writer.u16(format_major);
  writer.u16(compact_axes ? format_minor : 0U);
  writer.u32(checksum_flag | (compact_axes ? regular_axes_flag : 0U));
  writer.u32(checked_u32(table.metadata().size(), "metadata count"));
  writer.u32(checked_u32(table.axes().size(), "axis count"));
  writer.u32(checked_u32(table.fields().size(), "field count"));

  for (const auto& item : table.metadata()) {
    writer.string(item.first);
    writer.string(item.second);
  }
  for (std::size_t index = 0; index < table.axes().size(); ++index) {
    const auto& axis = table.axes()[index];
    writer.string(axis.name());
    writer.string(axis.unit());
    writer.u8(encode_axis_scale(axis.scale()));
    writer.u64(axis.nodes().size());
    if (compact_axes) {
      writer.f64(regular_axes[index].minimum);
      writer.f64(regular_axes[index].maximum);
      writer.f64(regular_axes[index].step);
    } else {
      for (const auto node : axis.nodes()) {
        writer.f64(node);
      }
    }
  }
  for (const auto& field : table.fields()) {
    writer.string(field.name());
    writer.string(field.unit());
    writer.u64(field.values().size());
    for (const auto value : field.values()) {
      writer.f64(value);
    }
  }

  writer.u32(writer.checksum(), false);
}

Table read_binary_table(std::istream& input, const BinaryReadLimits& limits) {
  Reader reader(input);
  std::array<std::uint8_t, magic.size()> input_magic{};
  reader.raw(input_magic.data(), input_magic.size(), false);
  if (input_magic != magic) {
    throw std::runtime_error("input is not a GnuProp.data binary table");
  }

  const auto major = reader.u16();
  const auto minor = reader.u16();
  if (major != format_major || minor > format_minor) {
    throw std::runtime_error("unsupported GnuProp.data table format version " +
                             std::to_string(major) + "." +
                             std::to_string(minor));
  }
  const auto flags = reader.u32();
  if ((flags & checksum_flag) == 0U || (flags & ~supported_flags) != 0U ||
      ((flags & regular_axes_flag) != 0U && minor < 1U)) {
    throw std::runtime_error("binary table uses unsupported format flags");
  }
  const auto compact_axes = (flags & regular_axes_flag) != 0U;

  const auto metadata_count = static_cast<std::size_t>(reader.u32());
  const auto axis_count = static_cast<std::size_t>(reader.u32());
  const auto field_count = static_cast<std::size_t>(reader.u32());
  if (metadata_count > limits.max_metadata_entries ||
      axis_count > limits.max_axes || field_count > limits.max_fields) {
    throw std::runtime_error("binary table structure exceeds configured read limits");
  }

  Table::Metadata metadata;
  for (std::size_t index = 0; index < metadata_count; ++index) {
    auto key = reader.string(limits.max_string_bytes);
    auto value = reader.string(limits.max_string_bytes);
    if (!metadata.emplace(std::move(key), std::move(value)).second) {
      throw std::runtime_error("binary table contains a duplicate metadata key");
    }
  }

  std::vector<Axis> axes;
  axes.reserve(axis_count);
  std::size_t expected_values = 1;
  for (std::size_t index = 0; index < axis_count; ++index) {
    auto name = reader.string(limits.max_string_bytes);
    auto unit = reader.string(limits.max_string_bytes);
    const auto scale = decode_axis_scale(reader.u8());
    const auto count = checked_size(reader.u64(), "axis node count");
    if (count > limits.max_axis_nodes) {
      throw std::runtime_error("axis node count exceeds configured read limit");
    }
    if (count != 0 &&
        expected_values > std::numeric_limits<std::size_t>::max() / count) {
      throw std::runtime_error("binary table shape exceeds addressable size");
    }
    expected_values *= count;

    std::vector<double> nodes;
    if (compact_axes) {
      const auto minimum = reader.f64();
      const auto maximum = reader.f64();
      const auto step = reader.f64();
      nodes = reconstruct_regular_axis(scale, count, minimum, maximum, step);
    } else {
      nodes.reserve(count);
      for (std::size_t node = 0; node < count; ++node) {
        nodes.push_back(reader.f64());
      }
    }
    axes.emplace_back(std::move(name), std::move(unit), scale,
                      std::move(nodes));
  }

  if (field_count != 0 &&
      expected_values > limits.max_total_values / field_count) {
    throw std::runtime_error("field values exceed configured read limit");
  }

  std::vector<Field> fields;
  fields.reserve(field_count);
  for (std::size_t index = 0; index < field_count; ++index) {
    auto name = reader.string(limits.max_string_bytes);
    auto unit = reader.string(limits.max_string_bytes);
    const auto count = checked_size(reader.u64(), "field value count");
    if (count != expected_values) {
      throw std::runtime_error("field value count does not match the table shape");
    }

    std::vector<double> values;
    values.reserve(count);
    for (std::size_t value = 0; value < count; ++value) {
      values.push_back(reader.f64());
    }
    fields.emplace_back(std::move(name), std::move(unit), std::move(values));
  }

  const auto computed_checksum = reader.checksum();
  const auto stored_checksum = reader.u32(false);
  if (computed_checksum != stored_checksum) {
    throw std::runtime_error("binary table checksum mismatch");
  }
  if (reader.stream().peek() != std::char_traits<char>::eof()) {
    throw std::runtime_error("binary table contains trailing data");
  }

  return Table(std::move(axes), std::move(fields), std::move(metadata));
}

void write_binary_table(const std::filesystem::path& path, const Table& table) {
  std::ofstream output(path, std::ios::binary | std::ios::trunc);
  if (!output) {
    throw std::runtime_error("cannot open '" + path.string() + "' for writing");
  }
  write_binary_table(output, table);
  output.close();
  if (!output) {
    throw std::runtime_error("failed to finalize '" + path.string() + "'");
  }
}

Table read_binary_table(const std::filesystem::path& path,
                        const BinaryReadLimits& limits) {
  std::ifstream input(path, std::ios::binary);
  if (!input) {
    throw std::runtime_error("cannot open '" + path.string() + "' for reading");
  }
  return read_binary_table(input, limits);
}

} // namespace gnuprop::data
