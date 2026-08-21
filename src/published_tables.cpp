#include "gnuprop/data/published_tables.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iterator>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace gnuprop::data {
namespace {

// ---------------------------------------------------------------------------
// what this module knows about the tables it packages
// ---------------------------------------------------------------------------

struct SchemaInfo {
  const char* schema;
};

constexpr std::array<SchemaInfo, 8> kSchemas = {{
    {"photopion-continuous-loss-v1"},
    {"proton-pair-production-continuous-loss-v1"},
    {"gamma-gamma-optical-depth-v2"},
    {"gamma-gamma-absorption-rate-v1"},
    {"photopion-secondary-production-rate-v1"},
    {"gamma-gamma-pair-production-rate-v1"},
    {"inverse-compton-absorption-rate-v1"},
    {"inverse-compton-secondary-production-rate-v1"},
}};

const SchemaInfo& find_schema(const std::string& schema) {
  for (const auto& known : kSchemas) {
    if (schema == known.schema) {
      return known;
    }
  }
  throw std::invalid_argument("no packaging rule for schema '" + schema + "'");
}

struct QuantityInfo {
  const char* source_schema;
  const char* source_prefix;
  const char* stem;
  const char* quantity_id;
  const char* description;
  const char* projectile;
  const char* secondary;
  const char* secondary_filename;
};

constexpr std::array<QuantityInfo, 11> kQuantities = {{
    {"photopion-continuous-loss-v1", "proton_beta",
     "photopion-continuous-loss", "photopion_fractional_energy_loss_rate",
     "proton photopion fractional energy-loss rate", "proton", "", ""},
    {"photopion-continuous-loss-v1", "neutron_beta",
     "photopion-continuous-loss", "photopion_fractional_energy_loss_rate",
     "neutron photopion fractional energy-loss rate", "neutron", "", ""},
    {"proton-pair-production-continuous-loss-v1", "proton_beta",
     "proton-pair-production-loss",
     "bethe_heitler_fractional_energy_loss_rate",
     "proton Bethe-Heitler fractional energy-loss rate", "proton", "", ""},
    {"gamma-gamma-optical-depth-v2", "tau", "gamma-gamma-optical-depth",
     "gamma_gamma_optical_depth",
     "line-of-sight gamma-gamma pair-production optical depth", "gamma", "",
     ""},
    {"gamma-gamma-absorption-rate-v1", "gamma_absorption_rate",
     "gamma-gamma-absorption-rate", "gamma_gamma_absorption_rate",
     "local gamma-gamma pair-production absorption rate", "gamma", "", ""},
    {"photopion-secondary-production-rate-v1", "gamma_rate",
     "photopion-secondary-production", "photopion_secondary_production_rate",
     "inclusive photopion gamma production rate", "proton", "gamma", "gamma"},
    {"photopion-secondary-production-rate-v1", "neutrino_rate",
     "photopion-secondary-production", "photopion_secondary_production_rate",
     "inclusive photopion flavour-summed neutrino production rate", "proton",
     "all_neutrinos", "all-neutrinos"},
    {"gamma-gamma-pair-production-rate-v1", "electron_positron_rate",
     "gamma-gamma-pair-production", "gamma_gamma_pair_production_rate",
     "inclusive gamma-gamma electron plus positron production rate", "gamma",
     "electron_positron", "electron-positron"},
    {"inverse-compton-absorption-rate-v1", "lepton_absorption_rate",
     "inverse-compton-absorption-rate", "inverse_compton_absorption_rate",
     "local electron or positron inverse-Compton scattering absorption rate",
     "electron_positron", "", ""},
    {"inverse-compton-secondary-production-rate-v1", "gamma_rate",
     "inverse-compton-secondary-production",
     "inverse_compton_secondary_production_rate",
     "inverse-Compton scattered-photon production rate", "electron_positron",
     "gamma", "gamma"},
    {"inverse-compton-secondary-production-rate-v1", "lepton_rate",
     "inverse-compton-secondary-production",
     "inverse_compton_secondary_production_rate",
     "inverse-Compton scattered-lepton redistribution rate",
     "electron_positron", "electron_positron", "electron-positron"},
}};

const QuantityInfo& find_quantity(const std::string& source_schema,
                                  const std::string& source_prefix) {
  for (const auto& known : kQuantities) {
    if (source_schema == known.source_schema &&
        source_prefix == known.source_prefix) {
      return known;
    }
  }
  throw std::invalid_argument("no scalar packaging rule for field prefix '" +
                              source_prefix + "' in schema '" + source_schema +
                              "'");
}

std::string identity_filename(const QuantityInfo& quantity) {
  auto result = std::string(quantity.projectile) == "electron_positron"
                    ? std::string("electron-positron")
                    : std::string(quantity.projectile);
  if (*quantity.secondary != '\0') {
    result += "_to_";
    result += quantity.secondary_filename;
  }
  return result;
}

enum class BackgroundKind { ebl, radio };

// The published label of a non-CMB photon field, as it appears in a file name.
struct BackgroundLabel {
  const char* token;
  const char* label;
  const char* description;
  BackgroundKind kind;
};

constexpr std::array<BackgroundLabel, 3> kBackgroundLabels = {{
    {"dominguez2011", "Dominguez2011", "Dominguez et al. 2011 fiducial EBL",
     BackgroundKind::ebl},
    {"saldana2021", "Saldana2021", "Saldana-Lopez et al. 2021 fiducial EBL",
     BackgroundKind::ebl},
    {"nitu2021", "Nitu2021", "Nitu et al. 2021 universal radio background",
     BackgroundKind::radio},
}};

const BackgroundLabel& find_background_label(const std::string& token) {
  for (const auto& known : kBackgroundLabels) {
    if (token == known.token || token == known.label) {
      return known;
    }
  }
  throw std::invalid_argument("unknown photon-field model '" + token + "'");
}

const BackgroundLabel& find_ebl_label(const std::string& token) {
  const auto& result = find_background_label(token);
  if (result.kind != BackgroundKind::ebl) {
    throw std::invalid_argument("photon-field model '" + token +
                                "' is not an EBL model");
  }
  return result;
}

bool label_contains(const std::string& label, const std::string& component) {
  std::size_t start = 0;
  while (start <= label.size()) {
    const auto end = label.find('_', start);
    const auto length = end == std::string::npos ? label.size() - start
                                                 : end - start;
    if (label.compare(start, length, component) == 0) {
      return true;
    }
    if (end == std::string::npos) {
      break;
    }
    start = end + 1;
  }
  return false;
}

bool is_sum(const std::string& label) {
  return label.find('_') != std::string::npos;
}

bool contains_kind(const std::string& label, BackgroundKind kind) {
  return std::any_of(
      kBackgroundLabels.begin(), kBackgroundLabels.end(),
      [&label, kind](const BackgroundLabel& background) {
        return background.kind == kind &&
               label_contains(label, background.label);
      });
}

// ---------------------------------------------------------------------------
// splitting
// ---------------------------------------------------------------------------

// A field name is <quantity>_<component>; the component is the trailing token.
std::pair<std::string, std::string> split_field_name(const std::string& name) {
  const auto separator = name.rfind('_');
  if (separator == std::string::npos || separator + 1 == name.size()) {
    throw std::invalid_argument("field '" + name +
                                "' does not end in a photon-field component");
  }
  return {name.substr(0, separator), name.substr(separator + 1)};
}

std::string metadata_value(const Table& table, const std::string& key) {
  const auto entry = table.metadata().find(key);
  return entry == table.metadata().end() ? std::string() : entry->second;
}

// Resolve the component token of a master field into a published label. The
// photopion schema names its single EBL component 'ebl' and its sum 'total',
// and records the model in its metadata; the other schemas name every component
// after its model and have no precomputed sum.
std::string label_for_component(const std::string& component,
                                const std::string& ebl_model,
                                const std::string& schema) {
  if (component == "cmb") {
    return "CMB";
  }
  if (component == "ebl" || component == "total") {
    if (ebl_model.empty()) {
      throw std::invalid_argument("a '" + schema + "' table with a '" +
                                  component +
                                  "' component must record its ebl_model in "
                                  "the metadata");
    }
    const auto& ebl = find_ebl_label(ebl_model);
    return component == "ebl" ? std::string(ebl.label)
                              : "CMB_" + std::string(ebl.label);
  }
  return find_background_label(component).label;
}

std::string describe_label(const std::string& label) {
  if (label == "CMB") {
    return "CMB only (Fixsen 2009 blackbody)";
  }

  std::string result;
  std::size_t component_count = 0;
  if (label_contains(label, "CMB")) {
    result = "CMB";
    ++component_count;
  }
  for (const auto& background : kBackgroundLabels) {
    if (label_contains(label, background.label)) {
      if (!result.empty()) {
        result += " + ";
      }
      result += background.description;
      ++component_count;
    }
  }
  if (component_count == 0) {
    return label;
  }
  return result + (component_count > 1 ? " (summed)" : " only");
}

// Drop the provenance of the photon fields this table does not hold. A CMB-only
// table that still advertised an EBL source, or a Dominguez table still naming
// Saldana-Lopez, would invite exactly the mistake the split is meant to prevent.
void prune_metadata(Table::Metadata& metadata, const std::string& label) {
  const auto erase_prefix = [&metadata](const std::string& prefix) {
    for (auto entry = metadata.begin(); entry != metadata.end();) {
      entry = entry->first.rfind(prefix, 0) == 0 ? metadata.erase(entry)
                                                 : std::next(entry);
    }
  };

  for (const auto& background : kBackgroundLabels) {
    if (!label_contains(label, background.label)) {
      erase_prefix(std::string(background.token) + "_");
    }
  }
  if (!label_contains(label, "CMB")) {
    metadata.erase("cmb_source");
    metadata.erase("cmb_numerical_support");
  }
  if (!contains_kind(label, BackgroundKind::ebl)) {
    // the photopion schema names its single EBL component generically
    metadata.erase("ebl_model");
    metadata.erase("ebl_source");
    metadata.erase("ebl_density_convention");
  }
}

struct Variant {
  std::string label;
  std::vector<Field> fields;
};

// Group the master's fields by photon-field component, preserving order.
std::vector<Variant> group_by_component(const Table& master,
                                        const std::string& schema) {
  const auto ebl_model = metadata_value(master, "ebl_model");
  std::vector<Variant> variants;
  std::map<std::string, std::size_t> seen;

  for (const auto& field : master.fields()) {
    const auto [quantity, component] = split_field_name(field.name());
    const auto label = label_for_component(component, ebl_model, schema);
    const auto entry = seen.find(label);
    if (entry == seen.end()) {
      seen.emplace(label, variants.size());
      variants.push_back({label, {field}});
    } else {
      variants[entry->second].fields.push_back(field);
    }
  }
  return variants;
}

const Variant* find_variant(const std::vector<Variant>& variants,
                            const std::string& label) {
  const auto found = std::find_if(
      variants.begin(), variants.end(), [&label](const Variant& variant) {
        return variant.label == label;
      });
  return found == variants.end() ? nullptr : &*found;
}

void add_sum(std::vector<Variant>& variants, const std::string& label,
             const std::vector<std::string>& component_labels) {
  if (find_variant(variants, label) != nullptr) {
    return;
  }

  std::vector<const Variant*> components;
  components.reserve(component_labels.size());
  for (const auto& component_label : component_labels) {
    const auto* component = find_variant(variants, component_label);
    if (component == nullptr) {
      return;
    }
    components.push_back(component);
  }
  if (components.empty()) {
    return;
  }

  const auto field_count = components.front()->fields.size();
  Variant summed{label, {}};
  summed.fields.reserve(field_count);
  for (std::size_t field = 0; field < field_count; ++field) {
    const auto& reference = components.front()->fields[field];
    std::vector<double> values(reference.values().size(), 0.0);
    const auto [quantity, reference_component] =
        split_field_name(reference.name());
    static_cast<void>(reference_component);
    for (const auto* source : components) {
      if (source->fields.size() != field_count ||
          source->fields[field].unit() != reference.unit() ||
          source->fields[field].values().size() != values.size() ||
          split_field_name(source->fields[field].name()).first != quantity) {
        throw std::invalid_argument(
            "photon-field components do not have matching quantity fields");
      }
      for (std::size_t cell = 0; cell < values.size(); ++cell) {
        values[cell] += source->fields[field].values()[cell];
      }
    }
    summed.fields.emplace_back(quantity + "_total", reference.unit(),
                               std::move(values));
  }
  variants.push_back(std::move(summed));
}

// Add ready-to-use sums without ever combining the alternative EBL models.
void add_summed_variants(std::vector<Variant>& variants) {
  if (find_variant(variants, "CMB") == nullptr) {
    return;
  }
  for (const auto& background : kBackgroundLabels) {
    add_sum(variants, "CMB_" + std::string(background.label),
            {"CMB", background.label});
  }
  for (const auto& ebl : kBackgroundLabels) {
    if (ebl.kind != BackgroundKind::ebl) {
      continue;
    }
    for (const auto& radio : kBackgroundLabels) {
      if (radio.kind == BackgroundKind::radio) {
        add_sum(variants,
                "CMB_" + std::string(ebl.label) + "_" + radio.label,
                {"CMB", ebl.label, radio.label});
      }
    }
  }
}

std::string combination_instruction(const std::string& label) {
  if (!is_sum(label)) {
    return "this table contains one photon-field component; add every selected "
           "independent component exactly once, and never add two alternative "
           "EBL models";
  }
  const auto has_ebl = contains_kind(label, BackgroundKind::ebl);
  const auto has_radio = contains_kind(label, BackgroundKind::radio);
  if (has_ebl && has_radio) {
    return "this table is already the CMB + EBL + radio sum; do not add any "
           "of these components again";
  }
  if (has_ebl) {
    return "this table is already the CMB + EBL sum; do not add either "
           "component again; an independent radio component may be added once";
  }
  if (has_radio) {
    return "this table is already the CMB + radio sum; do not add either "
           "component again; add exactly one selected EBL model if required";
  }
  return "this table already contains the summed target components named in "
         "target_photon_field";
}

// ---------------------------------------------------------------------------
// rendering
// ---------------------------------------------------------------------------

std::string format_number(double value) {
  std::ostringstream stream;
  stream << std::setprecision(6) << value;
  return stream.str();
}

std::string axis_scale_name(AxisScale scale) {
  return scale == AxisScale::logarithmic ? "logarithmic" : "linear";
}

std::string shape_text(const Table& table) {
  std::string text;
  for (const auto& axis : table.axes()) {
    if (!text.empty()) {
      text += " x ";
    }
    text += std::to_string(axis.nodes().size());
  }
  return text;
}

double axis_step(const Axis& axis) {
  const auto transform = [&axis](double value) {
    return axis.scale() == AxisScale::logarithmic ? std::log(value) : value;
  };
  return (transform(axis.nodes().back()) - transform(axis.nodes().front())) /
         static_cast<double>(axis.nodes().size() - 1);
}

} // namespace

std::vector<PublishedTable> publish_tables(const Table& master,
                                           const std::string& source_name) {
  const auto schema_id = metadata_value(master, "schema");
  static_cast<void>(find_schema(schema_id));

  auto variants = group_by_component(master, schema_id);
  add_summed_variants(variants);

  std::vector<PublishedTable> published;
  std::size_t field_count = 0;
  for (const auto& variant : variants) {
    field_count += variant.fields.size();
  }
  published.reserve(field_count);
  for (auto& variant : variants) {
    for (auto& field : variant.fields) {
      const auto [prefix, component] = split_field_name(field.name());
      static_cast<void>(component);
      const auto& quantity = find_quantity(schema_id, prefix);

      auto metadata = master.metadata();
      metadata["source_schema"] = schema_id;
      metadata["schema"] = "scalar-transport-table-v1";
      metadata["quantity_id"] = quantity.quantity_id;
      metadata["quantity"] = quantity.description;
      metadata["projectile"] = quantity.projectile;
      metadata["target_photon_field"] = variant.label;
      metadata["radiation_field"] = variant.label;
      metadata["radiation_field_description"] = describe_label(variant.label);
      metadata["source_table"] = source_name;
      metadata["source_field"] = field.name();
      metadata["value_interpolation"] = "hybrid-log-linear";
      metadata["axis_encoding"] =
          "regular: minimum, maximum, node count, and step in the declared "
          "interpolation coordinate";
      if (*quantity.secondary != '\0') {
        metadata["secondary"] = quantity.secondary;
      } else {
        metadata.erase("secondary");
      }
      metadata["combination"] = combination_instruction(variant.label);
      prune_metadata(metadata, variant.label);

      std::vector<double> values = field.values();
      const auto stem = std::string(quantity.stem) + "_" +
                        identity_filename(quantity) + "_" + variant.label;
      published.push_back(
          {stem, variant.label, describe_label(variant.label),
           quantity.description, quantity.quantity_id, quantity.projectile,
           quantity.secondary,
           Table(master.axes(),
                 {Field("value", field.unit(), std::move(values))},
                 std::move(metadata))});
    }
  }
  return published;
}

std::string describe_published_table(const PublishedTable& published,
                                     std::uintmax_t byte_count) {
  const auto& table = published.table;
  const auto name = published.stem + ".gpd";
  std::ostringstream stream;

  stream << name << "\n"
         << std::string(name.size(), '=') << "\n\n"
         << "quantity        : " << published.quantity << "\n"
         << "projectile      : " << published.projectile << "\n";
  if (!published.secondary.empty()) {
    stream << "secondary       : " << published.secondary << "\n";
  }
  stream
         << "radiation field : " << published.description << "\n"
         << "schema          : " << metadata_value(table, "schema") << "\n"
         << "source table    : " << metadata_value(table, "source_table")
         << "\n"
         << "size            : " << byte_count << " bytes, "
         << table.cell_count() << " cells per field\n\n";

  stream << "Axes\n----\n"
         << "Only the scalar field is stored in the payload. Every regular "
            "axis is reconstructed from this header; the last axis varies "
            "fastest.\n\n";
  for (std::size_t index = 0; index < table.axes().size(); ++index) {
    const auto& axis = table.axes()[index];
    stream << "  " << index + 1 << ". " << axis.name() << " [" << axis.unit()
           << "]\n"
           << "     " << axis.nodes().size() << " nodes, "
           << axis_scale_name(axis.scale()) << ", "
           << format_number(axis.nodes().front()) << " .. "
           << format_number(axis.nodes().back()) << ", step "
           << format_number(axis_step(axis))
           << (axis.scale() == AxisScale::logarithmic ? " in ln(axis)\n"
                                                       : "\n");
  }

  stream << "\nLogical columns\n---------------\n  ";
  for (const auto& axis : table.axes()) {
    stream << axis.name() << "  ";
  }
  stream << "value\n";

  stream << "\nFields\n------\n";
  for (const auto& field : table.fields()) {
    auto minimum = field.values().empty() ? 0.0 : field.values().front();
    auto maximum = minimum;
    auto smallest_positive = 0.0;
    std::size_t zeros = 0;
    for (const auto value : field.values()) {
      minimum = std::min(minimum, value);
      maximum = std::max(maximum, value);
      if (value > 0.0 &&
          (smallest_positive == 0.0 || value < smallest_positive)) {
        smallest_positive = value;
      }
      if (value == 0.0) {
        ++zeros;
      }
    }
    stream << "  " << field.name() << " [" << field.unit() << "]\n"
           << "     range " << format_number(minimum) << " .. "
           << format_number(maximum);
    if (zeros != 0) {
      stream << ", " << zeros << " exact zeros below threshold, "
             << "smallest positive " << format_number(smallest_positive);
    }
    stream << "\n";
  }

  stream << "\nMetadata\n--------\n";
  for (const auto& [key, value] : table.metadata()) {
    stream << "  " << key << ": " << value << "\n";
  }
  return stream.str();
}

std::string describe_published_directory(
    const std::vector<PublishedTable>& published,
    const std::vector<std::uintmax_t>& byte_counts) {
  if (published.size() != byte_counts.size()) {
    throw std::invalid_argument(
        "every published table needs exactly one byte count");
  }
  std::ostringstream stream;
  stream << "# GnuProp.data official tables\n\n"
         << "One scalar quantity per projectile, secondary (when present), "
            "and radiation field. The file name states\n"
         << "the radiation field: `_CMB` for the microwave background alone,\n"
         << "`_<EblModel>` for that extragalactic background light alone, and\n"
         << "`_Nitu2021` for the radio background. Electromagnetic tables with\n"
         << "that component also provide `_CMB_<EblModel>_Nitu2021` for the complete\n"
         << "summed target. **The\n"
         << "two EBL models are alternatives and are never summed with each other.**\n\n"
         << "Only the scalar field is stored. Regular axes are reconstructed "
            "from minimum, maximum, node count, and coordinate step in the "
            "binary header. Every table has a `.txt` sidecar of the same name "
            "giving its axes, units, node counts, value ranges and provenance\n"
         << "metadata. The binary envelope is specified in\n"
         << "`docs/binary-format.md`.\n\n"
         << "| file | quantity | projectile/secondary | radiation field | grid | bytes |\n"
         << "| --- | --- | --- | --- | --- | --- |\n";
  for (std::size_t index = 0; index < published.size(); ++index) {
    stream << "| `" << published[index].stem << ".gpd` | "
           << published[index].quantity << " | "
           << published[index].projectile;
    if (!published[index].secondary.empty()) {
      stream << " -> " << published[index].secondary;
    }
    stream << " | "
           << published[index].description << " | "
           << shape_text(published[index].table) << " | " << byte_counts[index]
           << " |\n";
  }
  return stream.str();
}

} // namespace gnuprop::data
