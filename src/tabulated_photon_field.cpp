#include "gnuprop/physics/tabulated_photon_field.hpp"

#include "text_input.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace gnuprop::physics {
namespace {

constexpr double inverse_cubic_metre_to_inverse_cubic_centimetre = 1.0e-6;

struct Bracket {
  std::size_t lower;
  double fraction;
};

Bracket bracket(double value, const std::vector<double> &nodes) {
  if (nodes.size() == 1) {
    return {0, 0.0};
  }
  if (value == nodes.back()) {
    return {nodes.size() - 2, 1.0};
  }
  const auto upper = std::upper_bound(nodes.begin(), nodes.end(), value);
  const auto lower = static_cast<std::size_t>(upper - nodes.begin() - 1);
  return {lower, (value - nodes[lower]) / (nodes[lower + 1] - nodes[lower])};
}

double mix(double lower, double upper, double fraction) {
  return lower + fraction * (upper - lower);
}

bool close(double left, double right) {
  return std::abs(left - right) <=
         1.0e-12 * std::max({1.0, std::abs(left), std::abs(right)});
}

double power_law_segment_integral(double lower_energy, double first_energy,
                                  double last_energy, double first_density,
                                  double last_density) {
  const auto log_ratio = std::log(last_energy / first_energy);
  const auto power = std::log(last_density / first_density) / log_ratio;
  const auto exponent = power - 1.0;
  const auto lower_ratio = lower_energy / first_energy;
  const auto last_ratio = last_energy / first_energy;
  if (std::abs(exponent) < 1.0e-10) {
    return first_density / first_energy * std::log(last_energy / lower_energy);
  }
  return first_density / first_energy *
         (std::pow(last_ratio, exponent) - std::pow(lower_ratio, exponent)) /
         exponent;
}

} // namespace

TabulatedPhotonField::TabulatedPhotonField(std::string id,
                                           const std::filesystem::path &path)
    : id_(std::move(id)) {
  if (id_.empty()) {
    throw std::invalid_argument("tabulated photon-field id cannot be empty");
  }

  const auto rows = detail::read_numeric_csv(path, 4);
  double current_redshift = std::numeric_limits<double>::quiet_NaN();
  std::size_t energy_index = 0;
  std::size_t expected_energy_count = 0;

  for (const auto &row : rows) {
    const auto redshift = row[0];
    const auto energy = row[1];
    const auto density =
        row[2] * inverse_cubic_metre_to_inverse_cubic_centimetre;
    const auto integral =
        row[3] * inverse_cubic_metre_to_inverse_cubic_centimetre;
    if (redshift < 0.0 || energy <= 0.0 || density < 0.0 || integral < 0.0) {
      throw std::runtime_error("invalid physical value in photon-field file '" +
                               path.string() + "'");
    }

    if (redshifts_.empty() || redshift != current_redshift) {
      if (!redshifts_.empty() && energy_index != expected_energy_count) {
        throw std::runtime_error(
            "inconsistent energy-grid size in photon-field file '" +
            path.string() + "'");
      }
      if (!redshifts_.empty() && redshift <= redshifts_.back()) {
        throw std::runtime_error("redshifts are not strictly increasing in '" +
                                 path.string() + "'");
      }
      current_redshift = redshift;
      redshifts_.push_back(redshift);
      energy_index = 0;
    }

    if (redshifts_.size() == 1) {
      if (!photon_energies_eV_.empty() &&
          energy <= photon_energies_eV_.back()) {
        throw std::runtime_error(
            "photon energies are not strictly increasing in '" + path.string() +
            "'");
      }
      photon_energies_eV_.push_back(energy);
      expected_energy_count = photon_energies_eV_.size();
    } else {
      if (energy_index >= photon_energies_eV_.size() ||
          !close(energy, photon_energies_eV_[energy_index])) {
        throw std::runtime_error(
            "redshift slices use different energy grids in '" + path.string() +
            "'");
      }
    }

    density_cm3_eV_.push_back(density);
    integral_cm3_eV2_.push_back(integral);
    ++energy_index;
  }

  if (energy_index != expected_energy_count || photon_energies_eV_.size() < 2) {
    throw std::runtime_error("incomplete photon-field grid in '" +
                             path.string() + "'");
  }
  if (density_cm3_eV_.size() !=
      redshifts_.size() * photon_energies_eV_.size()) {
    throw std::runtime_error("non-rectangular photon-field grid in '" +
                             path.string() + "'");
  }

  log_photon_energies_eV_.reserve(photon_energies_eV_.size());
  for (const auto energy : photon_energies_eV_) {
    log_photon_energies_eV_.push_back(std::log(energy));
  }

  for (std::size_t z = 0; z < redshifts_.size(); ++z) {
    for (std::size_t e = 1; e < photon_energies_eV_.size(); ++e) {
      const auto previous = integral_cm3_eV2_[offset(z, e - 1)];
      const auto current = integral_cm3_eV2_[offset(z, e)];
      if (current > previous) {
        throw std::runtime_error(
            "integrated photon density is not monotonic in '" + path.string() +
            "'");
      }
    }
  }
}

std::size_t
TabulatedPhotonField::offset(std::size_t redshift_index,
                             std::size_t energy_index) const noexcept {
  return redshift_index * photon_energies_eV_.size() + energy_index;
}

void TabulatedPhotonField::require_supported_redshift(double redshift) const {
  if (!std::isfinite(redshift) || redshift < redshifts_.front() ||
      redshift > redshifts_.back()) {
    throw std::out_of_range("redshift is outside photon field '" + id_ +
                            "' domain [" + std::to_string(redshifts_.front()) +
                            ", " + std::to_string(redshifts_.back()) + "]");
  }
}

double TabulatedPhotonField::interpolate_at_energy_node(
    const std::vector<double> &values, std::size_t energy_index,
    double redshift) const {
  if (redshifts_.size() == 1) {
    return values[offset(0, energy_index)];
  }
  const auto z = bracket(redshift, redshifts_);
  const auto lower = values[offset(z.lower, energy_index)];
  const auto upper = values[offset(z.lower + 1, energy_index)];
  if (lower > 0.0 && upper > 0.0) {
    return std::exp(mix(std::log(lower), std::log(upper), z.fraction));
  }
  return mix(lower, upper, z.fraction);
}

double
TabulatedPhotonField::interpolate_quantity(const std::vector<double> &values,
                                           double photon_energy_eV,
                                           double redshift) const {
  const auto energy =
      bracket(std::log(photon_energy_eV), log_photon_energies_eV_);
  const auto lower = interpolate_at_energy_node(values, energy.lower, redshift);
  const auto upper =
      interpolate_at_energy_node(values, energy.lower + 1, redshift);
  if (lower > 0.0 && upper > 0.0) {
    return std::exp(mix(std::log(lower), std::log(upper), energy.fraction));
  }
  return mix(lower, upper, energy.fraction);
}

double TabulatedPhotonField::spectral_number_density(double photon_energy_eV,
                                                     double redshift) const {
  if (!std::isfinite(photon_energy_eV) || photon_energy_eV <= 0.0) {
    throw std::invalid_argument("photon energy must be finite and positive");
  }
  require_supported_redshift(redshift);
  if (photon_energy_eV < photon_energies_eV_.front() ||
      photon_energy_eV > photon_energies_eV_.back()) {
    return 0.0;
  }
  return interpolate_quantity(density_cm3_eV_, photon_energy_eV, redshift);
}

double TabulatedPhotonField::integrated_number_density_over_energy_squared(
    double minimum_photon_energy_eV, double redshift) const {
  if (!std::isfinite(minimum_photon_energy_eV) ||
      minimum_photon_energy_eV <= 0.0) {
    throw std::invalid_argument(
        "minimum photon energy must be finite and positive");
  }
  require_supported_redshift(redshift);
  if (minimum_photon_energy_eV >= photon_energies_eV_.back()) {
    return 0.0;
  }
  if (minimum_photon_energy_eV <= photon_energies_eV_.front()) {
    return interpolate_at_energy_node(integral_cm3_eV2_, 0, redshift);
  }

  const auto upper =
      std::upper_bound(photon_energies_eV_.begin(), photon_energies_eV_.end(),
                       minimum_photon_energy_eV);
  const auto lower_index =
      static_cast<std::size_t>(upper - photon_energies_eV_.begin() - 1);
  const auto last_interval = photon_energies_eV_.size() - 2;
  if (lower_index != last_interval) {
    return interpolate_quantity(integral_cm3_eV2_, minimum_photon_energy_eV,
                                redshift);
  }

  const auto first_density =
      interpolate_at_energy_node(density_cm3_eV_, lower_index, redshift);
  const auto last_density =
      interpolate_at_energy_node(density_cm3_eV_, lower_index + 1, redshift);
  const auto tabulated_at_first =
      interpolate_at_energy_node(integral_cm3_eV2_, lower_index, redshift);
  if (first_density == 0.0 || last_density == 0.0 ||
      tabulated_at_first == 0.0) {
    return interpolate_quantity(integral_cm3_eV2_, minimum_photon_energy_eV,
                                redshift);
  }

  const auto first_energy = photon_energies_eV_[lower_index];
  const auto last_energy = photon_energies_eV_.back();
  const auto full_segment = power_law_segment_integral(
      first_energy, first_energy, last_energy, first_density, last_density);
  const auto partial_segment =
      power_law_segment_integral(minimum_photon_energy_eV, first_energy,
                                 last_energy, first_density, last_density);
  return tabulated_at_first * partial_segment / full_segment;
}

std::pair<double, double>
TabulatedPhotonField::interaction_energy_range_eV(double redshift) const {
  require_supported_redshift(redshift);
  return {photon_energies_eV_.front(), photon_energies_eV_.back()};
}

void TabulatedPhotonField::append_interaction_energy_breakpoints_eV(
    double redshift, double minimum_energy_eV, double maximum_energy_eV,
    std::vector<double> &breakpoints) const {
  require_supported_redshift(redshift);
  if (!std::isfinite(minimum_energy_eV) || minimum_energy_eV <= 0.0 ||
      !std::isfinite(maximum_energy_eV) ||
      maximum_energy_eV <= minimum_energy_eV) {
    throw std::invalid_argument(
        "photon integration bounds must be finite, positive, and ordered");
  }
  auto node = std::upper_bound(photon_energies_eV_.begin(),
                               photon_energies_eV_.end(), minimum_energy_eV);
  while (node != photon_energies_eV_.end() && *node < maximum_energy_eV) {
    breakpoints.push_back(*node);
    ++node;
  }
}

std::pair<double, double>
TabulatedPhotonField::redshift_range() const noexcept {
  return {redshifts_.front(), redshifts_.back()};
}

} // namespace gnuprop::physics
