#pragma once

#include "gnuprop/physics/photopion_secondary_model.hpp"

#include <array>
#include <filesystem>
#include <string_view>
#include <vector>

namespace gnuprop::physics {

struct KelnerAharonianFitParameters {
  double shape_s;
  double shape_delta;
  double normalization_cm3_per_s;
};

// Equations (27)-(41) and Tables I-III of Kelner & Aharonian,
// Phys. Rev. D 78, 034013 (2008), including the corrections published in
// Phys. Rev. D 82, 099901(E) (2010).
class KelnerAharonian2008PhotoPionModel final
    : public PhotoPionSecondaryProductionModel {
public:
  explicit KelnerAharonian2008PhotoPionModel(
      const std::filesystem::path &parameter_directory);

  std::string_view id() const noexcept override {
    return "Kelner-Aharonian-2008-erratum-2010";
  }
  double production_kernel_cm3_per_s(PhotoPionSecondary secondary, double eta,
                                     double energy_fraction) const override;
  std::vector<double> integration_breakpoints_eta() const override;

  KelnerAharonianFitParameters fit_parameters(PhotoPionSecondary secondary,
                                              double rho) const;
  const std::vector<double> &rho_nodes(PhotoPionSecondary secondary) const;
  double eta_threshold() const noexcept { return eta_threshold_; }
  double pion_to_proton_mass_ratio() const noexcept { return mass_ratio_; }

private:
  struct ParameterTable {
    std::vector<double> rho;
    std::vector<double> log_rho;
    std::vector<double> shape_s;
    std::vector<double> shape_delta;
    std::vector<double> log_normalization;
  };

  static std::size_t table_index(PhotoPionSecondary secondary);
  static ParameterTable load_parameter_table(const std::filesystem::path &path,
                                             PhotoPionSecondary secondary);

  double primitive_kernel_cm3_per_s(PhotoPionSecondary secondary, double eta,
                                    double energy_fraction) const;

  std::array<ParameterTable, 7> tables_;
  double mass_ratio_;
  double eta_threshold_;
};

} // namespace gnuprop::physics
