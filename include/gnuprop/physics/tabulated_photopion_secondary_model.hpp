#pragma once

#include "gnuprop/physics/photopion_secondary_model.hpp"

#include <filesystem>
#include <string>
#include <string_view>
#include <vector>

namespace gnuprop::physics {

// The canonical two-channel production kernel read back from
// data/kernels_photopion_kelner2008.txt: gamma rays and flavour-summed
// neutrinos on a rectangular (eta, x) grid. Only those two channels exist in
// the file, because the four neutrino channels can only be summed after their
// different fit parameters and kinematic limits have been applied.
class TabulatedPhotoPionSecondaryModel final
    : public PhotoPionSecondaryProductionModel {
public:
  explicit TabulatedPhotoPionSecondaryModel(const std::filesystem::path &path);

  std::string_view id() const noexcept override { return id_; }

  // Bilinear in log(eta) and log(x). Zero outside the tabulated eta range.
  // Below the tabulated x range the value is clamped to the first column
  // rather than zeroed: that region is the Kelner-Aharonian plateau, where the
  // kernel is constant, not absent.
  double production_kernel_cm3_per_s(PhotoPionSecondary secondary, double eta,
                                     double energy_fraction) const override;

  // Every tabulated eta node. The kernel is piecewise linear between them, so
  // each one can change the derivative.
  std::vector<double> integration_breakpoints_eta() const override;

  const std::vector<double> &eta_nodes() const noexcept { return eta_; }
  const std::vector<double> &energy_fraction_nodes() const noexcept {
    return fraction_;
  }

private:
  double interpolate(const std::vector<double> &values, double eta,
                     double energy_fraction) const;

  std::string id_;
  std::vector<double> eta_;
  std::vector<double> log_eta_;
  std::vector<double> fraction_;
  std::vector<double> log_fraction_;
  std::vector<double> gamma_;
  std::vector<double> neutrino_;
};

} // namespace gnuprop::physics
