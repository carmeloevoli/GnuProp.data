#pragma once

#include "gnuprop/physics/cosmology.hpp"
#include "gnuprop/physics/gamma_gamma_model.hpp"
#include "gnuprop/physics/photon_field.hpp"

#include <cstddef>
#include <string>

namespace gnuprop::physics {

struct GammaGammaIntegrationSettings {
  // Maximum interval width in ln(target photon energy).
  double maximum_log_energy_step = 0.5;
  // Maximum interval width in the line-of-sight redshift integral.
  double maximum_redshift_step = 0.05;
};

// Optical depth for an observed gamma ray propagating through an isotropic
// photon field. PhotonField energies and densities are local/proper at z;
// observed_gamma_energy_eV is the energy measured at z=0.
class GammaGammaOpticalDepth {
public:
  GammaGammaOpticalDepth(const Cosmology &cosmology,
                         const GammaGammaCrossSection &cross_section,
                         GammaGammaIntegrationSettings settings = {});

  double angle_averaged_cross_section_cm2(double local_gamma_energy_eV,
                                          double target_photon_energy_eV) const;
  double
  inverse_mean_free_path_cm_inverse(double local_gamma_energy_eV,
                                    double redshift,
                                    const PhotonField &photon_field) const;
  // Local proper-time destruction rate used by a differential gamma-ray
  // transport equation. Unlike optical depth, this quantity is independent of
  // the line-of-sight cosmology.
  double absorption_rate_s_inverse(double local_gamma_energy_eV,
                                   double redshift,
                                   const PhotonField &photon_field) const;
  double differential_optical_depth(double observed_gamma_energy_eV,
                                    double redshift,
                                    const PhotonField &photon_field) const;
  double optical_depth(double observed_gamma_energy_eV, double source_redshift,
                       const PhotonField &photon_field) const;

  const std::string &cosmology_id() const noexcept { return cosmology_id_; }
  const std::string &cross_section_id() const noexcept {
    return cross_section_id_;
  }
  const GammaGammaIntegrationSettings &settings() const noexcept {
    return settings_;
  }

private:
  const Cosmology &cosmology_;
  const GammaGammaCrossSection &cross_section_;
  GammaGammaIntegrationSettings settings_;
  std::string cosmology_id_;
  std::string cross_section_id_;
};

} // namespace gnuprop::physics
