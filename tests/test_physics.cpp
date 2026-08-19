#include "test_support.hpp"

#include "gnuprop/physics/cmb_photon_field.hpp"
#include "gnuprop/physics/constants.hpp"
#include "gnuprop/physics/photopion_continuous_losses.hpp"
#include "gnuprop/physics/photopion_loss_table.hpp"
#include "gnuprop/physics/photopion_table.hpp"
#include "gnuprop/physics/sophia_tabulated_inelasticity.hpp"
#include "gnuprop/physics/sophia_photopion.hpp"
#include "gnuprop/physics/tabulated_photon_field.hpp"

#include <cmath>
#include <filesystem>
#include <functional>
#include <stdexcept>
#include <vector>

using namespace gnuprop::physics;

namespace {

std::filesystem::path data_path(const char *filename) {
  return std::filesystem::path(GNUPROP_TEST_DATA_DIR) / filename;
}

} // namespace

void test_physics() {
  const CmbPhotonField cmb;
  const auto kT = constants::boltzmann_eV_per_K * cmb.present_temperature_K();
  const auto density_at_zero = cmb.spectral_number_density(kT, 0.0);
  const auto density_at_one = cmb.spectral_number_density(2.0 * kT, 1.0);
  check_relative(density_at_one, 4.0 * density_at_zero, 1.0e-13,
                 "CMB spectral redshift scaling is incorrect");
  const auto tail_at_zero =
      cmb.integrated_number_density_over_energy_squared(kT, 0.0);
  const auto tail_at_one =
      cmb.integrated_number_density_over_energy_squared(2.0 * kT, 1.0);
  check_relative(tail_at_one, 2.0 * tail_at_zero, 1.0e-13,
                 "CMB integrated redshift scaling is incorrect");

  const TabulatedPhotonField ebl("EBL-Dominguez2011-fiducial",
                                 data_path("ebl_Dominguez2011_fiducial.txt"));
  check(ebl.redshift_nodes().size() == 18,
        "unexpected Dominguez redshift-grid size");
  check(ebl.photon_energy_nodes_eV().size() == 50,
        "unexpected Dominguez energy-grid size");
  const auto minimum_ebl_energy = ebl.photon_energy_nodes_eV().front();
  check_relative(ebl.spectral_number_density(minimum_ebl_energy, 0.0),
                 7.112914015114205e1, 1.0e-13,
                 "EBL density unit conversion is incorrect");
  check_relative(ebl.spectral_number_density(minimum_ebl_energy, 1.0),
                 7.934477981485428e1, 1.0e-13,
                 "EBL density was rescaled at nonzero redshift");
  check_relative(ebl.integrated_number_density_over_energy_squared(1.0e-6, 1.0),
                 2.1121331963432263e5, 1.0e-13,
                 "EBL integrated-density unit conversion is incorrect");
  check_throws<std::out_of_range>(
      [&ebl] { static_cast<void>(ebl.spectral_number_density(1.0, 4.0)); },
      "an unsupported EBL redshift was accepted");

  const SophiaPhotoPionCrossSection cross_section(
      data_path("xsecs_photopion_sophia.txt"));
  const auto &proton_nodes =
      cross_section.rest_frame_energy_nodes(Nucleon::proton);
  const auto &neutron_nodes =
      cross_section.rest_frame_energy_nodes(Nucleon::neutron);
  check(proton_nodes.size() == 2850 && neutron_nodes.size() == 2850 &&
            proton_nodes.front() == neutron_nodes.front(),
        "unexpected SOPHIA cross-section grid size");
  check(cross_section.cross_section_cm2(Nucleon::proton, proton_nodes.front()) ==
            0.0,
        "the proton cross section must vanish below its own threshold");
  check_relative(cross_section.cross_section_cm2(Nucleon::proton,
                                                 proton_nodes[2]),
                 3.0365935767610002e-31, 1.0e-13,
                 "proton cross-section conversion is incorrect");
  check_relative(
      cross_section.cross_section_cm2(Nucleon::neutron, neutron_nodes.front()),
      9.454671398076e-33, 1.0e-13,
      "neutron cross-section conversion is incorrect");
  check(cross_section.cross_section_cm2(Nucleon::proton,
                                        0.99 * proton_nodes.front()) == 0.0,
        "cross section is nonzero below its data domain");
  check(cross_section.cross_section_cm2(Nucleon::proton, proton_nodes.back()) >
            0.0,
        "last cross-section node was dropped");

  const SophiaTabulatedPhotoPionInelasticity inelasticity(
      data_path("inelasticity_photopion_sophia.txt"));
  check(inelasticity.id() == "SOPHIA-tabulated-inelasticity-v1",
        "unexpected inelasticity model identifier");
  const auto &kappa_nodes = inelasticity.rest_frame_energy_nodes();
  check(kappa_nodes.front() <= proton_nodes.front() &&
            kappa_nodes.back() >= proton_nodes.back(),
        "the inelasticity table must cover the cross-section domain");
  const auto kappa = inelasticity.mean_inelasticity(Nucleon::proton, 6.0e9);
  check(kappa > 0.3 && kappa < 0.5,
        "photopion inelasticity is outside its physical range");
  check(inelasticity.mean_inelasticity(Nucleon::proton, 1.0e6) ==
            inelasticity.mean_inelasticity(Nucleon::neutron, 1.0e6),
        "the tabulated inelasticity must not depend on the projectile");
  check(inelasticity.mean_inelasticity(Nucleon::proton, 1.0e3) ==
            inelasticity.mean_inelasticity(Nucleon::proton, kappa_nodes.front()),
        "the inelasticity must clamp below its tabulated domain");

  const PhotoPionContinuousLosses losses(cross_section, inelasticity);
  const auto gamma = 1.0e11;
  const auto cmb_rate_zero =
      losses.fractional_loss_rate(Nucleon::proton, 2.0 * gamma, 0.0, cmb);
  const auto cmb_rate_one =
      losses.fractional_loss_rate(Nucleon::proton, gamma, 1.0, cmb);
  check(cmb_rate_zero > 0.0, "CMB photopion rate is not positive");
  check_relative(cmb_rate_one, 8.0 * cmb_rate_zero, 2.0e-12,
                 "CMB photopion rate redshift scaling is incorrect");

  const auto gamma_at_1e20_eV = 1.0e20 / constants::proton_mass_eV;
  const auto reference_cmb_rate =
      losses.fractional_loss_rate(Nucleon::proton, gamma_at_1e20_eV, 0.0, cmb);
  const auto reference_ebl_rate =
      losses.fractional_loss_rate(Nucleon::proton, gamma_at_1e20_eV, 0.0, ebl);
  check_relative(reference_cmb_rate, 5.758950373716339e-17, 2.0e-10,
                 "CMB loss-rate regression changed");
  check_relative(reference_ebl_rate, 2.8180288125037423e-18, 2.0e-10,
                 "EBL loss-rate regression changed");

  const auto table = make_photopion_continuous_loss_table(
      {1.0e19, 1.0e20}, {0.0, 1.0}, losses,
      {{"cmb", std::cref(cmb)}, {"ebl", std::cref(ebl)}});
  check(table.shape() == std::vector<std::size_t>({2, 2}),
        "photopion table shape is incorrect");
  check(table.fields().size() == 6, "photopion table field count is incorrect");
  for (std::size_t cell = 0; cell < table.cell_count(); ++cell) {
    check_relative(table.fields()[2].values()[cell],
                   table.fields()[0].values()[cell] +
                       table.fields()[1].values()[cell],
                   1.0e-14, "proton total loss rate is inconsistent");
    check_relative(table.fields()[5].values()[cell],
                   table.fields()[3].values()[cell] +
                       table.fields()[4].values()[cell],
                   1.0e-14, "neutron total loss rate is inconsistent");
  }

  const PhotoPionLossTable consumer(table);
  check_relative(
      consumer.fractional_loss_rate(Nucleon::proton, "total", 1.0e20, 1.0),
      table.fields()[2].values()[3], 1.0e-14,
      "consumer interpolation does not preserve table nodes");
  const auto interpolated = consumer.fractional_loss_rate(
      Nucleon::proton, "total", std::sqrt(1.0e19 * 1.0e20), 0.5);
  check(std::isfinite(interpolated) && interpolated > 0.0,
        "consumer interpolation returned an invalid rate");
  check_throws<std::out_of_range>(
      [&consumer] {
        static_cast<void>(consumer.fractional_loss_rate(Nucleon::proton,
                                                        "total", 1.0e18, 0.0));
      },
      "consumer accepted an energy outside the table domain");
  check_throws<std::invalid_argument>(
      [&consumer] {
        static_cast<void>(consumer.fractional_loss_rate(
            Nucleon::proton, "unknown", 1.0e19, 0.0));
      },
      "consumer accepted an unknown field component");
}
