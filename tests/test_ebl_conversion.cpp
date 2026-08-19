#include "test_support.hpp"

#include "gnuprop/physics/dominguez_2011_ebl.hpp"
#include "gnuprop/physics/ebl_conversion.hpp"
#include "gnuprop/physics/saldana_2021_ebl.hpp"
#include "gnuprop/physics/tabulated_photon_field.hpp"

#include <algorithm>
#include <filesystem>

using namespace gnuprop::physics;

namespace {

std::filesystem::path source_path(const char *model, const char *filename) {
  return std::filesystem::path(GNUPROP_TEST_SOURCE_DIR) / "data" / "original" /
         model / filename;
}

} // namespace

void test_ebl_conversion() {
  const auto fiducial_path =
      source_path("ebl_saldana_2021", "ebl_saldana2021_fiducial.txt");
  const auto fiducial = convert_saldana_2021_ebl(fiducial_path);

  check(fiducial.shape() == std::vector<std::size_t>({37, 250}),
        "Saldana-Lopez converter did not preserve the complete source grid");
  check(fiducial.metadata().at("photon_energy_convention") ==
            "local proper photon energy at the tabulated redshift",
        "Saldana-Lopez photon-energy convention is not explicit");
  const auto &energies = fiducial.axes()[1].nodes();
  check_relative(energies.front(), 1.2398419843320026e-3, 1.0e-14,
                 "Saldana-Lopez minimum photon energy is incorrect");
  check_relative(energies.back(), 1.2398419843320026e1, 1.0e-14,
                 "Saldana-Lopez maximum photon energy is incorrect");

  const auto &density = fiducial.fields()[0].values();
  const auto &integral = fiducial.fields()[1].values();
  check_relative(density.front(), 3.4598885217850119e7, 1.0e-13,
                 "Saldana-Lopez intensity-to-density conversion is incorrect");
  check_relative(density[11 * energies.size()], 3.3467090310581181e7, 1.0e-13,
                 "Saldana-Lopez comoving-to-physical conversion is incorrect");
  const auto z6_offset = 36 * energies.size();
  check(std::all_of(density.begin() + static_cast<std::ptrdiff_t>(z6_offset),
                    density.end(), [](double value) { return value == 0.0; }),
        "Saldana-Lopez zero z=6 source slice was not preserved");
  check(integral[z6_offset] == 0.0 && integral.back() == 0.0,
        "Saldana-Lopez zero integrated-density boundary is incorrect");
  for (std::size_t e = 1; e < energies.size(); ++e) {
    check(integral[e] <= integral[e - 1],
          "converted Saldana-Lopez integral is not monotonic");
  }

  const auto output = std::filesystem::path(GNUPROP_TEST_BINARY_DIR) /
                      "ebl-saldana2021-unit-test.txt";
  write_ebl_photon_field(output, fiducial);
  const TabulatedPhotonField loaded("EBL-Saldana-Lopez-2021-fiducial", output);
  check(loaded.redshift_nodes().size() == 37 &&
            loaded.photon_energy_nodes_eV().size() == 250,
        "canonical Saldana-Lopez table did not reload with its full grid");
  check_relative(loaded.spectral_number_density(energies.front(), 0.0),
                 density.front() * 1.0e-6, 1.0e-14,
                 "canonical Saldana-Lopez table changed a density node");
  check(loaded.spectral_number_density(1.0, 6.0) == 0.0,
        "tabulated photon field did not preserve a zero density slice");
  check(loaded.integrated_number_density_over_energy_squared(1.0e-4, 6.0) ==
            0.0,
        "tabulated photon field did not preserve a zero integral slice");
  check(loaded.spectral_number_density(1.0, 5.9) > 0.0,
        "hybrid interpolation failed next to a zero density slice");

  const auto dominguez_path =
      source_path("ebl_dominguez_2011", "ebl_dominguez2011_fiducial.txt");
  const auto dominguez = convert_dominguez_2011_ebl(dominguez_path);
  check(dominguez.shape() == std::vector<std::size_t>({18, 50}),
        "Dominguez converter did not preserve the complete source grid");
  check(dominguez.metadata().at("photon_energy_convention") ==
            "local proper photon energy at the tabulated redshift",
        "Dominguez photon-energy convention is not explicit");
  const auto &dominguez_energies = dominguez.axes()[1].nodes();
  const auto &dominguez_density = dominguez.fields()[0].values();
  const auto &dominguez_integral = dominguez.fields()[1].values();
  check_relative(dominguez_energies.front(), 1.2398419843320026e-3, 1.0e-14,
                 "Dominguez minimum photon energy is incorrect");
  check_relative(dominguez_energies.back(), 1.2275663211207945e1, 1.0e-14,
                 "Dominguez maximum photon energy is incorrect");
  check_relative(dominguez_density.front(), 7.112914015114205e7, 1.0e-13,
                 "Dominguez intensity-to-density conversion is incorrect");
  check_relative(dominguez_density[11 * dominguez_energies.size()],
                 7.934477981485428e7, 1.0e-13,
                 "Dominguez comoving-to-physical conversion is incorrect");
  for (std::size_t e = 1; e < dominguez_energies.size(); ++e) {
    check(dominguez_integral[e] <= dominguez_integral[e - 1],
          "converted Dominguez integral is not monotonic");
  }

  const auto dominguez_output = std::filesystem::path(GNUPROP_TEST_BINARY_DIR) /
                                "ebl-dominguez2011-unit-test.txt";
  write_ebl_photon_field(dominguez_output, dominguez);
  const TabulatedPhotonField loaded_dominguez("EBL-Dominguez-2011-fiducial",
                                              dominguez_output);
  check_relative(
      loaded_dominguez.spectral_number_density(dominguez_energies.front(), 0.0),
      dominguez_density.front() * 1.0e-6, 1.0e-14,
      "canonical Dominguez table changed a density node");
}
