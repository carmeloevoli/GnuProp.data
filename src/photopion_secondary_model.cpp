#include "gnuprop/physics/photopion_secondary_model.hpp"

#include <stdexcept>

namespace gnuprop::physics {

std::string_view photo_pion_secondary_name(PhotoPionSecondary secondary) {
  switch (secondary) {
  case PhotoPionSecondary::gamma:
    return "gamma";
  case PhotoPionSecondary::electron:
    return "electron";
  case PhotoPionSecondary::positron:
    return "positron";
  case PhotoPionSecondary::electron_neutrino:
    return "nu_e";
  case PhotoPionSecondary::electron_antineutrino:
    return "anti_nu_e";
  case PhotoPionSecondary::muon_neutrino:
    return "nu_mu";
  case PhotoPionSecondary::muon_antineutrino:
    return "anti_nu_mu";
  case PhotoPionSecondary::all_neutrinos:
    return "neutrino_all";
  }
  throw std::invalid_argument("unknown photopion secondary");
}

} // namespace gnuprop::physics
