"""Constants and unit conversions shared by the plotting routines.

Values are the ones compiled into ``include/gnuprop/physics/constants.hpp`` so
that a Python figure and a C++ generator never disagree about, say, how many
centimetres there are in a megaparsec.
"""

from __future__ import annotations

import numpy as np

speed_of_light_cm_per_s = 2.99792458e10
boltzmann_eV_per_K = 8.617333262e-5
hbar_c_eV_cm = 1.973269804e-5
electron_mass_eV = 510998.95069
proton_mass_eV = 938.27208816e6
neutron_mass_eV = 939.56542052e6
neutral_pion_mass_eV = 134.9768e6
fine_structure_constant = 7.2973525693e-3
classical_electron_radius_cm = 2.8179403262e-13
thomson_cross_section_cm2 = 6.6524587321e-25
megaparsec_cm = 3.0856775814913673e24

second_per_year = 3.155760e7
second_per_Gyr = 1.0e9 * second_per_year
cm3_per_m3 = 1.0e6

__all__ = [
    "loss_length_Mpc",
    "loss_time_Gyr",
    "loss_time_Myr",
    "megaparsec_cm",
    "proton_mass_eV",
    "neutron_mass_eV",
    "speed_of_light_cm_per_s",
]


def loss_length_Mpc(beta_per_s):
    """Convert a fractional loss rate ``beta`` [s^-1] to ``c/beta`` in Mpc."""
    beta = np.asarray(beta_per_s, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        result = speed_of_light_cm_per_s / beta / megaparsec_cm
    return np.where(beta > 0.0, result, np.inf)


def loss_time_Gyr(beta_per_s):
    """Convert a fractional loss rate ``beta`` [s^-1] to ``1/beta`` in Gyr."""
    beta = np.asarray(beta_per_s, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        result = 1.0 / beta / second_per_Gyr
    return np.where(beta > 0.0, result, np.inf)


def loss_time_Myr(beta_per_s):
    """Convert a fractional loss rate ``beta`` [s^-1] to ``1/beta`` in Myr."""
    return 1.0e3 * loss_time_Gyr(beta_per_s)
