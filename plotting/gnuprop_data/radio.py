"""Nitu et al. (2021) universal radio background used by the C++ generator."""

from __future__ import annotations

import numpy as np

PLANCK_EV_S = 4.135667696923859e-15
MINIMUM_FREQUENCY_HZ = 1.0e3
MAXIMUM_FREQUENCY_HZ = 1.0e12

_ELECTRON_VOLT_J = 1.602176634e-19
_PLANCK_J_S = 6.62607015e-34
_SPEED_OF_LIGHT_M_S = 299792458.0
_COEFFICIENTS = np.array(
    [
        -1.9847e1,
        -2.9857e-1,
        -2.6984e-1,
        9.5393e-2,
        -4.9059e-2,
        4.4297e-3,
        7.6038e-3,
        -1.9690e-3,
        -2.2573e-4,
        1.1762e-4,
        -9.9443e-6,
    ]
)

__all__ = [
    "MAXIMUM_FREQUENCY_HZ",
    "MINIMUM_FREQUENCY_HZ",
    "PLANCK_EV_S",
    "nitu2021_spectral_number_density",
]


def nitu2021_spectral_number_density(photon_energy_eV, redshift=0.0):
    """Physical ``dn/dE`` in ``cm^-3 eV^-1`` with no comoving evolution."""
    energy = np.asarray(photon_energy_eV, dtype=float)
    z = np.asarray(redshift, dtype=float)
    if np.any(~np.isfinite(energy)) or np.any(energy <= 0.0):
        raise ValueError("photon energy must be finite and positive")
    if np.any(~np.isfinite(z)) or np.any(z < 0.0):
        raise ValueError("redshift must be finite and non-negative")

    frequency = energy / PLANCK_EV_S
    inside = (frequency >= MINIMUM_FREQUENCY_HZ) & (
        frequency <= MAXIMUM_FREQUENCY_HZ
    )
    safe_frequency = np.where(inside, frequency, MINIMUM_FREQUENCY_HZ)
    x = np.log10(safe_frequency / 1.0e6)
    intensity = 10.0 ** np.polynomial.polynomial.polyval(x, _COEFFICIENTS)
    energy_J = energy * _ELECTRON_VOLT_J
    density = (
        4.0
        * np.pi
        * intensity
        / (_PLANCK_J_S * _SPEED_OF_LIGHT_M_S * energy_J)
        * _ELECTRON_VOLT_J
        * 1.0e-6
    )
    return np.where(inside, density * (1.0 + z) ** 3, 0.0)
