"""The analytic CMB target field, mirroring ``src/cmb_photon_field.cpp``.

Having it in Python makes it easy to draw the CMB next to a tabulated EBL model
on the same axes, which is how most of these figures start.
"""

from __future__ import annotations

import numpy as np

from .units import boltzmann_eV_per_K, hbar_c_eV_cm

CMB_TEMPERATURE_K = 2.72548

__all__ = ["CMB_TEMPERATURE_K", "cmb_spectral_number_density", "cmb_temperature_K"]


def cmb_temperature_K(redshift=0.0, present_temperature_K: float = CMB_TEMPERATURE_K):
    """``T(z) = T0 (1+z)``."""
    return present_temperature_K * (1.0 + np.asarray(redshift, dtype=float))


def cmb_spectral_number_density(
    photon_energy_eV,
    redshift=0.0,
    present_temperature_K: float = CMB_TEMPERATURE_K,
):
    """Planck spectral number density ``dn/dE`` in ``cm^-3 eV^-1``.

    Untruncated, following Fixsen (2009); the generators cut the tail at
    ``100 kT`` only inside their quadratures.
    """
    energy = np.asarray(photon_energy_eV, dtype=float)
    kT = boltzmann_eV_per_K * cmb_temperature_K(redshift, present_temperature_K)
    factor = 1.0 / (np.pi**2 * hbar_c_eV_cm**3)
    exponent = np.clip(energy / kT, 0.0, 700.0)
    return np.where(
        energy / kT > 700.0, 0.0, factor * energy**2 / np.expm1(exponent)
    )
