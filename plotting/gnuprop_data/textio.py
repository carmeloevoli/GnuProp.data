"""Readers for the canonical text inputs under ``data/``.

These are the files the generators consume: the converted EBL photon fields and
the SOPHIA photopion cross sections.  Plotting them next to a generated table is
the quickest way to see whether an odd feature comes from the input or from the
integration.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Tuple, Union

import numpy as np

from .units import cm3_per_m3

__all__ = [
    "PhotonFieldTable",
    "SophiaCrossSection",
    "read_header_metadata",
    "read_photon_field",
    "read_sophia_cross_section",
]


def read_header_metadata(path: Union[str, Path]) -> Dict[str, str]:
    """Collect the ``# key: value`` provenance header of a canonical file."""
    metadata: Dict[str, str] = {}
    with Path(path).open() as stream:
        for line in stream:
            if not line.startswith("#"):
                break
            body = line[1:].strip()
            if ":" in body:
                key, value = body.split(":", 1)
                metadata[key.strip()] = value.strip()
    return metadata


@dataclass(frozen=True, eq=False)
class PhotonFieldTable:
    """A converted EBL model on its native redshift and energy grid.

    ``energy_eV`` and the densities are two-dimensional and indexed as
    ``(redshift, energy)``.  The energy axis is the local proper photon energy
    at that redshift, so it shifts from row to row; the densities are already
    physical and must not receive another ``(1+z)^3`` factor.
    """

    path: Path
    metadata: Dict[str, str]
    redshift: np.ndarray
    energy_eV: np.ndarray
    density_per_m3_eV: np.ndarray
    integral_per_m3_eV2: np.ndarray

    @property
    def density_per_cm3_eV(self) -> np.ndarray:
        """Spectral number density in ``cm^-3 eV^-1``, as the C++ loader uses."""
        return self.density_per_m3_eV / cm3_per_m3

    @property
    def model(self) -> str:
        return self.metadata.get("model", self.path.stem)

    def row(self, redshift: float) -> Tuple[np.ndarray, np.ndarray]:
        """The ``(energy, density)`` pair of the nearest tabulated redshift."""
        index = int(np.argmin(np.abs(self.redshift - redshift)))
        return self.energy_eV[index], self.density_per_cm3_eV[index]


def read_photon_field(path: Union[str, Path]) -> PhotonFieldTable:
    """Read ``data/ebl_*_fiducial.txt`` into a rectangular grid."""
    path = Path(path)
    metadata = read_header_metadata(path)
    columns = np.loadtxt(path, delimiter=",", comments="#", unpack=True)
    if columns.shape[0] != 4:
        raise ValueError(
            f"'{path}' should have four columns "
            "(redshift, energy, density, integral)"
        )
    redshift, energy, density, integral = columns
    nodes, first = np.unique(redshift, return_index=True)
    nodes = redshift[np.sort(first)]
    energy_count = redshift.size // nodes.size
    if nodes.size * energy_count != redshift.size:
        raise ValueError(f"'{path}' is not a rectangular redshift-energy grid")
    shape = (nodes.size, energy_count)
    return PhotonFieldTable(
        path=path,
        metadata=metadata,
        redshift=nodes,
        energy_eV=energy.reshape(shape),
        density_per_m3_eV=density.reshape(shape),
        integral_per_m3_eV2=integral.reshape(shape),
    )


@dataclass(frozen=True, eq=False)
class SophiaCrossSection:
    """A SOPHIA inclusive photopion cross section versus Mandelstam ``s``."""

    path: Path
    metadata: Dict[str, str]
    s_GeV2: np.ndarray
    sigma_mb: np.ndarray
    phi_GeV4_mb: np.ndarray

    @property
    def sigma_cm2(self) -> np.ndarray:
        return self.sigma_mb * 1.0e-27

    def rest_frame_energy_eV(self, nucleon_mass_eV: float) -> np.ndarray:
        """Photon energy in the nucleon rest frame, ``(s - m^2)/(2 m)``."""
        mass_GeV = nucleon_mass_eV * 1.0e-9
        return (self.s_GeV2 - mass_GeV**2) / (2.0 * mass_GeV) * 1.0e9


def read_sophia_cross_section(path: Union[str, Path]) -> SophiaCrossSection:
    """Read ``data/xsecs_photopion_*_sophia.txt``."""
    path = Path(path)
    s, sigma, phi = np.loadtxt(path, delimiter=",", comments="#", unpack=True)
    return SophiaCrossSection(
        path=path,
        metadata=read_header_metadata(path),
        s_GeV2=s,
        sigma_mb=sigma,
        phi_GeV4_mb=phi,
    )
