"""Tabulate SOPHIA's inclusive photopion cross section through chromo.

This reproduces `data/xsecs_photopion_{proton,neutron}_sophia.txt` from first
principles.  It does not generate events: SOPHIA's own cross-section routine is
called directly, so the result is deterministic and free of Monte Carlo noise.

    crossection(eps, ndir=3, nl0) -> microbarn

`eps` is the photon energy in the nucleon rest frame in GeV, `nl0` is 13 for a
proton and 14 for a neutron, and `ndir=3` is the total inelastic photohadronic
cross section -- the same code chromo itself uses for `Sophia20.cross_section`.

One trap
--------
`crossection` follows the last `initial(L0)` call rather than its own `nl0`
argument: after `initial(14)`, `crossection(0.3, 3, 13)` returns the *neutron*
value.  Each nucleon is therefore tabulated in its own spawned process, which
also sidesteps the global Fortran state that limits SOPHIA to one setup per
process.

Grid
----
The historical tables use, and this module reproduces:

* the threshold, found by bisecting for the lowest `eps` with a non-zero cross
  section (SOPHIA's own threshold, not an analytic one);
* a first node one tenth of a step above it, `eps_0 = eps_th * 10^(1/4000)`;
* 400 points per decade, `eps_k = eps_0 * 10^(k/400)`;
* every node up to and including the last one at or below 2e6 GeV.

That yields 2849 proton nodes and 2850 neutron nodes, matching the files.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Optional, Sequence, Tuple

import numpy as np

NDIR_INELASTIC = 3
NUCLEON_CODES = {"proton": 13, "neutron": 14}
NUCLEON_MASS_GeV = {"proton": 0.93827208816, "neutron": 0.93956542052}

POINTS_PER_DECADE = 400
THRESHOLD_OFFSET_STEPS = 0.1
MAXIMUM_ENERGY_GeV = 2.0e6
MICROBARN_IN_MILLIBARN = 1.0e-3

__all__ = [
    "CrossSectionTable",
    "MAXIMUM_ENERGY_GeV",
    "NUCLEON_MASS_GeV",
    "POINTS_PER_DECADE",
    "common_grid",
    "tabulate",
    "write_combined_table",
]


@dataclass(frozen=True, eq=False)
class CrossSectionTable:
    """SOPHIA's inclusive photopion cross section for one nucleon."""

    nucleon: str
    rest_frame_energy_GeV: np.ndarray
    cross_section_mb: np.ndarray
    threshold_GeV: float

    @property
    def mass_GeV(self) -> float:
        return NUCLEON_MASS_GeV[self.nucleon]

    @property
    def invariant_mass_squared_GeV2(self) -> np.ndarray:
        """``s = m^2 + 2 m eps``, with this nucleon's own mass."""
        mass = self.mass_GeV
        return mass * mass + 2.0 * mass * self.rest_frame_energy_GeV

    def __len__(self) -> int:
        return int(self.rest_frame_energy_GeV.size)


def _worker(task):
    """Tabulate one nucleon. Runs in its own process; see the module docstring."""
    nucleon, energies, search_low, search_high, per_decade, offset_steps = task
    from chromo.kinematics import FixedTarget, TotalEnergy
    from chromo.models import Sophia20

    code = NUCLEON_CODES[nucleon]
    # A proton kinematics only loads the library; chromo 0.10.1 cannot start the
    # neutron event generator, but initial(14) and crossection are fine.
    generator = Sophia20(FixedTarget(TotalEnergy(1.0), "gamma", "proton"), seed=1)
    library = generator._lib
    library.initial(code)

    def sigma(energy_GeV: float) -> float:
        return library.crossection(energy_GeV, NDIR_INELASTIC, code)

    threshold = _bisect_threshold(sigma, search_low, search_high)
    if energies is None:
        step = math.log(10.0) / per_decade
        start = threshold * math.exp(offset_steps * step)
        count = int(math.floor(math.log(MAXIMUM_ENERGY_GeV / start) / step)) + 1
        energies = start * np.exp(step * np.arange(count))
    else:
        energies = np.asarray(energies, dtype=float)
    values = np.array([sigma(energy) for energy in energies]) * MICROBARN_IN_MILLIBARN
    return nucleon, energies, values, threshold


def _bisect_threshold(sigma, low: float, high: float, iterations: int = 200) -> float:
    """Lowest energy with a non-zero cross section, to machine precision."""
    if sigma(low) > 0.0:
        raise ValueError(f"the cross section is already non-zero at {low} GeV")
    if sigma(high) <= 0.0:
        raise ValueError(f"the cross section is still zero at {high} GeV")
    for _ in range(iterations):
        middle = 0.5 * (low + high)
        if middle <= low or middle >= high:
            break
        if sigma(middle) > 0.0:
            high = middle
        else:
            low = middle
    return high


def tabulate(
    nucleon: str,
    energies_GeV: Optional[Sequence[float]] = None,
    search_low_GeV: float = 0.10,
    search_high_GeV: float = 0.30,
    points_per_decade: int = POINTS_PER_DECADE,
    threshold_offset_steps: float = THRESHOLD_OFFSET_STEPS,
) -> CrossSectionTable:
    """Tabulate one nucleon in a separate process.

    With ``energies_GeV`` given, the cross section is evaluated on exactly that
    grid and is zero below this nucleon's own threshold.  Otherwise the grid is
    derived from the threshold as described in the module docstring.
    """
    if nucleon not in NUCLEON_CODES:
        raise ValueError(f"unknown nucleon '{nucleon}'")
    import multiprocessing

    context = multiprocessing.get_context("spawn")
    with context.Pool(1) as pool:
        name, energies, values, threshold = pool.apply(
            _worker,
            (
                (
                    nucleon,
                    None if energies_GeV is None else np.asarray(energies_GeV, float),
                    search_low_GeV,
                    search_high_GeV,
                    points_per_decade,
                    threshold_offset_steps,
                ),
            ),
        )
    return CrossSectionTable(name, energies, values, threshold)


def common_grid(
    thresholds_GeV: Sequence[float],
    points_per_decade: int = POINTS_PER_DECADE,
    threshold_offset_steps: float = THRESHOLD_OFFSET_STEPS,
    maximum_GeV: float = MAXIMUM_ENERGY_GeV,
) -> np.ndarray:
    """One grid for every nucleon, anchored on the lowest threshold.

    Anchoring on the lowest threshold keeps the neutron's near-threshold rise,
    which starts about 1.5 MeV below the proton's; the proton column is simply
    zero on the two nodes underneath its own threshold.
    """
    step = math.log(10.0) / points_per_decade
    start = min(thresholds_GeV) * math.exp(threshold_offset_steps * step)
    count = int(math.floor(math.log(maximum_GeV / start) / step)) + 1
    return start * np.exp(step * np.arange(count))


def write_combined_table(
    path,
    energies_GeV: np.ndarray,
    columns: Dict[str, np.ndarray],
    s_mass_GeV: float = NUCLEON_MASS_GeV["proton"],
    metadata: Optional[Dict[str, str]] = None,
) -> Path:
    """Write one table for all nucleons on a shared rest-frame energy grid.

    Columns are ``eps_prime``, ``s``, and one cross section per nucleon.

    ``eps_prime`` is the primary coordinate: it is the photon energy in the
    nucleon rest frame and is exact for both nucleons.  ``s`` is a convenience
    column and has to pick one mass, ``s = m^2 + 2 m eps_prime`` with
    ``s_mass_GeV``; the other nucleon's ``s`` differs from it by about 0.2% at
    threshold.  Consumers should read ``eps_prime``.  Building the grid the
    other way round -- one ``s`` column read back with each nucleon's own mass --
    is exactly how the old neutron table came to be tabulated against the proton
    mass.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    names = list(columns)
    lines = [f"# {key}: {value}" for key, value in (metadata or {}).items()]
    lines.append(
        "# columns: eps_prime [GeV], s [GeV^2], "
        + ", ".join(f"sigma_{name} [mb]" for name in names)
    )
    energies = np.asarray(energies_GeV, dtype=float)
    invariant = s_mass_GeV * s_mass_GeV + 2.0 * s_mass_GeV * energies
    values = [np.asarray(columns[name], dtype=float) for name in names]
    for index, energy in enumerate(energies):
        cells = ", ".join(f"{column[index]:.12e}" for column in values)
        lines.append(f"{energy:.12e}, {invariant[index]:.12e}, {cells}")
    path.write_text("\n".join(lines) + "\n")
    return path
