#!/usr/bin/env python3
"""Regenerate the canonical SOPHIA photopion cross-section table.

SOPHIA's own cross-section routine is called through chromo, so the table is
reproducible from the generator rather than from a lost conversion script. No
events are generated and nothing is fitted; see `sophia_cross_section.py` for
the routine, the grid, and the one initialisation trap.

    ./generate_cross_sections.py                  # write data/xsecs_photopion_sophia.txt
    ./generate_cross_sections.py -o /tmp

`data/xsecs_photopion_sophia.txt` has four columns:

    eps_prime [GeV], s [GeV^2], sigma_proton [mb], sigma_neutron [mb]

`eps_prime` is the photon energy in the nucleon rest frame and is the column to
read: both nucleons share that grid exactly. `s` is a convenience column built
with the proton mass; the neutron's own `s` at the same `eps_prime` differs by
about 0.2% at threshold.
"""

from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np

from sophia_cross_section import (
    MAXIMUM_ENERGY_GeV,
    NUCLEON_MASS_GeV,
    POINTS_PER_DECADE,
    common_grid,
    tabulate,
    write_combined_table,
)

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
DATA_DIRECTORY = REPOSITORY_ROOT / "data"


OUTPUT_NAME = "xsecs_photopion_sophia.txt"
NUCLEONS = ("proton", "neutron")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        default=None,
        help=f"where to write (default: {DATA_DIRECTORY})",
    )
    parser.add_argument(
        "--points-per-decade",
        type=int,
        default=POINTS_PER_DECADE,
        help=f"grid density (default: {POINTS_PER_DECADE})",
    )
    parser.add_argument(
        "--compare",
        default=None,
        metavar="FILE",
        help="compare with an existing table instead of writing one",
    )
    arguments = parser.parse_args(argv)

    import chromo

    # A first pass on each nucleon's own grid gives its threshold; the shared
    # grid is then anchored on the lower of the two.
    thresholds = {}
    for nucleon in NUCLEONS:
        table = tabulate(nucleon, points_per_decade=arguments.points_per_decade)
        thresholds[nucleon] = table.threshold_GeV
        print(f"{nucleon}: threshold {table.threshold_GeV:.9g} GeV")

    energies = common_grid(
        list(thresholds.values()), points_per_decade=arguments.points_per_decade
    )
    columns = {}
    for nucleon in NUCLEONS:
        columns[nucleon] = tabulate(nucleon, energies_GeV=energies).cross_section_mb
        below = int(np.count_nonzero(columns[nucleon] == 0.0))
        print(
            f"{nucleon}: {energies.size} nodes, {below} zero below its own threshold, "
            f"sigma(max) = {columns[nucleon].max():.6g} mb"
        )

    if arguments.compare:
        return compare(Path(arguments.compare), energies, columns)

    directory = Path(arguments.output_dir) if arguments.output_dir else DATA_DIRECTORY
    path = write_combined_table(
        directory / OUTPUT_NAME,
        energies,
        columns,
        s_mass_GeV=NUCLEON_MASS_GeV["proton"],
        metadata={
            "quantity": "inclusive photopion cross section of protons and neutrons",
            "generator": f"SOPHIA 2.0 via chromo {chromo.__version__}",
            "routine": "crossection(eps_prime_GeV, ndir=3, nl0), microbarn; "
            "nl0=13 proton, nl0=14 neutron",
            "energy_convention": "eps_prime is the photon energy in the nucleon "
            "rest frame; both nucleons share this grid",
            "s_convention": "s = m_p^2 + 2 m_p eps_prime, proton mass; a "
            "convenience column, read eps_prime instead",
            "proton_mass_GeV": f"{NUCLEON_MASS_GeV['proton']:.11f}",
            "neutron_mass_GeV": f"{NUCLEON_MASS_GeV['neutron']:.11f}",
            "proton_threshold_GeV": f"{thresholds['proton']:.12g}",
            "neutron_threshold_GeV": f"{thresholds['neutron']:.12g}",
            "grid": "eps_k = min(threshold) * 10^(1/4000) * 10^(k/"
            f"{arguments.points_per_decade}), up to {MAXIMUM_ENERGY_GeV:g} GeV",
            "regenerate_with": "plotting/gamma-nucleon/generate_cross_sections.py",
        },
    )
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    print(f"wrote {path}\n  sha256 {digest}")
    return 0


def compare(path: Path, energies, columns) -> int:
    """Report how a freshly tabulated cross section differs from a file."""
    if not path.exists():
        print(f"{path}: missing")
        return 1
    stored = np.loadtxt(path, delimiter=",", comments="#", unpack=True)
    if stored.shape[1] != energies.size:
        print(f"{path.name}: {stored.shape[1]} rows, regenerated {energies.size}")
        return 1
    print(f"{path.name}: max |d eps'| = {np.abs(stored[0]/energies - 1).max():.2e}")
    for index, nucleon in enumerate(NUCLEONS):
        fresh = columns[nucleon]
        ok = (stored[2 + index] > 0) & (fresh > 0)
        print(
            f"  sigma_{nucleon}: max |rel| = "
            f"{np.abs(fresh[ok]/stored[2 + index][ok] - 1).max():.2e} over {ok.sum()} nodes"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
