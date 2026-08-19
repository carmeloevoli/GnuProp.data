#!/usr/bin/env python3
"""Generate the canonical photopion inelasticity table for GnuProp.data.

Runs SOPHIA through chromo on a dense grid and writes the measured mean
inelasticity straight to `data/inelasticity_photopion_sophia.txt`. No fit is
involved: the table replaces the four-parameter curve that used to live in
`src/sophia_fit_inelasticity.cpp`, which was 7.7% low at the plateau and 22% low
around the Delta resonance.

    ./generate_inelasticity.py --jobs 12          # the production table
    ./generate_inelasticity.py --compare ../../data/inelasticity_photopion_sophia.txt

The grid spans the cross section's own domain, so every node the loss integral
can reach is measured rather than extrapolated. See `sophia_inelasticity.py`
for the definition of kappa and for the two chromo details it works around.
"""

from __future__ import annotations

import argparse
import hashlib
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np

from sophia_inelasticity import GeV, SophiaUnavailable, parallel_scan

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
DATA_DIRECTORY = REPOSITORY_ROOT / "data"
CROSS_SECTION = DATA_DIRECTORY / "xsecs_photopion_sophia.txt"
OUTPUT_NAME = "inelasticity_photopion_sophia.txt"

POINTS_PER_DECADE = 40


def cross_section_domain() -> tuple:
    """The rest-frame energy range over which any cross section is non-zero."""
    eps, _, sigma_p, sigma_n = np.loadtxt(
        CROSS_SECTION, delimiter=",", comments="#", unpack=True
    )
    live = (sigma_p > 0.0) | (sigma_n > 0.0)
    return float(eps[live][0]), float(eps[live][-1])


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--events", type=int, default=100000, help="events per node (default: 100000)"
    )
    parser.add_argument(
        "--points-per-decade",
        type=int,
        default=POINTS_PER_DECADE,
        help=f"grid density (default: {POINTS_PER_DECADE})",
    )
    parser.add_argument(
        "--jobs", type=int, default=1, help="processes to split the grid across"
    )
    parser.add_argument(
        "--seed", type=int, default=12345, help="generator seed (default: 12345)"
    )
    parser.add_argument(
        "-o", "--output-dir", default=None, help=f"where to write (default: {DATA_DIRECTORY})"
    )
    parser.add_argument(
        "--compare", default=None, metavar="FILE", help="compare with an existing table"
    )
    parser.add_argument("--quiet", action="store_true", help="no per-node progress")
    arguments = parser.parse_args(argv)

    low, high = cross_section_domain()
    step = math.log(10.0) / arguments.points_per_decade
    # Round the node count up so the last node sits at or above the top of the
    # cross-section domain: the C++ clamps outside the table, and clamping
    # should never happen where the cross section is still non-zero.
    count = int(math.ceil(math.log(high / low) / step)) + 1
    energies = low * np.exp(step * np.arange(count)) * GeV
    total = count * arguments.events
    print(
        f"inelasticity grid: {count} nodes over the cross-section domain "
        f"[{low:.6g}, {high:.6g}] GeV, {arguments.points_per_decade}/decade"
    )
    print(f"  {arguments.events} events per node, {total} in total")

    import time

    started = time.time()
    try:
        measurements, ratio = parallel_scan(
            "proton",
            energies,
            arguments.events,
            jobs=arguments.jobs,
            seed=arguments.seed,
            progress=not arguments.quiet,
        )
    except SophiaUnavailable as error:
        print(f"generate_inelasticity: {error}", file=sys.stderr)
        return 1
    elapsed = time.time() - started

    grid = np.array([m.rest_frame_photon_energy_eV for m in measurements]) / GeV
    kappa = np.array([m.kappa_nucleon for m in measurements])
    error = np.array([m.kappa_nucleon_error for m in measurements])
    print(
        f"  done in {elapsed:.0f} s; kappa from {kappa.min():.4f} to {kappa.max():.4f}, "
        f"largest relative error {np.max(error / kappa) * 100:.2f}%"
    )

    if arguments.compare:
        stored = np.loadtxt(
            arguments.compare, delimiter=",", comments="#", unpack=True
        )
        if stored.shape[1] != grid.size:
            print(f"{arguments.compare}: {stored.shape[1]} rows, regenerated {grid.size}")
            return 1
        pull = (kappa - stored[1]) / np.hypot(error, stored[2])
        print(
            f"{Path(arguments.compare).name}: max |pull| = {np.abs(pull).max():.2f}, "
            f"max |rel| = {np.abs(kappa / stored[1] - 1).max():.2e}"
        )
        return 0

    import chromo

    directory = Path(arguments.output_dir) if arguments.output_dir else DATA_DIRECTORY
    path = directory / OUTPUT_NAME
    path.parent.mkdir(parents=True, exist_ok=True)
    header = {
        "quantity": "mean photopion inelasticity of the leading final-state baryon",
        "definition": "kappa = 1 - (E - p_z)_leading / (E - p_z)_nucleon, the "
        "lab-frame energy lost per interaction in the Gamma -> infinity limit",
        "energy_convention": "eps_prime is the photon energy in the nucleon rest frame",
        "generator": f"SOPHIA 2.0 via chromo {chromo.__version__}",
        "projectile": "measured on protons and applied to neutrons as well, "
        "because chromo cannot generate photon-neutron events",
        "hyperons": "decayed, so the leading baryon is always a nucleon",
        "leading_particle": "baryon number +1, largest E - p_z",
        "events_per_node": str(arguments.events),
        "seed": str(arguments.seed),
        "jobs": str(arguments.jobs),
        "grid": f"{arguments.points_per_decade} points per decade over the "
        "cross-section domain",
        "uncertainty": "standard error of the mean",
        "regenerate_with": "plotting/gamma-nucleon/generate_inelasticity.py",
    }
    lines = [f"# {key}: {value}" for key, value in header.items()]
    lines.append("# columns: eps_prime [GeV], kappa, kappa_error")
    for e, k, d in zip(grid, kappa, error):
        lines.append(f"{e:.12e}, {k:.12e}, {d:.12e}")
    path.write_text("\n".join(lines) + "\n")
    print(f"wrote {path}\n  sha256 {hashlib.sha256(path.read_bytes()).hexdigest()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
