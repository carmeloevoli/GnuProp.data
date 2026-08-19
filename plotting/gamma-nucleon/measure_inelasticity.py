#!/usr/bin/env python3
"""Measure the mean photopion inelasticity with SOPHIA 2.0 through chromo.

Scans a logarithmic grid of rest-frame photon energies and writes the averaged
inelasticity to a text table under `measurements/`, which
`test_sophia_fit.py` and `plot_inelasticity.py` then read.

    ./measure_inelasticity.py                       # proton, the default grid
    ./measure_inelasticity.py --events 50000        # tighter error bars
    ./measure_inelasticity.py --nodes 60 --events 200000 --jobs 10

The generator is Fortran with global state, so one process handles one target
nucleon. chromo 0.10.1 cannot start SOPHIA for a neutron target at all; the
shipped fit has no projectile dependence, so the proton scan is what the
comparison needs.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from sophia_inelasticity import (
    GeV,
    SophiaUnavailable,
    logarithmic_grid,
    parallel_scan,
    threshold_energy_eV,
    write_measurements,
)

MEASUREMENTS = Path(__file__).resolve().parent / "measurements"


def default_output(target: str) -> Path:
    return MEASUREMENTS / f"sophia-inelasticity-{target}.txt"


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--target",
        default="proton",
        choices=("proton", "neutron"),
        help="target nucleon (default: proton)",
    )
    parser.add_argument(
        "--events",
        type=int,
        default=20000,
        help="events per grid point (default: 20000)",
    )
    parser.add_argument(
        "--nodes", type=int, default=40, help="grid points (default: 40)"
    )
    parser.add_argument(
        "--min-energy",
        type=float,
        default=0.15,
        help="lowest rest-frame photon energy in GeV (default: 0.15)",
    )
    parser.add_argument(
        "--max-energy",
        type=float,
        default=1.0e6,
        help="highest rest-frame photon energy in GeV (default: 1e6)",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=1,
        help="processes to split the energy grid across (default: 1). One "
        "generator per process is a hard SOPHIA constraint, so more jobs means "
        "fewer energies each, and each job gets its own seed",
    )
    parser.add_argument(
        "--keep-hyperons",
        action="store_true",
        help="leave hyperons stable in the final state. They decay by default: "
        "their lab decay length is ~1e-9 Mpc, so a propagation code sees the "
        "daughter nucleon, and with them decayed the leading baryon and the "
        "leading nucleon are the same particle",
    )
    parser.add_argument(
        "--seed", type=int, default=12345, help="generator seed (default: 12345)"
    )
    parser.add_argument(
        "-o", "--output", default=None, help="output table (default: measurements/)"
    )
    parser.add_argument("--quiet", action="store_true", help="no per-point progress")
    arguments = parser.parse_args(argv)

    threshold = threshold_energy_eV(arguments.target) / GeV
    if arguments.min_energy <= threshold:
        parser.error(
            f"--min-energy must exceed the photopion threshold of "
            f"{threshold:.6g} GeV"
        )

    energies = logarithmic_grid(
        arguments.min_energy * GeV, arguments.max_energy * GeV, arguments.nodes
    )
    total = arguments.nodes * arguments.events
    print(
        f"SOPHIA 2.0 via chromo: {arguments.target}, {arguments.nodes} energies, "
        f"{arguments.events} events each ({total} in total)"
    )
    print(f"  photopion threshold      {threshold:.6g} GeV")
    if arguments.jobs > 1:
        print(f"  processes                {arguments.jobs}")

    started = time.time()
    try:
        measurements, light_cone_ratio = parallel_scan(
            arguments.target,
            energies,
            arguments.events,
            jobs=arguments.jobs,
            seed=arguments.seed,
            progress=not arguments.quiet,
            decay_hyperons=not arguments.keep_hyperons,
        )
    except SophiaUnavailable as error:
        print(f"measure_inelasticity: {error}", file=sys.stderr)
        return 1
    elapsed = time.time() - started
    print(f"  incoming (E-p_z)/m_N     {light_cone_ratio:.9f}")

    import chromo

    output = Path(arguments.output) if arguments.output else default_output(
        arguments.target
    )
    write_measurements(
        output,
        measurements,
        {
            "quantity": "mean photopion inelasticity of the leading final-state baryon",
            "definition": "kappa = 1 - (E - p_z)_leading / (E - p_z)_nucleon, the "
            "lab-frame energy loss in the Gamma -> infinity limit; the leading "
            "particle carries baryon number +1",
            "hyperons": "decayed" if not arguments.keep_hyperons else "left stable",
            "energy_convention": "photon energy in the nucleon rest frame",
            "generator": f"SOPHIA 2.0 via chromo {chromo.__version__}",
            "target": arguments.target,
            "events_per_point": str(arguments.events),
            "seed": str(arguments.seed),
            "jobs": str(arguments.jobs),
            "incoming_light_cone_over_mass": f"{light_cone_ratio:.12f}",
            "threshold_GeV": f"{threshold:.9g}",
            "uncertainty": "standard error of the mean",
        },
    )
    print(
        f"wrote {output} ({len(measurements)} points, {elapsed:.1f} s, "
        f"{total / elapsed:.0f} events/s)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
