#!/usr/bin/env python3
"""Test `SophiaFitPhotoPionInelasticity` against SOPHIA run through chromo.

The script runs three groups of checks and prints a per-point comparison:

1. *source* -- the four constants are read out of
   `src/sophia_fit_inelasticity.cpp`, so the numbers under test are the ones the
   library ships, and the expression there still matches the Python mirror.
2. *shape* -- properties the fit must have on its own: bounded between zero and
   its plateau, increasing, and flattening at high energy.
3. *agreement* -- the fit against the measured SOPHIA inelasticity, point by
   point, with the largest relative deviation compared against `--tolerance`.

With `--boost-check` it also re-derives the measured inelasticity through an
explicit Lorentz boost, verifying the light-cone shortcut the measurement uses
instead of taking it on trust. That needs chromo; everything else runs from the
stored measurement table.

    ./test_sophia_fit.py                     # against measurements/
    ./test_sophia_fit.py --tolerance 0.10    # demand 10% agreement
    ./test_sophia_fit.py --boost-check       # also verify the kinematics
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np

from gnuprop_fit import FitSourceError, mean_inelasticity, read_fit_parameters
from sophia_inelasticity import GeV, read_measurements

MEASUREMENTS = Path(__file__).resolve().parent / "measurements"

PASS = "ok"
FAIL = "FAILED"


class Report:
    """Collects check outcomes and prints them as they happen."""

    def __init__(self) -> None:
        self.failures = 0

    def check(self, description: str, condition: bool, detail: str = "") -> bool:
        status = PASS if condition else FAIL
        suffix = f"  ({detail})" if detail else ""
        print(f"  [{status:>6}] {description}{suffix}")
        if not condition:
            self.failures += 1
        return condition


def check_source(report: Report):
    print("source")
    try:
        parameters = read_fit_parameters()
    except FitSourceError as error:
        report.check("the C++ source matches the Python mirror", False, str(error))
        return None
    report.check(
        "constants read from the C++ source",
        True,
        f"from {parameters.source.relative_to(Path(__file__).resolve().parents[2])}",
    )
    report.check(
        "model identifier", parameters.model_id == "SOPHIAfit-inelasticity-v1",
        parameters.model_id,
    )
    print(f"           {parameters.summary()}")
    return parameters


def check_shape(report: Report, parameters) -> None:
    print("shape")
    energy = np.geomspace(1.0e8, 1.0e17, 4096)
    kappa = mean_inelasticity(energy, parameters)
    # The fit reaches its plateau to within one ulp well before the top of this
    # range, so the monotonicity checks are stated to round-off rather than
    # exactly: on the flat part neighbouring values may differ in the last bit.
    round_off = 8.0 * np.finfo(float).eps * parameters.plateau
    # "Rising" is only a statement about the part of the curve that has not yet
    # converged onto the plateau; past one part in 1e9 the increments are below
    # what double precision resolves.
    margin = 1.0e-9
    below = kappa < parameters.plateau * (1.0 - margin)

    report.check("bounded above zero", bool(np.all(kappa > 0.0)))
    report.check(
        "bounded by the plateau",
        bool(np.all(kappa <= parameters.plateau + round_off)),
        f"plateau {parameters.plateau:g}, largest excess "
        f"{max(0.0, float(kappa.max() - parameters.plateau)):.1e}",
    )
    report.check(
        f"strictly increasing while more than {margin:g} below the plateau",
        bool(np.all(np.diff(kappa[below]) > 0.0)),
        f"{int(below.sum())} of {kappa.size} sampled energies, "
        f"up to {energy[below][-1]:.3g} eV",
    )
    report.check(
        "never decreasing",
        bool(np.all(np.diff(kappa) >= -round_off)),
        f"most negative step {float(np.diff(kappa).min()):.1e}",
    )
    report.check(
        "flat at high energy",
        abs(kappa[-1] / parameters.plateau - 1.0) < 1.0e-6,
        f"kappa(1e17 eV) = {kappa[-1]:.6f}",
    )


def check_agreement(
    report: Report, parameters, path: Path, leading: str, tolerance: float,
    minimum_energy_GeV: float,
) -> None:
    print(f"agreement with {path.name}")
    table, metadata = read_measurements(path)
    energy = table["rest_frame_photon_energy_eV"]
    measured = table[f"kappa_{leading}"]
    error = table[f"kappa_{leading}_error"]
    fit = mean_inelasticity(energy, parameters)
    deviation = fit / measured - 1.0

    selected = energy >= minimum_energy_GeV * GeV
    if not selected.any():
        report.check("the table covers the requested range", False)
        return

    has_percentiles = f"kappa_{leading}_p16" in table.dtype.names
    if has_percentiles:
        spread = 0.5 * (
            table[f"kappa_{leading}_p84"] - table[f"kappa_{leading}_p16"]
        )
        median = table[f"kappa_{leading}_p50"]
    else:
        spread = np.full(energy.shape, np.nan)
        median = np.full(energy.shape, np.nan)

    print(f"           generator: {metadata.get('generator', 'unknown')}")
    print(f"           events per point: {metadata.get('events_per_point', '?')}")
    print(f"           leading particle: {leading}")
    print()
    print(
        f"    {'eps_rf [GeV]':>13} {'SOPHIA':>9} {'error':>8} {'p84-p16':>9} "
        f"{'fit':>9} {'fit/SOPHIA-1':>13} {'pulls':>7}"
    )
    for index in np.flatnonzero(selected):
        pull = (fit[index] - measured[index]) / error[index] if error[index] else np.nan
        print(
            f"    {energy[index] / GeV:13.5g} {measured[index]:9.4f} "
            f"{error[index]:8.4f} {2.0 * spread[index]:9.4f} {fit[index]:9.4f} "
            f"{100.0 * deviation[index]:12.1f}% {pull:7.1f}"
        )
    print()
    if np.all(np.isfinite(spread[selected])):
        relative = spread[selected] / median[selected]
        print(
            "           single-interaction spread: half the 16-84 percentile "
            f"range over the median,\n           from {relative.min():.2f} to "
            f"{relative.max():.2f}"
        )

    worst = int(np.argmax(np.abs(deviation[selected])))
    worst_index = np.flatnonzero(selected)[worst]
    largest = abs(deviation[worst_index])
    rms = float(np.sqrt(np.mean(deviation[selected] ** 2)))
    report.check(
        f"largest deviation within {100.0 * tolerance:g}%",
        largest <= tolerance,
        f"{100.0 * largest:.1f}% at eps' = {energy[worst_index] / GeV:.4g} GeV",
    )
    report.check(
        "the fit is not biased away from the plateau",
        abs(deviation[selected][-1]) <= 2.0 * tolerance,
        f"{100.0 * deviation[selected][-1]:.1f}% at the top of the grid",
    )
    print(f"           rms deviation over {int(selected.sum())} points: {100.0 * rms:.1f}%")


def check_boost(report: Report, energies_GeV, events: int, seed: int) -> None:
    print("kinematics")
    from sophia_inelasticity import SophiaInelasticity, SophiaUnavailable

    try:
        sophia = SophiaInelasticity("proton", seed=seed)
    except SophiaUnavailable as error:
        report.check("chromo can run SOPHIA", False, str(error))
        return

    factors = (1.0e2, 1.0e4, 1.0e6)
    for energy_GeV in energies_GeV:
        light_cone, boosted = sophia.boost_comparison(
            energy_GeV * GeV, events, factors
        )
        differences = [abs(boosted[factor] - light_cone) for factor in factors]
        # The boost differs from the light-cone limit at order 1/Gamma^2, so
        # every factor of 100 in Gamma must buy four orders of magnitude.
        converging = all(
            differences[i + 1] < differences[i] / 1.0e3
            for i in range(len(differences) - 1)
        )
        report.check(
            f"boosted inelasticity converges at eps' = {energy_GeV:g} GeV",
            converging and differences[-1] < 1.0e-9,
            f"kappa = {light_cone:.6f}, |diff| = "
            + ", ".join(f"{value:.1e}" for value in differences),
        )


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--measurements",
        default=None,
        help="measured table (default: measurements/sophia-inelasticity-TARGET.txt)",
    )
    parser.add_argument(
        "--target", default="proton", choices=("proton", "neutron"),
        help="which measured table to use (default: proton)",
    )
    parser.add_argument(
        "--leading",
        default="baryon",
        choices=("baryon", "nucleon"),
        help="follow the leading baryon or the leading nucleon (default: baryon)",
    )
    parser.add_argument(
        "--tolerance",
        type=float,
        default=0.30,
        help="largest tolerated |fit/SOPHIA - 1| (default: 0.30)",
    )
    parser.add_argument(
        "--min-energy",
        type=float,
        default=0.15,
        help="ignore grid points below this rest-frame energy in GeV",
    )
    parser.add_argument(
        "--boost-check",
        action="store_true",
        help="also verify the light-cone kinematics with explicit boosts (needs chromo)",
    )
    parser.add_argument(
        "--boost-events", type=int, default=2000, help="events per boost check"
    )
    parser.add_argument("--seed", type=int, default=4321, help="boost-check seed")
    arguments = parser.parse_args(argv)

    report = Report()
    parameters = check_source(report)
    if parameters is None:
        return 1
    print()
    check_shape(report, parameters)
    print()

    path = (
        Path(arguments.measurements)
        if arguments.measurements
        else MEASUREMENTS / f"sophia-inelasticity-{arguments.target}.txt"
    )
    if path.exists():
        check_agreement(
            report,
            parameters,
            path,
            arguments.leading,
            arguments.tolerance,
            arguments.min_energy,
        )
    else:
        print(f"agreement with {path.name}")
        print(
            f"  [{'skip':>6}] no measured table at {path}; "
            "run ./measure_inelasticity.py first"
        )
    print()

    if arguments.boost_check:
        check_boost(report, (0.3, 6.0, 1000.0), arguments.boost_events, arguments.seed)
        print()

    if report.failures:
        print(f"{report.failures} check(s) failed")
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
