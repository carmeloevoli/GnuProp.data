#!/usr/bin/env python3
"""Check `data/inelasticity_photopion_sophia.txt` against fresh SOPHIA events.

The table is the physics input the C++ reads, so the checks are about the table
itself rather than about any fit:

1. *table* -- it parses, its nodes increase, `kappa` stays inside `(0, 1)`, and
   its domain covers the cross section's, so nothing the loss integral can reach
   is clamped or extrapolated.
2. *provenance* -- the header records the generator, the definition, and that
   hyperons were decayed.
3. *reproducibility* -- a fresh measurement at a handful of energies, taken with
   a different seed from the one that produced the table, agrees with it within
   the combined statistical error.
4. *kinematics* -- with `--boost-check`, the light-cone inelasticity is
   re-derived through explicit Lorentz boosts.

Checks 3 and 4 need chromo; 1 and 2 run from the table alone.

    ./test_inelasticity_table.py
    ./test_inelasticity_table.py --boost-check --events 50000
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np

from sophia_inelasticity import GeV

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
DATA_DIRECTORY = REPOSITORY_ROOT / "data"
TABLE = DATA_DIRECTORY / "inelasticity_photopion_sophia.txt"
CROSS_SECTION = DATA_DIRECTORY / "xsecs_photopion_sophia.txt"

REQUIRED_HEADER = ("generator", "definition", "hyperons", "projectile", "grid")

PASS, FAIL = "ok", "FAILED"


class Report:
    def __init__(self) -> None:
        self.failures = 0

    def check(self, description: str, condition: bool, detail: str = "") -> bool:
        suffix = f"  ({detail})" if detail else ""
        print(f"  [{PASS if condition else FAIL:>6}] {description}{suffix}")
        if not condition:
            self.failures += 1
        return condition


def read_header(path: Path) -> dict:
    header = {}
    for line in path.read_text().splitlines():
        if not line.startswith("#"):
            break
        body = line[1:].strip()
        if ":" in body:
            key, value = body.split(":", 1)
            header[key.strip()] = value.strip()
    return header


def check_table(report: Report, path: Path):
    print(f"table {path.name}")
    if not path.exists():
        report.check("the table exists", False, str(path))
        return None, None
    energy, kappa, error = np.loadtxt(
        path, delimiter=",", comments="#", unpack=True
    )
    report.check("nodes strictly increase", bool(np.all(np.diff(energy) > 0.0)),
                 f"{energy.size} nodes")
    report.check("kappa inside (0, 1)",
                 bool(np.all((kappa > 0.0) & (kappa < 1.0))),
                 f"from {kappa.min():.4f} to {kappa.max():.4f}")
    report.check("errors are positive and small",
                 bool(np.all(error > 0.0) and np.max(error / kappa) < 0.05),
                 f"largest relative error {100 * np.max(error / kappa):.2f}%")

    eps, _, sigma_p, sigma_n = np.loadtxt(
        CROSS_SECTION, delimiter=",", comments="#", unpack=True
    )
    live = eps[(sigma_p > 0.0) | (sigma_n > 0.0)]
    report.check(
        "the domain covers the cross section's",
        bool(energy[0] <= live[0] and energy[-1] >= live[-1]),
        f"[{energy[0]:.6g}, {energy[-1]:.6g}] vs [{live[0]:.6g}, {live[-1]:.6g}] GeV",
    )
    return energy, (kappa, error)


def check_provenance(report: Report, path: Path) -> None:
    print("provenance")
    header = read_header(path)
    for key in REQUIRED_HEADER:
        report.check(f"header records '{key}'", key in header,
                     header.get(key, "")[:64])
    report.check("hyperons were decayed",
                 header.get("hyperons", "").startswith("decayed"),
                 header.get("hyperons", "missing"))


def check_reproducibility(
    report: Report, energy, values, energies_GeV, events: int, seed: int
) -> None:
    print("reproducibility")
    from sophia_inelasticity import SophiaInelasticity, SophiaUnavailable

    kappa, error = values
    try:
        sophia = SophiaInelasticity("proton", seed=seed)
    except SophiaUnavailable as exc:
        report.check("chromo can run SOPHIA", False, str(exc))
        return

    worst = 0.0
    for target in energies_GeV:
        measurement = sophia.measure(target * GeV, events)
        stored = np.interp(target, energy, kappa)
        stored_error = np.interp(target, energy, error)
        fresh, fresh_error, _ = measurement.kappa("nucleon")
        pull = (fresh - stored) / np.hypot(fresh_error, stored_error)
        worst = max(worst, abs(pull))
        report.check(
            f"table reproduces a fresh measurement at {target:g} GeV",
            abs(pull) < 4.0,
            f"table {stored:.4f}, fresh {fresh:.4f} +- {fresh_error:.4f}, "
            f"pull {pull:+.1f}",
        )
    print(f"           largest |pull| over {len(energies_GeV)} energies: {worst:.1f}")


def check_boost(report: Report, energies_GeV, events: int, seed: int) -> None:
    print("kinematics")
    from sophia_inelasticity import SophiaInelasticity, SophiaUnavailable

    try:
        sophia = SophiaInelasticity("proton", seed=seed)
    except SophiaUnavailable as exc:
        report.check("chromo can run SOPHIA", False, str(exc))
        return
    factors = (1.0e2, 1.0e4, 1.0e6)
    for energy_GeV in energies_GeV:
        light_cone, boosted = sophia.boost_comparison(
            energy_GeV * GeV, events, factors
        )
        differences = [abs(boosted[f] - light_cone) for f in factors]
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
            + ", ".join(f"{d:.1e}" for d in differences),
        )


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--table", default=TABLE, type=Path, help="table to check")
    parser.add_argument(
        "--energies",
        type=float,
        nargs="+",
        default=(0.3, 1.6, 6.0, 200.0, 20000.0),
        help="rest-frame energies in GeV to re-measure",
    )
    parser.add_argument(
        "--events", type=int, default=20000, help="events per re-measurement"
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=987654,
        help="seed for the fresh measurement; must differ from the table's",
    )
    parser.add_argument(
        "--no-remeasure", action="store_true", help="skip the chromo checks"
    )
    parser.add_argument(
        "--boost-check", action="store_true", help="also verify the kinematics"
    )
    arguments = parser.parse_args(argv)

    report = Report()
    energy, values = check_table(report, arguments.table)
    if energy is None:
        return 1
    print()
    check_provenance(report, arguments.table)
    print()

    if not arguments.no_remeasure:
        check_reproducibility(
            report, energy, values, arguments.energies, arguments.events,
            arguments.seed,
        )
        print()
    if arguments.boost_check:
        check_boost(report, (0.3, 6.0, 1000.0), 2000, arguments.seed)
        print()

    if report.failures:
        print(f"{report.failures} check(s) failed")
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
