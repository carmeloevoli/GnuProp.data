#!/usr/bin/env python3
"""Plot the canonical target photon fields under ``data/``.

Left panel: ``E^2 dn/dE`` at ``z=0`` for the analytic CMB, analytic Nitu2021
radio background, and both converted EBL models.

Right panel: how one EBL model evolves with redshift.  The tabulated densities
are already physical at their redshift and the energy axis is the local proper
photon energy, so nothing here is shifted a second time.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib.pyplot as plt
import numpy as np

from gnuprop_data import (
    DATA_DIRECTORY,
    cmb_spectral_number_density,
    nitu2021_spectral_number_density,
)
from gnuprop_data.style import savefig, set_axes, use_style
from gnuprop_data.textio import read_photon_field

ENERGY_LIMITS = (1.0e-12, 1.0e2)
DENSITY_LIMITS = (1.0e-10, 1.0e1)

MODELS = {
    "dominguez2011": ("ebl_Dominguez2011_fiducial.txt", "Dominguez 2011"),
    "saldana2021": ("ebl_Saldana2021_fiducial.txt", "Saldana-Lopez 2021"),
}


def plot_models(ax, fields, redshift: float) -> None:
    energy = np.geomspace(*ENERGY_LIMITS, 512)
    ax.plot(
        energy,
        energy**2 * cmb_spectral_number_density(energy, redshift),
        color="tab:red",
        label="CMB",
    )
    ax.plot(
        energy,
        energy**2 * nitu2021_spectral_number_density(energy, redshift),
        color="tab:blue",
        label="radio (Nitu 2021)",
    )
    for (label, field), color in zip(fields, ("tab:green", "tab:orange")):
        model_energy, density = field.row(redshift)
        ax.plot(model_energy, model_energy**2 * density, color=color, label=label)
    set_axes(
        ax,
        r"$\epsilon$ [eV]",
        r"$\epsilon^2\, dn/d\epsilon$ [eV cm$^{-3}$]",
        xlim=ENERGY_LIMITS,
        ylim=DENSITY_LIMITS,
    )
    ax.legend(title=f"$z = {redshift:g}$")


def plot_evolution(ax, label: str, field, redshifts) -> None:
    colors = plt.cm.viridis(np.linspace(0.0, 0.8, len(redshifts)))
    for redshift, color in zip(redshifts, colors):
        index = int(np.argmin(np.abs(field.redshift - redshift)))
        energy, density = field.row(redshift)
        ax.plot(
            energy,
            energy**2 * density,
            color=color,
            label=f"$z = {field.redshift[index]:g}$",
        )
    set_axes(
        ax,
        r"$\epsilon$ [eV]",
        r"$\epsilon^2\, dn/d\epsilon$ [eV cm$^{-3}$]",
        xlim=ENERGY_LIMITS,
        ylim=DENSITY_LIMITS,
    )
    ax.legend(title=label, fontsize=16, loc="upper left")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--data-dir",
        default=DATA_DIRECTORY,
        type=Path,
        help=f"canonical input directory (default: {DATA_DIRECTORY})",
    )
    parser.add_argument(
        "--ebl-model",
        default="dominguez2011",
        choices=tuple(MODELS),
        help="EBL model shown in the right panel (default: dominguez2011)",
    )
    parser.add_argument(
        "--redshift", type=float, default=0.0, help="redshift of the left panel"
    )
    parser.add_argument(
        "--redshifts",
        type=float,
        nargs="+",
        default=(0.0, 0.5, 1.0, 2.0, 3.0),
        help="redshifts of the right panel; each snaps to a tabulated node",
    )
    parser.add_argument(
        "-o", "--output", default="photon_fields.pdf", help="figure file"
    )
    parser.add_argument(
        "--no-usetex",
        action="store_true",
        help="render labels with Matplotlib's mathtext instead of LaTeX",
    )
    parser.add_argument("--show", action="store_true", help="open a window")
    arguments = parser.parse_args(argv)

    use_style(usetex=False if arguments.no_usetex else None)
    fields = []
    for key, (filename, label) in MODELS.items():
        path = Path(arguments.data_dir) / filename
        fields.append((label, read_photon_field(path)))
        print(f"read {path}")

    figure, axes = plt.subplots(1, 2, figsize=(16.0, 6.8))
    plot_models(axes[0], fields, arguments.redshift)
    selected = list(MODELS).index(arguments.ebl_model)
    plot_evolution(
        axes[1], fields[selected][0], fields[selected][1], arguments.redshifts
    )
    savefig(figure, arguments.output)
    if arguments.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
