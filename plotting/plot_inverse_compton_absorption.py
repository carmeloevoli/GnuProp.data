#!/usr/bin/env python3
"""Plot inverse-Compton electron/positron scattering mean free paths.

Left panel: CMB, both EBL alternatives, Nitu2021 radio, and one complete
CMB+EBL+radio target at a selected redshift. Right panel: the complete target
at several redshifts. The rate is per lepton and applies unchanged to an
electron-plus-positron distribution.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib.pyplot as plt
import numpy as np

from gnuprop_data import InverseComptonAbsorptionTable
from gnuprop_data.cli import add_common_arguments, resolve_table
from gnuprop_data.schemas import EBL_LABELS
from gnuprop_data.style import savefig, set_axes
from gnuprop_data.units import loss_length_Mpc

ENERGY_LIMITS = (1.0e9, 1.0e23)
LENGTH_LIMITS = (1.0e-4, 1.0e9)


def plot_components(
    ax, table: InverseComptonAbsorptionTable, redshift: float, ebl_model: str
) -> None:
    energy = np.geomspace(*ENERGY_LIMITS, 512)
    for component, style, color in (
        ("cmb", "--", "tab:blue"),
        ("saldana2021", ":", "tab:green"),
        ("dominguez2011", ":", "tab:orange"),
        ("nitu2021", "-.", "tab:purple"),
    ):
        ax.plot(
            energy,
            loss_length_Mpc(table.rate(component, energy, redshift)),
            style,
            color=color,
            label=EBL_LABELS[component],
        )
    ax.plot(
        energy,
        loss_length_Mpc(table.rate_total(ebl_model, energy, redshift)),
        "-",
        color="black",
        label=f"CMB + {EBL_LABELS[ebl_model]} + Nitu21 radio",
    )
    set_axes(
        ax,
        r"$E_{e^\pm}$ [eV]",
        r"$c / \Gamma_{\rm IC}$ [Mpc]",
        xlim=ENERGY_LIMITS,
        ylim=LENGTH_LIMITS,
    )
    ax.legend(title=rf"inverse Compton, $z={redshift:g}$", fontsize=14)


def plot_redshifts(
    ax, table: InverseComptonAbsorptionTable, redshifts, ebl_model: str
) -> None:
    energy = np.geomspace(*ENERGY_LIMITS, 512)
    colors = plt.cm.viridis(np.linspace(0.0, 0.85, len(redshifts)))
    for redshift, color in zip(redshifts, colors):
        ax.plot(
            energy,
            loss_length_Mpc(table.rate_total(ebl_model, energy, redshift)),
            color=color,
            label=rf"$z={redshift:g}$",
        )
    set_axes(
        ax,
        r"$E_{e^\pm}$ [eV]",
        r"$c / \Gamma_{\rm IC}$ [Mpc]",
        xlim=ENERGY_LIMITS,
        ylim=LENGTH_LIMITS,
    )
    ax.legend(
        title=f"CMB + {EBL_LABELS[ebl_model]} + Nitu21 radio", fontsize=14
    )


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    add_common_arguments(
        parser,
        "inverse-compton-absorption-rate.gpd",
        "08_inverse_compton_absorption.pdf",
    )
    parser.add_argument(
        "--ebl-model",
        default="dominguez2011",
        choices=("dominguez2011", "saldana2021"),
        help="EBL model included in the complete target",
    )
    parser.add_argument(
        "--redshift", type=float, default=0.0, help="redshift of the left panel"
    )
    parser.add_argument(
        "--redshifts",
        type=float,
        nargs="+",
        default=(0.0, 0.5, 1.0, 2.0, 3.0),
        help="redshifts of the right panel",
    )
    arguments = parser.parse_args(argv)

    path = resolve_table(arguments)
    table = InverseComptonAbsorptionTable.read(path)
    print(f"read {path}")

    figure, axes = plt.subplots(1, 2, figsize=(16.0, 6.8))
    plot_components(axes[0], table, arguments.redshift, arguments.ebl_model)
    plot_redshifts(axes[1], table, arguments.redshifts, arguments.ebl_model)
    savefig(figure, arguments.output)
    if arguments.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
