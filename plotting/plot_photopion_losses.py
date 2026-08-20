#!/usr/bin/env python3
"""Plot nucleon photopion continuous losses from a photopion-continuous-loss-v1 table.

Left panel: the loss length ``c/beta`` at ``z=0``, split into its CMB and EBL
components for protons, with the neutron total for comparison.  Right panel:
how the proton total moves with redshift.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import matplotlib.pyplot as plt
import numpy as np

from gnuprop_data import PhotoPionLossTable
from gnuprop_data.cli import add_common_arguments, resolve_table
from gnuprop_data.style import savefig, set_axes
from gnuprop_data.units import loss_length_Mpc

ENERGY_LIMITS = (1.0e17, 1.0e23)
LENGTH_LIMITS = (1.0, 1.0e6)


def plot_components(ax, table: PhotoPionLossTable, redshift: float) -> None:
    energy = np.geomspace(*ENERGY_LIMITS, 512)
    for component, style, label in (
        ("cmb", "--", "CMB"),
        ("ebl", ":", "EBL"),
        ("total", "-", "total"),
    ):
        ax.plot(
            energy,
            loss_length_Mpc(table.beta("proton", component, energy, redshift)),
            style,
            color="tab:blue",
            label=f"proton, {label}",
        )
    # The neutron total sits almost exactly on the proton total; dash it so both
    # curves stay readable.
    ax.plot(
        energy,
        loss_length_Mpc(table.beta("neutron", "total", energy, redshift)),
        "-.",
        color="tab:red",
        label="neutron, total",
    )
    set_axes(
        ax,
        r"$E$ [eV]",
        r"$c / \beta$ [Mpc]",
        xlim=ENERGY_LIMITS,
        ylim=LENGTH_LIMITS,
    )
    ax.legend(title=f"$z = {redshift:g}$")


def plot_redshifts(ax, table: PhotoPionLossTable, redshifts) -> None:
    energy = np.geomspace(*ENERGY_LIMITS, 512)
    colors = plt.cm.viridis(np.linspace(0.0, 0.85, len(redshifts)))
    for redshift, color in zip(redshifts, colors):
        ax.plot(
            energy,
            loss_length_Mpc(table.beta("proton", "total", energy, redshift)),
            color=color,
            label=f"$z = {redshift:g}$",
        )
    set_axes(
        ax,
        r"$E$ [eV]",
        r"$c / \beta$ [Mpc]",
        xlim=ENERGY_LIMITS,
        ylim=LENGTH_LIMITS,
    )
    ax.legend(title="proton, total")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    add_common_arguments(
        parser, "photopion-continuous-loss.gpd", "photopion_losses.pdf"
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
    table = PhotoPionLossTable.read(path)
    print(f"read {path}")

    figure, axes = plt.subplots(1, 2, figsize=(16.0, 6.8))
    plot_components(axes[0], table, arguments.redshift)
    plot_redshifts(axes[1], table, arguments.redshifts)
    savefig(figure, arguments.output)
    if arguments.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
