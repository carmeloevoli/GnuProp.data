#!/usr/bin/env python3
"""Plot proton Bethe-Heitler losses from a proton-pair-production-continuous-loss-v1 table.

Left panel: the loss length ``c/beta`` at ``z=0`` for the CMB and for each of
the two alternative EBL models, plus the CMB+EBL sum a propagation code would
actually use.  Passing ``--photopion`` overlays the photopion loss length from
its own table, giving the usual combined proton energy-loss figure.

Right panel: the redshift dependence of the CMB+EBL total.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import matplotlib.pyplot as plt
import numpy as np

from gnuprop_data import PhotoPionLossTable, ProtonPairProductionLossTable, find_table
from gnuprop_data.cli import add_common_arguments, resolve_table
from gnuprop_data.schemas import EBL_LABELS
from gnuprop_data.style import savefig, set_axes
from gnuprop_data.units import loss_length_Mpc

ENERGY_LIMITS = (1.0e17, 1.0e22)
LENGTH_LIMITS = (1.0, 1.0e6)


def plot_components(
    ax, table: ProtonPairProductionLossTable, redshift: float, ebl_model: str
) -> None:
    energy = np.geomspace(*ENERGY_LIMITS, 512)
    for component, style, color in (
        ("cmb", "--", "tab:blue"),
        ("saldana2021", ":", "tab:green"),
        ("dominguez2011", ":", "tab:orange"),
    ):
        ax.plot(
            energy,
            loss_length_Mpc(table.beta(component, energy, redshift)),
            style,
            color=color,
            label=EBL_LABELS[component],
        )
    ax.plot(
        energy,
        loss_length_Mpc(table.beta_total(ebl_model, energy, redshift)),
        "-",
        color="tab:blue",
        label=f"CMB + {EBL_LABELS[ebl_model]}",
    )
    set_axes(
        ax,
        r"$E_p$ [eV]",
        r"$c / \beta$ [Mpc]",
        xlim=ENERGY_LIMITS,
        ylim=LENGTH_LIMITS,
    )
    ax.legend(title=f"pair production, $z = {redshift:g}$", fontsize=16)


def overlay_photopion(ax, path: Path, redshift: float) -> None:
    photopion = PhotoPionLossTable.read(path)
    energy = np.geomspace(*ENERGY_LIMITS, 512)
    ax.plot(
        energy,
        loss_length_Mpc(photopion.beta("proton", "total", energy, redshift)),
        "-",
        color="tab:red",
        label="photopion, total",
    )
    ax.legend(title=f"proton losses, $z = {redshift:g}$", fontsize=16)


def plot_redshifts(
    ax, table: ProtonPairProductionLossTable, redshifts, ebl_model: str
) -> None:
    energy = np.geomspace(*ENERGY_LIMITS, 512)
    colors = plt.cm.viridis(np.linspace(0.0, 0.85, len(redshifts)))
    for redshift, color in zip(redshifts, colors):
        ax.plot(
            energy,
            loss_length_Mpc(table.beta_total(ebl_model, energy, redshift)),
            color=color,
            label=f"$z = {redshift:g}$",
        )
    set_axes(
        ax,
        r"$E_p$ [eV]",
        r"$c / \beta$ [Mpc]",
        xlim=ENERGY_LIMITS,
        ylim=LENGTH_LIMITS,
    )
    ax.legend(title=f"CMB + {EBL_LABELS[ebl_model]}", fontsize=16)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    add_common_arguments(
        parser, "proton-pair-production-loss.gpd", "pair_production_losses.pdf"
    )
    parser.add_argument(
        "--ebl-model",
        default="dominguez2011",
        choices=("dominguez2011", "saldana2021"),
        help="EBL model added to the CMB (default: dominguez2011)",
    )
    parser.add_argument(
        "--photopion",
        nargs="?",
        const="photopion-continuous-loss.gpd",
        default=None,
        metavar="TABLE",
        help="overlay the photopion loss length from this table",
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
    table = ProtonPairProductionLossTable.read(path)
    print(f"read {path}")

    figure, axes = plt.subplots(1, 2, figsize=(16.0, 6.8))
    plot_components(axes[0], table, arguments.redshift, arguments.ebl_model)
    if arguments.photopion is not None:
        try:
            overlay_photopion(
                axes[0], find_table(arguments.photopion), arguments.redshift
            )
        except FileNotFoundError as error:
            print(f"skipping the photopion overlay: {error}")
    plot_redshifts(axes[1], table, arguments.redshifts, arguments.ebl_model)
    savefig(figure, arguments.output)
    if arguments.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
