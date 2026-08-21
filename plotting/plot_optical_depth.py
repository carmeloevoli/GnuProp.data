#!/usr/bin/env python3
"""Plot gamma-ray attenuation from a gamma-gamma-optical-depth-v2 table.

Left panel: ``tau`` against observed energy at one source redshift, one curve
per background, plus their sum.  Separating them is the point: each background
owns a decade range of gamma-ray energy, set by its own photon energies through
the pair-production threshold, and the total is opaque wherever any one of them
is.  The colours match Figure 01, so a field there maps onto the opacity it
causes here.

Right panel: the gamma-ray horizon, the lowest observed energy at which ``tau``
reaches the requested level, against source redshift.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib.pyplot as plt
import numpy as np

from gnuprop_data import GammaGammaOpticalDepthTable
from gnuprop_data.cli import add_common_arguments, resolve_table
from gnuprop_data.schemas import EBL_LABELS, EBL_MODELS
from gnuprop_data.style import savefig, set_axes

ENERGY_LIMITS = (1.0e10, 1.0e22)
TAU_LIMITS = (1.0e-2, 1.0e7)
SHORT_LABELS = {
    "saldana2021": "Saldana-Lopez 2021",
    "dominguez2011": "Dominguez 2011",
}

#: one colour per background, matching Figure 01
COMPONENT_STYLE = {
    "cmb": ("tab:red", "CMB"),
    "nitu2021": ("tab:blue", "radio (Nitu 2021)"),
    "dominguez2011": ("tab:green", "EBL (Dominguez 2011)"),
    "saldana2021": ("tab:orange", "EBL (Saldana-Lopez 2021)"),
}


def plot_optical_depth(
    ax, table: GammaGammaOpticalDepthTable, redshift: float, ebl_model: str
) -> None:
    energy = np.geomspace(*ENERGY_LIMITS, 512)
    for component, (color, label) in COMPONENT_STYLE.items():
        ax.plot(
            energy,
            table.tau(component, energy, redshift),
            color=color,
            lw=2.0,
            label=label,
        )
    ax.plot(
        energy,
        table.tau_total(ebl_model, energy, redshift),
        color="black",
        lw=3.0,
        label=f"total, {SHORT_LABELS[ebl_model]}",
    )
    ax.axhline(1.0, color="tab:gray", lw=1.5, zorder=0)
    set_axes(
        ax,
        r"$E_\gamma$ [eV]",
        r"$\tau_{\gamma\gamma}$",
        xlim=ENERGY_LIMITS,
        ylim=TAU_LIMITS,
    )
    ax.legend(
        title=rf"$z_{{\rm source}} = {redshift:g}$",
        fontsize=14,
        loc="lower left",
        bbox_to_anchor=(0.30, 0.02),
    )


def plot_horizon(ax, table: GammaGammaOpticalDepthTable, level: float) -> None:
    redshift = np.linspace(
        max(table.redshift[0], 1.0e-3), table.redshift[-1], 128
    )
    for ebl_model, color in zip(EBL_MODELS, ("tab:green", "tab:orange")):
        ax.plot(
            redshift,
            table.horizon_energy_eV(redshift, ebl_model, level),
            color=color,
            label=EBL_LABELS[ebl_model],
        )
    set_axes(
        ax,
        r"$z_{\rm source}$",
        rf"$E_\gamma(\tau = {level:g})$ [eV]",
        xscale="linear",
        xlim=(0.0, table.redshift[-1]),
        ylim=(3.0e10, 1.0e13),
    )
    ax.legend(title="gamma-ray horizon", fontsize=16)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    add_common_arguments(
        parser, "gamma-gamma-optical-depth.gpd", "03_optical_depth.pdf"
    )
    parser.add_argument(
        "--redshift",
        type=float,
        default=1.0,
        help="source redshift of the left panel (default: 1)",
    )
    parser.add_argument(
        "--ebl-model",
        default="saldana2021",
        choices=EBL_MODELS,
        help="EBL model summed into the total (default: saldana2021)",
    )
    parser.add_argument(
        "--level",
        type=float,
        default=1.0,
        help="optical depth defining the horizon (default: 1)",
    )
    arguments = parser.parse_args(argv)

    path = resolve_table(arguments)
    table = GammaGammaOpticalDepthTable.read(path)
    print(f"read {path}")

    figure, axes = plt.subplots(1, 2, figsize=(16.0, 6.8))
    plot_optical_depth(axes[0], table, arguments.redshift, arguments.ebl_model)
    plot_horizon(axes[1], table, arguments.level)
    savefig(figure, arguments.output)
    if arguments.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
