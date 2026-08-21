#!/usr/bin/env python3
"""Plot gamma-ray attenuation from a gamma-gamma-optical-depth-v2 table.

Left panel: total ``tau`` against observed energy for a set of source
redshifts, including CMB, Nitu2021 radio background, and one of the two
alternative EBL models. The EBL choices are drawn as solid and dashed lines of
the same colour so the model spread is easy to read off.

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
TAU_LIMITS = (1.0e-2, 1.0e3)
SHORT_LABELS = {
    "saldana2021": "Saldana-Lopez 2021",
    "dominguez2011": "Dominguez 2011",
}


def plot_optical_depth(ax, table: GammaGammaOpticalDepthTable, redshifts) -> None:
    energy = np.geomspace(*ENERGY_LIMITS, 512)
    colors = plt.cm.viridis(np.linspace(0.0, 0.85, len(redshifts)))
    for redshift, color in zip(redshifts, colors):
        for ebl_model, style in zip(EBL_MODELS, ("--", "-")):
            ax.plot(
                energy,
                table.tau_total(ebl_model, energy, redshift),
                style,
                color=color,
                label=f"$z = {redshift:g}$" if style == "-" else None,
            )
    ax.axhline(1.0, color="tab:gray", lw=1.5, zorder=0)
    set_axes(
        ax,
        r"$E_\gamma$ [eV]",
        r"$\tau_{\gamma\gamma}$",
        xlim=ENERGY_LIMITS,
        ylim=TAU_LIMITS,
    )
    # One legend for the redshifts, a second for the two alternative EBL models.
    redshift_legend = ax.legend(
        title=r"CMB $+$ EBL $+$ Nitu21 radio", fontsize=16, loc="lower right"
    )
    ax.add_artist(redshift_legend)
    proxies = [
        plt.Line2D([], [], color="tab:gray", linestyle=style, label=label)
        for style, label in zip(("--", "-"), (SHORT_LABELS[m] for m in EBL_MODELS))
    ]
    ax.legend(handles=proxies, fontsize=16, loc="upper left")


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
        parser, "gamma-gamma-optical-depth.gpd", "06_optical_depth.pdf"
    )
    parser.add_argument(
        "--redshifts",
        type=float,
        nargs="+",
        default=(0.1, 0.3, 0.5, 1.0, 2.0),
        help="source redshifts of the left panel",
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
    plot_optical_depth(axes[0], table, arguments.redshifts)
    plot_horizon(axes[1], table, arguments.level)
    savefig(figure, arguments.output)
    if arguments.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
