#!/usr/bin/env python3
"""Plot inclusive electron-plus-positron gamma-gamma production kernels.

The master table stores one half of the exactly symmetric spectrum using
``u=min(x,1-x)``, where ``x=E_lepton/E_gamma``. The left panel compares the
photon-field components at one gamma energy. The right panel shows the
CMB+selected-EBL+Nitu2021 total at several gamma energies.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib.pyplot as plt
import numpy as np

from gnuprop_data import GammaGammaPairProductionTable
from gnuprop_data.cli import add_common_arguments, resolve_table
from gnuprop_data.style import savefig, set_axes

COMPONENT_LABELS = {
    "cmb": "CMB",
    "dominguez2011": "Dominguez2011 EBL",
    "saldana2021": "Saldana2021 EBL",
    "nitu2021": "Nitu2021 radio",
}


def _fractions(table: GammaGammaPairProductionTable) -> np.ndarray:
    return np.geomspace(
        table.symmetric_energy_fraction[0],
        table.symmetric_energy_fraction[-1],
        512,
    )


def plot_components(
    ax,
    table: GammaGammaPairProductionTable,
    gamma_energy_eV: float,
    redshift: float,
    ebl_model: str,
) -> None:
    fraction = _fractions(table)
    for component, style, color in (
        ("cmb", "--", "tab:blue"),
        (ebl_model, ":", "tab:orange"),
        ("nitu2021", "-.", "tab:green"),
    ):
        ax.plot(
            fraction,
            table.rate(component, gamma_energy_eV, fraction, redshift),
            style,
            color=color,
            label=COMPONENT_LABELS[component],
        )
    ax.plot(
        fraction,
        table.rate_total(
            ebl_model, gamma_energy_eV, fraction, redshift
        ),
        "-",
        color="black",
        label="total",
    )
    set_axes(
        ax,
        r"$u=\min(x,1-x)$",
        r"$R_{e^-+e^+}(u)$ [s$^{-1}$]",
        xlim=(fraction[0], fraction[-1]),
    )
    ax.legend(
        title=rf"$E_\gamma={gamma_energy_eV:.0e}$ eV, $z={redshift:g}$",
        fontsize=13,
        title_fontsize=13,
        loc="upper left",
    )


def plot_energies(
    ax,
    table: GammaGammaPairProductionTable,
    gamma_energies_eV,
    redshift: float,
    ebl_model: str,
) -> None:
    fraction = _fractions(table)
    colors = plt.cm.viridis(np.linspace(0.0, 0.85, len(gamma_energies_eV)))
    for energy, color in zip(gamma_energies_eV, colors):
        exponent = int(np.floor(np.log10(energy)))
        ax.plot(
            fraction,
            table.rate_total(ebl_model, energy, fraction, redshift),
            color=color,
            label=rf"$E_\gamma=10^{{{exponent}}}$ eV",
        )
    set_axes(
        ax,
        r"$u=\min(x,1-x)$",
        r"$R_{e^-+e^+}(u)$ [s$^{-1}$]",
        xlim=(fraction[0], fraction[-1]),
    )
    ax.legend(
        title=f"CMB + {COMPONENT_LABELS[ebl_model]} + Nitu2021 radio\n"
        rf"$z={redshift:g}$",
        fontsize=13,
        title_fontsize=13,
        loc="upper left",
    )


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    add_common_arguments(
        parser,
        "gamma-gamma-pair-production.gpd",
        "07_gamma_gamma_pair_production.pdf",
    )
    parser.add_argument(
        "--ebl-model",
        default="dominguez2011",
        choices=("dominguez2011", "saldana2021"),
        help="EBL model added to CMB and Nitu2021 (default: dominguez2011)",
    )
    parser.add_argument(
        "--gamma-energy",
        type=float,
        default=1.0e20,
        help="local gamma energy of the left panel in eV (default: 1e20)",
    )
    parser.add_argument(
        "--gamma-energies",
        type=float,
        nargs="+",
        default=(1.0e14, 1.0e16, 1.0e18, 1.0e20),
        help="local gamma energies of the right panel in eV",
    )
    parser.add_argument(
        "--redshift", type=float, default=0.0, help="redshift of both panels"
    )
    arguments = parser.parse_args(argv)

    path = resolve_table(arguments)
    table = GammaGammaPairProductionTable.read(path)
    print(f"read {path}")

    figure, axes = plt.subplots(1, 2, figsize=(16.0, 6.8))
    plot_components(
        axes[0],
        table,
        arguments.gamma_energy,
        arguments.redshift,
        arguments.ebl_model,
    )
    plot_energies(
        axes[1],
        table,
        arguments.gamma_energies,
        arguments.redshift,
        arguments.ebl_model,
    )
    savefig(figure, arguments.output)
    if arguments.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
