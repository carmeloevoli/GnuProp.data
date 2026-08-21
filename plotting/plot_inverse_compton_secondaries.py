#!/usr/bin/env python3
"""Plot inverse-Compton photon and scattered-lepton source kernels.

The horizontal coordinate is the stored transfer odds ``o=y/(1-y)``. The
plotted quantity is ``y(1-y) R(y)``, so its area in ``d ln(o)`` is the total
scattering rate. Both small transfers and almost complete transfers remain
visible on one logarithmic axis.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib.pyplot as plt
import numpy as np

from gnuprop_data import InverseComptonSecondaryProductionTable
from gnuprop_data.cli import add_common_arguments, resolve_table
from gnuprop_data.schemas import EBL_LABELS
from gnuprop_data.style import savefig, set_axes


def plot_secondary(
    ax,
    table: InverseComptonSecondaryProductionTable,
    secondary: str,
    parent_energy_eV: float,
    redshift: float,
    ebl_model: str,
) -> None:
    odds = np.geomspace(
        table.energy_transfer_odds[0], table.energy_transfer_odds[-1], 768
    )
    transfer = odds / (1.0 + odds)
    jacobian = transfer * (1.0 - transfer)
    for component, style, color in (
        ("cmb", "--", "tab:blue"),
        (ebl_model, ":", "tab:orange"),
        ("nitu2021", "-.", "tab:green"),
    ):
        rate = table.interpolate(
            table.field_name(secondary, component),
            redshift,
            odds,
            parent_energy_eV,
        )
        ax.plot(
            odds,
            jacobian * rate,
            style,
            color=color,
            label=EBL_LABELS[component],
        )
    total = sum(
        table.interpolate(
            table.field_name(secondary, component),
            redshift,
            odds,
            parent_energy_eV,
        )
        for component in ("cmb", ebl_model, "nitu2021")
    )
    ax.plot(odds, jacobian * total, color="black", label="total")
    symbol = r"\gamma" if secondary == "gamma" else r"e^\pm_{\rm out}"
    set_axes(
        ax,
        r"energy-transfer odds $o=y/(1-y)$",
        rf"$y(1-y)R_{{{symbol}}}(y)$ [s$^{{-1}}$]",
        xlim=(odds[0], odds[-1]),
    )
    ax.legend(
        title=rf"$E_{{e^\pm}}={parent_energy_eV:.0e}$ eV, $z={redshift:g}$",
        fontsize=13,
        title_fontsize=13,
    )


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    add_common_arguments(
        parser,
        "inverse-compton-secondary-production.gpd",
        "09_inverse_compton_secondaries.pdf",
    )
    parser.add_argument(
        "--ebl-model",
        default="dominguez2011",
        choices=("dominguez2011", "saldana2021"),
        help="EBL model added to CMB and Nitu2021 (default: dominguez2011)",
    )
    parser.add_argument(
        "--parent-energy",
        type=float,
        default=1.0e18,
        help="local incident-lepton energy in eV (default: 1e18)",
    )
    parser.add_argument(
        "--redshift", type=float, default=0.0, help="redshift of both panels"
    )
    arguments = parser.parse_args(argv)

    path = resolve_table(arguments)
    table = InverseComptonSecondaryProductionTable.read(path)
    print(f"read {path}")

    figure, axes = plt.subplots(1, 2, figsize=(16.0, 6.8))
    plot_secondary(
        axes[0], table, "gamma", arguments.parent_energy,
        arguments.redshift, arguments.ebl_model,
    )
    plot_secondary(
        axes[1], table, "lepton", arguments.parent_energy,
        arguments.redshift, arguments.ebl_model,
    )
    savefig(figure, arguments.output)
    if arguments.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
