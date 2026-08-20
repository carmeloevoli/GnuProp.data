#!/usr/bin/env python3
"""Plot gamma and neutrino yields from a photopion-secondary-production-rate-v1 table.

The stored kernel ``R(E_p, x, z)`` is differential in ``x = E_secondary/E_p``
and has unit ``s^-1``.  Both panels therefore show ``x^2 R``, the energy carried
into secondaries per logarithmic interval in ``x``.

Left panel: the CMB and EBL contributions at one proton energy.
Right panel: the CMB+EBL total for a range of proton energies, with gamma rays
solid and the flavour-summed neutrinos dashed.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import matplotlib.pyplot as plt
import numpy as np

from gnuprop_data import PhotoPionSecondaryProductionTable
from gnuprop_data.cli import add_common_arguments, resolve_table
from gnuprop_data.schemas import EBL_LABELS
from gnuprop_data.style import savefig, set_axes

FRACTION_LIMITS = (1.0e-4, 1.0)


DECADES = 5


def _fractions(table: PhotoPionSecondaryProductionTable) -> np.ndarray:
    low = max(FRACTION_LIMITS[0], table.energy_fraction[0])
    high = min(FRACTION_LIMITS[1], table.energy_fraction[-1])
    return np.geomspace(low, high, 256)


def _draw(ax, fraction, values, style, color, label, peaks):
    """Plot one weighted curve and remember its peak for the y range."""
    weighted = fraction**2 * values
    finite = weighted[np.isfinite(weighted) & (weighted > 0.0)]
    if finite.size:
        peaks.append(float(finite.max()))
    ax.plot(fraction, weighted, style, color=color, label=label)


def _set_range(ax, peaks) -> None:
    """Show the last few decades below the peak; the x -> 1 cutoff is bottomless."""
    if not peaks:
        return
    peak = max(peaks)
    ax.set_ylim(peak * 10.0 ** (-DECADES), peak * 300.0)


def plot_components(
    ax,
    table: PhotoPionSecondaryProductionTable,
    proton_energy_eV: float,
    redshift: float,
    ebl_model: str,
) -> None:
    fraction = _fractions(table)
    peaks = []
    for secondary, color in (("gamma", "tab:blue"), ("neutrino", "tab:red")):
        for component, style in (("cmb", "--"), (ebl_model, ":")):
            _draw(
                ax,
                fraction,
                table.rate(
                    secondary, component, proton_energy_eV, fraction, redshift
                ),
                style,
                color,
                f"{secondary}, {EBL_LABELS[component]}",
                peaks,
            )
        _draw(
            ax,
            fraction,
            table.rate_total(
                secondary, ebl_model, proton_energy_eV, fraction, redshift
            ),
            "-",
            color,
            f"{secondary}, total",
            peaks,
        )
    _set_range(ax, peaks)
    exponent = int(np.floor(np.log10(proton_energy_eV)))
    set_axes(
        ax,
        r"$x = E_{\rm sec} / E_p$",
        r"$x^2 R(x)$ [s$^{-1}$]",
        xlim=FRACTION_LIMITS,
        ylim=ax.get_ylim(),
    )
    ax.legend(
        title=rf"$E_p = 10^{{{exponent}}}$ eV, $z = {redshift:g}$",
        fontsize=15,
        loc="upper left",
    )


def plot_energies(
    ax,
    table: PhotoPionSecondaryProductionTable,
    proton_energies,
    redshift: float,
    ebl_model: str,
) -> None:
    fraction = _fractions(table)
    peaks = []
    colors = plt.cm.viridis(np.linspace(0.0, 0.85, len(proton_energies)))
    for proton_energy, color in zip(proton_energies, colors):
        exponent = int(np.floor(np.log10(proton_energy)))
        for secondary, style in (("gamma", "-"), ("neutrino", "--")):
            _draw(
                ax,
                fraction,
                table.rate_total(
                    secondary, ebl_model, proton_energy, fraction, redshift
                ),
                style,
                color,
                rf"$E_p = 10^{{{exponent}}}$ eV" if style == "-" else None,
                peaks,
            )
    _set_range(ax, peaks)
    set_axes(
        ax,
        r"$x = E_{\rm sec} / E_p$",
        r"$x^2 R(x)$ [s$^{-1}$]",
        xlim=FRACTION_LIMITS,
        ylim=ax.get_ylim(),
    )
    ax.legend(
        title=f"CMB + {EBL_LABELS[ebl_model]}\n(dashed: neutrinos)",
        fontsize=15,
        loc="upper left",
    )


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    add_common_arguments(
        parser, "photopion-secondary-production.gpd", "photopion_secondaries.pdf"
    )
    parser.add_argument(
        "--ebl-model",
        default="dominguez2011",
        choices=("dominguez2011", "saldana2021"),
        help="EBL model added to the CMB (default: dominguez2011)",
    )
    parser.add_argument(
        "--proton-energy",
        type=float,
        default=1.0e20,
        help="proton energy of the left panel in eV (default: 1e20)",
    )
    parser.add_argument(
        "--proton-energies",
        type=float,
        nargs="+",
        default=(1.0e18, 1.0e19, 1.0e20, 1.0e21),
        help="proton energies of the right panel in eV",
    )
    parser.add_argument(
        "--redshift", type=float, default=0.0, help="redshift of both panels"
    )
    arguments = parser.parse_args(argv)

    path = resolve_table(arguments)
    table = PhotoPionSecondaryProductionTable.read(path)
    print(f"read {path}")

    figure, axes = plt.subplots(1, 2, figsize=(16.0, 6.8))
    plot_components(
        axes[0],
        table,
        arguments.proton_energy,
        arguments.redshift,
        arguments.ebl_model,
    )
    plot_energies(
        axes[1],
        table,
        arguments.proton_energies,
        arguments.redshift,
        arguments.ebl_model,
    )
    savefig(figure, arguments.output)
    if arguments.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
