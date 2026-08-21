#!/usr/bin/env python3
"""Plot the canonical target photon fields under ``data/``.

``E dn/dE`` at one redshift for the analytic CMB, the analytic Nitu2021 radio
background, and both converted EBL models, over the whole range that matters for
the interactions this project tabulates.

The tabulated densities are already physical at their redshift and the energy
axis is the local proper photon energy, so nothing here is shifted a second
time.  The redshift evolution of one EBL model is Figure 02,
``plot_ebl_evolution.py``.

The vertical axis is ``e dn/de``, photons per logarithmic energy interval, not
the ``e^2 dn/de`` an SED would use.  An absorption or interaction rate is
the integral of ``c n(e) sigma`` over ``de``, so what the target field contributes is its *number*
per log interval, weighted by the cross section; the area under these curves is
the number density that does the absorbing.  ``e^2 dn/de`` shows the energy
density instead, which flatters the optical and infrared and buries the radio
background several decades down even though the two carry comparable photon
numbers.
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

ENERGY_LIMITS = (1.0e-11, 1.0e1)
DENSITY_LIMITS = (1.0e-4, 1.0e3)

MODELS = {
    "dominguez2011": ("ebl_Dominguez2011_fiducial.txt", "EBL (Dominguez 2011)"),
    "saldana2021": ("ebl_Saldana2021_fiducial.txt", "EBL (Saldana-Lopez 2021)"),
}


def plot_models(ax, fields, redshift: float) -> None:
    energy = np.geomspace(*ENERGY_LIMITS, 512)
    ax.plot(
        energy,
        energy * cmb_spectral_number_density(energy, redshift),
        color="tab:red",
        label="CMB",
    )
    ax.fill_between(
        energy,
        energy * cmb_spectral_number_density(energy, redshift),
        color="tab:red",
        alpha=0.2,
    )
    ax.plot(
        energy,
        energy * nitu2021_spectral_number_density(energy, redshift),
        color="tab:blue",
        label="radio (Nitu 2021)",
    )
    ax.fill_between(
        energy,
        energy * nitu2021_spectral_number_density(energy, redshift),
        color="tab:blue",
        alpha=0.2,
    )
    for (label, field), color in zip(fields, ("tab:green", "tab:orange")):
        model_energy, density = field.row(redshift)
        ax.plot(model_energy, model_energy * density, color=color, label=label)
        ax.fill_between(
            model_energy,
            model_energy * density,
            color=color,
            alpha=0.2,
        )
    set_axes(
        ax,
        r"$\epsilon$ [eV]",
        r"$\epsilon\, dn/d\epsilon$ [cm$^{-3}$]",
        xlim=ENERGY_LIMITS,
        ylim=DENSITY_LIMITS,
    )
    #ax.legend(title=f"$z = {redshift:g}$", loc="upper left", frameon=False)
    ax.legend(loc="upper left", fontsize=16, frameon=False)
    ax.text(0.95, 0.95, f"$z = {redshift:g}$", transform=ax.transAxes, ha="right",
            va="top", color="tab:gray", fontsize=24)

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
        "--redshift", type=float, default=0.0, help="redshift of the fields shown"
    )
    parser.add_argument(
        "-o", "--output", default="01_photon_fields.pdf", help="figure file"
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
    for filename, label in MODELS.values():
        path = Path(arguments.data_dir) / filename
        fields.append((label, read_photon_field(path)))
        print(f"read {path}")

    figure, axes = plt.subplots(figsize=(9.6, 6.8))
    plot_models(axes, fields, arguments.redshift)
    savefig(figure, arguments.output)
    if arguments.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
