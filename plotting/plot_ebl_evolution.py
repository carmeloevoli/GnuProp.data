#!/usr/bin/env python3
"""Plot how one EBL model evolves with redshift, against the radio background.

The tabulated densities are already physical at their redshift and the energy
axis is the local proper photon energy, so nothing here is shifted a second
time: the curves separate by however much the model itself evolves.

The Nitu2021 radio background is drawn dashed at the same redshifts for scale.
It is a frozen comoving population, so its only evolution is the ``(1+z)^3``
dilution, and it reaches up to about ``4e-3`` eV -- the left edge of this panel.
The full range of every field is Figure 01, ``plot_photon_fields.py``.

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

from gnuprop_data import DATA_DIRECTORY
from gnuprop_data.style import savefig, set_axes, use_style
from gnuprop_data.textio import read_photon_field

ENERGY_LIMITS = (1.0e-3, 2.0e1)
DENSITY_LIMITS = (1.0e-6, 1.0e1)

MODELS = {
    #"dominguez2011": ("ebl_Dominguez2011_fiducial.txt", "Dominguez 2011"),
    "saldana2021": ("ebl_Saldana2021_fiducial.txt", "Saldana-Lopez 2021"),
}


def plot_evolution(ax, label: str, field, redshifts, radio: bool = True) -> None:
    colors = plt.cm.viridis(np.linspace(0.0, 0.8, len(redshifts)))
    energy = np.geomspace(*ENERGY_LIMITS, 512)
    set_axes(
        ax,
        r"$\epsilon$ [eV]",
        r"$\epsilon \, dn/d\epsilon$ [cm$^{-3}$]",
        xlim=ENERGY_LIMITS,
        ylim=DENSITY_LIMITS,
    )
    for redshift, color in zip(redshifts, colors):
        index = int(np.argmin(np.abs(field.redshift - redshift)))
        model_energy, density = field.row(redshift)
        ax.plot(
            model_energy,
            model_energy * density,
            color=color,
            label=f"$z = {field.redshift[index]:g}$",
        )
    ax.set_title(label, fontsize=13, color="0.45", loc="left")
    ax.legend(fontsize=16, loc="lower left")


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
        default="saldana2021",
        choices=tuple(MODELS),
        help="EBL model to show (default: saldana2021)",
    )
    parser.add_argument(
        "--redshifts",
        type=float,
        nargs="+",
        default=(0.0, 0.5, 1.0, 2.0, 3.0),
        help="redshifts to draw; each snaps to a tabulated node",
    )
    parser.add_argument(
        "--no-radio",
        action="store_true",
        help="omit the dashed radio background",
    )
    parser.add_argument(
        "-o", "--output", default="02_ebl_evolution.pdf", help="figure file"
    )
    parser.add_argument(
        "--no-usetex",
        action="store_true",
        help="render labels with Matplotlib's mathtext instead of LaTeX",
    )
    parser.add_argument("--show", action="store_true", help="open a window")
    arguments = parser.parse_args(argv)

    use_style(usetex=False if arguments.no_usetex else None)
    filename, label = MODELS[arguments.ebl_model]
    path = Path(arguments.data_dir) / filename
    field = read_photon_field(path)
    print(f"read {path}")

    figure, axes = plt.subplots(figsize=(9.6, 6.8))
    plot_evolution(
        axes, label, field, arguments.redshifts, radio=not arguments.no_radio
    )
    savefig(figure, arguments.output)
    if arguments.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
