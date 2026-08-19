#!/usr/bin/env python3
"""Compare the shipped inelasticity fit with SOPHIA run through chromo.

Top panel: the measured mean inelasticity against the rest-frame photon energy,
with the fit from `src/sophia_fit_inelasticity.cpp` on top and a band spanning
the 16th to 84th percentile of the sampled distribution.  Percentiles rather
than `mean +- sigma`: the single-interaction inelasticity is bounded in [0, 1]
and skewed, so a symmetric band overstates its lower edge by a long way -- at
1 TeV it starts at 0.15 where the 16th percentile is 0.09.  The two
leading-particle definitions are drawn separately: they agree below the hyperon
threshold and part company above it.

Middle panel: the width of that distribution, as half the 16-84 percentile
range, absolute and divided by the median.  This is the spread SOPHIA samples,
not the uncertainty on the mean, which stays under two parts per thousand at
the default event count.

Bottom panel: the relative deviation of the fit from the measured mean.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np

from gnuprop_data.style import savefig, set_axes, use_style
from gnuprop_fit import mean_inelasticity, read_fit_parameters
from sophia_inelasticity import GeV, read_measurements

MEASUREMENTS = Path(__file__).resolve().parent / "measurements"
FIGURES = Path(__file__).resolve().parent / "figures"

PROTON_MASS_GeV = 0.93827208816
# SOPHIA hands over from its resonance treatment to multi-pion production at
# sqrt(s) = 2 GeV, which is where the measurement shows a step.
TRANSITION_GeV = (4.0 - PROTON_MASS_GeV**2) / (2.0 * PROTON_MASS_GeV)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--measurements",
        default=None,
        help="measured table (default: measurements/sophia-inelasticity-TARGET.txt)",
    )
    parser.add_argument(
        "--target", default="proton", choices=("proton", "neutron"),
        help="which measured table to plot (default: proton)",
    )
    parser.add_argument(
        "-o", "--output", default="sophia_inelasticity.pdf", help="figure file"
    )
    parser.add_argument(
        "--no-usetex",
        action="store_true",
        help="render labels with Matplotlib's mathtext instead of LaTeX",
    )
    parser.add_argument("--show", action="store_true", help="open a window")
    arguments = parser.parse_args(argv)

    path = (
        Path(arguments.measurements)
        if arguments.measurements
        else MEASUREMENTS / f"sophia-inelasticity-{arguments.target}.txt"
    )
    if not path.exists():
        print(
            f"plot_inelasticity: no measured table at {path}.\n"
            "Run ./measure_inelasticity.py first.",
            file=sys.stderr,
        )
        return 1

    table, metadata = read_measurements(path)
    has_spread = "kappa_baryon_p16" in table.dtype.names
    parameters = read_fit_parameters()
    use_style(usetex=False if arguments.no_usetex else None)

    energy = table["rest_frame_photon_energy_eV"] / GeV
    curve = np.geomspace(energy[0], energy[-1], 512)
    fit = mean_inelasticity(curve * GeV, parameters)

    # The project style sheet turns tight_layout on, which would undo the zero
    # gap between the two stacked panels.
    with plt.rc_context({"figure.autolayout": False}):
        figure, axes = plt.subplots(
            3,
            1,
            figsize=(10.0, 13.0),
            sharex=True,
            gridspec_kw={"height_ratios": (2.0, 1.2, 1.2), "hspace": 0.0},
        )
    figure.subplots_adjust(left=0.15, right=0.97, bottom=0.07, top=0.98)

    if has_spread:
        # The band is the width of the sampled distribution, not an uncertainty:
        # a single interaction takes anything from almost nothing to almost all
        # of the nucleon's energy.
        axes[0].fill_between(
            energy,
            table["kappa_baryon_p16"],
            table["kappa_baryon_p84"],
            color="tab:blue",
            alpha=0.15,
            linewidth=0,
            label=r"16--84 percentile (baryon)",
        )
        axes[0].plot(
            energy,
            table["kappa_baryon_p50"],
            "-",
            color="tab:blue",
            lw=1.5,
            alpha=0.7,
            label="median (baryon)",
        )
    for leading, color, marker in (
        ("baryon", "tab:blue", "o"),
        ("nucleon", "tab:green", "s"),
    ):
        axes[0].errorbar(
            energy,
            table[f"kappa_{leading}"],
            yerr=table[f"kappa_{leading}_error"],
            fmt=marker,
            color=color,
            markersize=5,
            elinewidth=1.5,
            capsize=2,
            linestyle="none",
            label=f"SOPHIA, leading {leading}",
        )
    axes[0].plot(curve, fit, "-", color="tab:red", label=parameters.model_id)
    axes[0].axhline(
        parameters.plateau, color="tab:gray", lw=1.2, ls=":", zorder=0
    )
    for axis in axes:
        axis.axvline(TRANSITION_GeV, color="tab:gray", lw=1.2, ls="--", zorder=0)
    axes[0].annotate(
        r"$\sqrt{s} = 2$ GeV" if plt.rcParams["text.usetex"] else "sqrt(s) = 2 GeV",
        xy=(TRANSITION_GeV, 0.05),
        xytext=(TRANSITION_GeV * 1.25, 0.03),
        fontsize=15,
        color="tab:gray",
    )
    set_axes(
        axes[0],
        "",
        r"$\kappa$",
        yscale="linear",
        xlim=(energy[0], energy[-1]),
        ylim=(0.0, 0.80),
    )
    axes[0].legend(
        title=f"{metadata.get('target', arguments.target)} target",
        fontsize=15,
        loc="lower right",
    )

    if has_spread:
        # The two spreads sit almost on top of each other, so the baryon one is
        # drawn last and stays visible.
        # The two widths sit almost on top of each other, so the baryon one is
        # drawn last and stays visible.
        for leading, color, marker in (
            ("nucleon", "tab:green", "s"),
            ("baryon", "tab:blue", "o"),
        ):
            half_width = 0.5 * (
                table[f"kappa_{leading}_p84"] - table[f"kappa_{leading}_p16"]
            )
            axes[1].plot(
                energy,
                half_width,
                marker,
                color=color,
                markersize=5,
                linestyle="none",
                label=rf"$(p_{{84}}-p_{{16}})/2$, leading {leading}",
            )
        axes[1].plot(
            energy,
            0.5
            * (table["kappa_baryon_p84"] - table["kappa_baryon_p16"])
            / table["kappa_baryon_p50"],
            "o",
            markerfacecolor="none",
            markeredgecolor="tab:blue",
            markersize=5,
            linestyle="none",
            label=r"same, over the median",
        )
        set_axes(
            axes[1],
            "",
            r"spread",
            yscale="linear",
            xlim=(energy[0], energy[-1]),
            ylim=(0.0, 0.95),
        )
        axes[1].legend(fontsize=14, loc="lower right", ncol=2)
    else:
        axes[1].text(
            0.5,
            0.5,
            "no percentile columns in this table; re-run measure_inelasticity.py",
            transform=axes[1].transAxes,
            ha="center",
            va="center",
            fontsize=14,
        )
        set_axes(axes[1], "", "spread", yscale="linear",
                 xlim=(energy[0], energy[-1]))

    for leading, color, marker in (
        ("baryon", "tab:blue", "o"),
        ("nucleon", "tab:green", "s"),
    ):
        measured = table[f"kappa_{leading}"]
        axes[2].errorbar(
            energy,
            100.0 * (mean_inelasticity(energy * GeV, parameters) / measured - 1.0),
            yerr=100.0 * table[f"kappa_{leading}_error"] / measured,
            fmt=marker,
            color=color,
            markersize=5,
            elinewidth=1.5,
            capsize=2,
            linestyle="none",
        )
    axes[2].axhline(0.0, color="tab:red", lw=2.0, zorder=0)
    for level in (-10.0, 10.0):
        axes[2].axhline(level, color="tab:gray", lw=1.0, ls=":", zorder=0)
    set_axes(
        axes[2],
        r"$\epsilon^\prime$ [GeV]",
        r"fit$/$SOPHIA $-1$ [\%]" if plt.rcParams["text.usetex"]
        else "fit/SOPHIA - 1 [%]",
        yscale="linear",
        xlim=(energy[0], energy[-1]),
        ylim=(-32.0, 32.0),
    )

    savefig(figure, FIGURES / arguments.output)
    if arguments.show:
        plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
