"""Figure style and the small axis helpers the plot scripts share."""

from __future__ import annotations

import shutil
from pathlib import Path
from typing import Optional, Tuple, Union

import matplotlib as mpl
import matplotlib.pyplot as plt

STYLE_SHEET = Path(__file__).with_name("gnuprop.mplstyle")
FIGURE_DIRECTORY = Path(__file__).resolve().parents[1] / "figures"

__all__ = ["FIGURE_DIRECTORY", "STYLE_SHEET", "savefig", "set_axes", "use_style"]


def use_style(usetex: Optional[bool] = None) -> None:
    """Apply the project style sheet.

    ``usetex=None`` keeps the style sheet's setting but falls back to Matplotlib's
    own mathtext when no ``latex`` binary is on PATH, so the scripts still run on
    a machine without a TeX installation.
    """
    plt.style.use(STYLE_SHEET)
    if usetex is None:
        usetex = bool(mpl.rcParams["text.usetex"]) and shutil.which("latex") is not None
    mpl.rcParams["text.usetex"] = bool(usetex)
    if not usetex:
        mpl.rcParams["font.family"] = "serif"
        mpl.rcParams["mathtext.fontset"] = "dejavuserif"


def set_axes(
    ax: plt.Axes,
    xlabel: str,
    ylabel: str,
    xscale: str = "log",
    yscale: str = "log",
    xlim: Optional[Tuple[float, float]] = None,
    ylim: Optional[Tuple[float, float]] = None,
) -> plt.Axes:
    """Label and scale an axis in one call; returns the axis for chaining."""
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    for scale, setter, name in (
        (xscale, ax.set_xscale, "xscale"),
        (yscale, ax.set_yscale, "yscale"),
    ):
        if scale not in ("linear", "log"):
            raise ValueError(f"invalid {name} '{scale}'; expected 'linear' or 'log'")
        setter(scale)
    if xlim:
        ax.set_xlim(xlim)
    if ylim:
        ax.set_ylim(ylim)
    return ax


def savefig(
    fig: plt.Figure,
    filename: Union[str, Path],
    dpi: int = 300,
    bbox_inches: str = "tight",
    pad_inches: float = 0.1,
    transparent: bool = False,
) -> Path:
    """Save a figure under ``plotting/figures`` unless given an explicit path."""
    path = Path(filename)
    if not path.is_absolute() and path.parent == Path("."):
        path = FIGURE_DIRECTORY / path
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(
        path,
        dpi=dpi,
        bbox_inches=bbox_inches,
        pad_inches=pad_inches,
        transparent=transparent,
    )
    print(f"wrote {path}")
    return path
