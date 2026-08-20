"""Argument handling shared by the ``plot_*.py`` scripts."""

from __future__ import annotations

import argparse
from pathlib import Path

from .paths import find_table

__all__ = ["add_common_arguments", "resolve_table"]


def add_common_arguments(
    parser: argparse.ArgumentParser, table_default: str, figure_default: str
) -> argparse.ArgumentParser:
    """Add the ``--table``/``--output`` pair every plot script accepts."""
    parser.add_argument(
        "--table",
        default=table_default,
        help=f"generated .gpd table, by name or path (default: {table_default})",
    )
    parser.add_argument(
        "-o",
        "--output",
        default=figure_default,
        help=f"figure file, relative to plotting/figures (default: {figure_default})",
    )
    parser.add_argument(
        "--no-usetex",
        action="store_true",
        help="render labels with Matplotlib's mathtext instead of LaTeX",
    )
    parser.add_argument(
        "--show", action="store_true", help="open the figure in a window"
    )
    return parser


def resolve_table(arguments: argparse.Namespace) -> Path:
    """Locate the requested table and apply the project style."""
    from .style import use_style

    use_style(usetex=False if arguments.no_usetex else None)
    return find_table(arguments.table)
