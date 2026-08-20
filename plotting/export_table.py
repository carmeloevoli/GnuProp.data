#!/usr/bin/env python3
"""Export a slice of a generated .gpd table as a handy text table.

Examples
--------
Inspect a table, in the layout of the ``gnuprop-table-info`` tool::

    ./export_table.py photopion-continuous-loss.gpd --info

Proton photopion loss rates at ``z=0`` as an aligned ASCII table::

    ./export_table.py photopion-continuous-loss.gpd \
        --at redshift=0 --field proton_beta_cmb proton_beta_ebl proton_beta_total \
        -o tables/photopion-losses-z0.txt

Optical depths at a fixed observed energy, as LaTeX for a paper::

    ./export_table.py gamma-gamma-optical-depth.gpd \
        --at observed_gamma_energy=1e12 --style latex -o tables/tau-1TeV.tex

Leaving more than one axis free writes one row per cell, with the last axis
varying fastest, matching the binary layout.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

from gnuprop_data import extract, find_table, format_slice, read_table
from gnuprop_data.exports import STYLES


def parse_assignment(text: str) -> tuple:
    if "=" not in text:
        raise argparse.ArgumentTypeError(
            f"expected AXIS=VALUE, got '{text}'"
        )
    name, value = text.split("=", 1)
    try:
        return name.strip(), float(value)
    except ValueError:
        raise argparse.ArgumentTypeError(
            f"'{value}' is not a number in '{text}'"
        ) from None


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("table", help="generated .gpd table, by name or path")
    parser.add_argument(
        "--info",
        action="store_true",
        help="print the table summary and exit without exporting",
    )
    parser.add_argument(
        "--field",
        nargs="+",
        default=None,
        metavar="NAME",
        help="fields to export (default: all of them)",
    )
    parser.add_argument(
        "--at",
        action="append",
        default=[],
        type=parse_assignment,
        metavar="AXIS=VALUE",
        help="pin an axis to its nearest node; repeatable",
    )
    parser.add_argument(
        "--style", choices=STYLES, default="text", help="output format"
    )
    parser.add_argument(
        "--precision", type=int, default=6, help="significant digits (default: 6)"
    )
    parser.add_argument(
        "--metadata",
        action="store_true",
        help="copy the full table metadata into the header",
    )
    parser.add_argument(
        "--caption", default="", help="caption line for the markdown style"
    )
    parser.add_argument(
        "-o",
        "--output",
        default=None,
        help="output file (default: standard output)",
    )
    arguments = parser.parse_args(argv)

    path = find_table(arguments.table)
    table = read_table(path)
    if arguments.info:
        print(f"table: {path}")
        print(table.describe())
        return 0

    data = extract(
        table,
        fields=arguments.field,
        fixed=dict(arguments.at),
        source=path.name,
    )
    text = format_slice(
        data,
        style=arguments.style,
        precision=arguments.precision,
        include_metadata=arguments.metadata,
        caption=arguments.caption,
    )

    if arguments.output is None:
        sys.stdout.write(text)
    else:
        output = Path(arguments.output)
        if not output.is_absolute():
            output = Path(__file__).resolve().parent / output
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(text)
        print(f"wrote {output} ({data.row_count} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
