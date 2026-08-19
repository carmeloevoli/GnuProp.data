"""Turn a binary table into a handy ASCII, CSV, Markdown, or LaTeX table.

A ``.gpd`` file is dense and multidimensional; what usually ends up in a note,
a paper, or somebody else's script is a slice of it.  ``extract`` takes that
slice, and the formatters write it out with its units and provenance attached.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple, Union

import numpy as np

from .binary import Table

STYLES = ("text", "csv", "markdown", "latex")

__all__ = ["Column", "Slice", "STYLES", "extract", "format_slice", "write_slice"]


@dataclass(frozen=True, eq=False)
class Column:
    """One output column with the unit it carries."""

    name: str
    unit: str
    values: np.ndarray

    @property
    def header(self) -> str:
        return self.name if self.unit == "1" else f"{self.name} [{self.unit}]"


@dataclass(frozen=True, eq=False)
class Slice:
    """Columns plus the provenance needed to read them years later."""

    columns: Tuple[Column, ...]
    schema: str
    source: str
    fixed: Mapping[str, Tuple[float, float]]
    metadata: Mapping[str, str]

    @property
    def row_count(self) -> int:
        return int(self.columns[0].values.size) if self.columns else 0

    def notes(self, include_metadata: bool = False) -> List[str]:
        """Header lines describing where the numbers came from."""
        lines = [f"GnuProp.data table: {self.source}"]
        if self.schema:
            lines.append(f"schema: {self.schema}")
        for name, (requested, used) in self.fixed.items():
            if requested == used:
                lines.append(f"fixed: {name} = {used:g}")
            else:
                lines.append(
                    f"fixed: {name} = {used:g} (nearest node to {requested:g})"
                )
        lines.append("columns: " + ", ".join(column.header for column in self.columns))
        if include_metadata:
            for key in sorted(self.metadata):
                lines.append(f"{key}: {self.metadata[key]}")
        return lines


def _nearest_node(nodes: np.ndarray, value: float) -> Tuple[int, float]:
    index = int(np.argmin(np.abs(nodes - value)))
    return index, float(nodes[index])


def extract(
    table: Table,
    fields: Optional[Sequence[str]] = None,
    fixed: Optional[Mapping[str, float]] = None,
    source: str = "",
) -> Slice:
    """Select fields on a sub-grid with some axes pinned to a node.

    Every axis named in ``fixed`` is snapped to its nearest tabulated node -- no
    interpolation, so the exported numbers are the stored ones.  The remaining
    axes become leading columns, with the last one varying fastest, matching the
    binary layout.  Use :mod:`gnuprop_data.schemas` when you want interpolated
    values instead.
    """
    fields = tuple(fields) if fields else table.field_names
    fixed = dict(fixed or {})

    unknown = set(fixed) - set(table.axis_names)
    if unknown:
        raise KeyError(
            f"cannot fix unknown axes {sorted(unknown)}; "
            f"available: {', '.join(table.axis_names)}"
        )

    selector: List[Union[int, slice]] = []
    free_axes = []
    resolved: Dict[str, Tuple[float, float]] = {}
    for axis in table.axes:
        if axis.name in fixed:
            index, node = _nearest_node(axis.nodes, float(fixed[axis.name]))
            selector.append(index)
            resolved[axis.name] = (float(fixed[axis.name]), node)
        else:
            selector.append(slice(None))
            free_axes.append(axis)

    if not free_axes:
        raise ValueError("at least one axis must be left free")

    mesh = np.meshgrid(*(axis.nodes for axis in free_axes), indexing="ij")
    columns = [
        Column(axis.name, axis.unit, grid.ravel())
        for axis, grid in zip(free_axes, mesh)
    ]
    for name in fields:
        field = table.field(name)
        columns.append(
            Column(field.name, field.unit, field.values[tuple(selector)].ravel())
        )

    return Slice(
        columns=tuple(columns),
        schema=table.schema,
        source=source,
        fixed=resolved,
        metadata=table.metadata,
    )


def _column_formatter(values: np.ndarray, precision: int):
    finite = values[np.isfinite(values)]
    nonzero = np.abs(finite[finite != 0.0])
    compact = nonzero.size == 0 or (
        np.max(nonzero) < 1.0e4 and np.min(nonzero) >= 1.0e-3
    )
    if compact:
        return lambda value: f"{value:.{precision}g}"
    return lambda value: f"{value:.{precision - 1}e}"


def _latex_unit(unit: str) -> str:
    """Render ``cm^-3 eV^-1`` and friends as a math-mode unit."""
    parts = []
    for token in unit.split():
        match = re.fullmatch(r"([A-Za-z]+)\^(-?[0-9]+)", token)
        if match:
            parts.append(rf"\mathrm{{{match.group(1)}}}^{{{match.group(2)}}}")
        else:
            parts.append(rf"\mathrm{{{token}}}")
    return r"\,".join(parts)


def _latex_header(column: "Column") -> str:
    name = column.name.replace("_", r"\_")
    if column.unit == "1":
        return name
    return f"{name} [${_latex_unit(column.unit)}$]"


def format_slice(
    data: Slice,
    style: str = "text",
    precision: int = 6,
    include_metadata: bool = False,
    caption: str = "",
) -> str:
    """Render a slice as ``text``, ``csv``, ``markdown``, or ``latex``."""
    if style not in STYLES:
        raise ValueError(f"unknown style '{style}'; expected one of {', '.join(STYLES)}")
    if precision < 1:
        raise ValueError("precision must be at least one significant digit")

    formatters = [
        _column_formatter(column.values, precision) for column in data.columns
    ]
    cells = [
        [formatter(value) for value in column.values]
        for column, formatter in zip(data.columns, formatters)
    ]
    headers = [column.header for column in data.columns]
    notes = data.notes(include_metadata)

    if style == "csv":
        lines = [f"# {note}" for note in notes]
        lines.append(",".join(headers))
        lines.extend(",".join(row) for row in zip(*cells))
        return "\n".join(lines) + "\n"

    if style == "markdown":
        lines = []
        if caption:
            lines.extend([caption, ""])
        lines.append("| " + " | ".join(headers) + " |")
        lines.append("| " + " | ".join("---" for _ in headers) + " |")
        lines.extend("| " + " | ".join(row) + " |" for row in zip(*cells))
        lines.append("")
        lines.extend(notes)
        return "\n".join(lines) + "\n"

    if style == "latex":
        lines = ["% " + note for note in notes]
        lines.append(r"% requires \usepackage{booktabs}")
        lines.append(r"\begin{tabular}{" + "r" * len(headers) + "}")
        lines.append(r"\toprule")
        lines.append(
            " & ".join(_latex_header(column) for column in data.columns) + r" \\"
        )
        lines.append(r"\midrule")
        lines.extend(" & ".join(row) + r" \\" for row in zip(*cells))
        lines.append(r"\bottomrule")
        lines.append(r"\end{tabular}")
        return "\n".join(lines) + "\n"

    widths = [
        max(len(header), *(len(cell) for cell in column))
        for header, column in zip(headers, cells)
    ]
    lines = [f"# {note}" for note in notes]
    lines.append(
        "# " + "  ".join(header.rjust(width) for header, width in zip(headers, widths))
    )
    for row in zip(*cells):
        lines.append(
            "  " + "  ".join(cell.rjust(width) for cell, width in zip(row, widths))
        )
    return "\n".join(lines) + "\n"


def write_slice(
    path: Union[str, Path],
    data: Slice,
    style: str = "text",
    precision: int = 6,
    include_metadata: bool = False,
    caption: str = "",
) -> Path:
    """Write a formatted slice, creating the parent directory if needed."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        format_slice(data, style, precision, include_metadata, caption)
    )
    return path
