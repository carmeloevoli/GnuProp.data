"""Reader for the GnuProp.data binary table format, versions 1.0 and 1.1.

The envelope is specified in ``docs/binary-format.md`` and written by
``src/binary_table.cpp``.  This module is a faithful read-only port: it applies
the same structural limits, rejects the same malformed inputs, and verifies the
same CRC32.  It deliberately knows nothing about physics schemas; see
``gnuprop_data.schemas`` for the validated, interpolating views.
"""

from __future__ import annotations

import struct
import zlib
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Mapping, Tuple, Union

import numpy as np

MAGIC = b"GNUPROPD"
FORMAT_MAJOR = 1
FORMAT_MINOR = 1
CHECKSUM_FLAG = 1
REGULAR_AXES_FLAG = 2
SUPPORTED_FLAGS = CHECKSUM_FLAG | REGULAR_AXES_FLAG

LINEAR = "linear"
LOGARITHMIC = "logarithmic"
_AXIS_SCALES = {0: LINEAR, 1: LOGARITHMIC}

__all__ = [
    "Axis",
    "BinaryTableError",
    "Field",
    "ReadLimits",
    "Table",
    "read_table",
]


class BinaryTableError(RuntimeError):
    """Raised when a file is not a readable GnuProp.data binary table."""


@dataclass(frozen=True)
class ReadLimits:
    """Allocation limits mirroring ``gnuprop::data::BinaryReadLimits``."""

    max_string_bytes: int = 1024 * 1024
    max_metadata_entries: int = 10_000
    max_axes: int = 32
    max_fields: int = 10_000
    max_axis_nodes: int = 100_000_000
    max_total_values: int = 1_000_000_000


@dataclass(frozen=True, eq=False)
class Axis:
    """One interpolation coordinate with its unit and intended scale."""

    name: str
    unit: str
    scale: str
    nodes: np.ndarray

    @property
    def size(self) -> int:
        return int(self.nodes.size)

    @property
    def is_logarithmic(self) -> bool:
        return self.scale == LOGARITHMIC

    @property
    def label(self) -> str:
        return self.name if self.unit == "1" else f"{self.name} [{self.unit}]"

    @property
    def limits(self) -> Tuple[float, float]:
        return float(self.nodes[0]), float(self.nodes[-1])


@dataclass(frozen=True, eq=False)
class Field:
    """One stored quantity, shaped like the table's axis grid."""

    name: str
    unit: str
    values: np.ndarray

    @property
    def label(self) -> str:
        return self.name if self.unit == "1" else f"{self.name} [{self.unit}]"


@dataclass(frozen=True, eq=False)
class Table:
    """A dense multidimensional table: axes, fields, and metadata."""

    axes: Tuple[Axis, ...]
    fields: Tuple[Field, ...]
    metadata: Mapping[str, str]

    @property
    def shape(self) -> Tuple[int, ...]:
        return tuple(axis.size for axis in self.axes)

    @property
    def cell_count(self) -> int:
        return int(np.prod(self.shape, dtype=np.int64))

    @property
    def schema(self) -> str:
        """The physics schema identifier, or an empty string when absent."""
        return self.metadata.get("schema", "")

    @property
    def axis_names(self) -> Tuple[str, ...]:
        return tuple(axis.name for axis in self.axes)

    @property
    def field_names(self) -> Tuple[str, ...]:
        return tuple(field.name for field in self.fields)

    def axis(self, key: Union[int, str]) -> Axis:
        if isinstance(key, int):
            return self.axes[key]
        for axis in self.axes:
            if axis.name == key:
                return axis
        raise KeyError(
            f"no axis '{key}' in this table; available: {', '.join(self.axis_names)}"
        )

    def field(self, key: Union[int, str]) -> Field:
        if isinstance(key, int):
            return self.fields[key]
        for field in self.fields:
            if field.name == key:
                return field
        raise KeyError(
            f"no field '{key}' in this table; available: {', '.join(self.field_names)}"
        )

    def values(self, key: Union[int, str]) -> np.ndarray:
        """The grid of one field, indexed in axis order."""
        return self.field(key).values

    def describe(self) -> str:
        """A summary in the layout of the ``gnuprop-table-info`` tool."""
        lines = [
            "shape: " + " ".join(str(size) for size in self.shape)
            + f" ({self.cell_count} cells)",
            "axes:",
        ]
        for axis in self.axes:
            low, high = axis.limits
            lines.append(
                f"  {axis.name} [{axis.unit}]: {axis.size} nodes, {axis.scale}, "
                f"[{low:g}, {high:g}]"
            )
        lines.append("fields:")
        for field in self.fields:
            lines.append(f"  {field.name} [{field.unit}]")
        if self.metadata:
            lines.append("metadata:")
            for key in sorted(self.metadata):
                lines.append(f"  {key}: {self.metadata[key]}")
        return "\n".join(lines)


class _Cursor:
    """A bounds-checked little-endian reader over an in-memory table."""

    def __init__(self, data: bytes) -> None:
        self._data = data
        self._offset = 0

    @property
    def offset(self) -> int:
        return self._offset

    def take(self, count: int) -> bytes:
        end = self._offset + count
        if end > len(self._data):
            raise BinaryTableError("unexpected end of binary table")
        chunk = self._data[self._offset : end]
        self._offset = end
        return chunk

    def u8(self) -> int:
        return self.take(1)[0]

    def u16(self) -> int:
        return struct.unpack("<H", self.take(2))[0]

    def u32(self) -> int:
        return struct.unpack("<I", self.take(4))[0]

    def u64(self) -> int:
        return struct.unpack("<Q", self.take(8))[0]

    def string(self, maximum: int) -> str:
        size = self.u32()
        if size > maximum:
            raise BinaryTableError(
                "binary table string exceeds configured read limit"
            )
        return self.take(size).decode("utf-8")

    def doubles(self, count: int) -> np.ndarray:
        raw = self.take(8 * count)
        return np.frombuffer(raw, dtype="<f8", count=count).astype(np.float64)


def _decode_scale(encoded: int) -> str:
    try:
        return _AXIS_SCALES[encoded]
    except KeyError:
        raise BinaryTableError(
            "binary table contains an unknown axis scale"
        ) from None


def _validate_axis(axis: Axis) -> None:
    if axis.size == 0:
        raise BinaryTableError(f"axis '{axis.name}' has no nodes")
    if not np.all(np.isfinite(axis.nodes)):
        raise BinaryTableError(f"axis '{axis.name}' contains a non-finite value")
    if axis.size > 1 and not np.all(np.diff(axis.nodes) > 0.0):
        raise BinaryTableError(f"axis '{axis.name}' must be strictly increasing")
    if axis.is_logarithmic and axis.nodes[0] <= 0.0:
        raise BinaryTableError(
            f"logarithmic axis '{axis.name}' requires positive nodes"
        )


def read_table(path: Union[str, Path], limits: ReadLimits = ReadLimits()) -> Table:
    """Read and fully validate a ``.gpd`` binary table."""
    payload = Path(path).read_bytes()
    if len(payload) < len(MAGIC) + 4:
        raise BinaryTableError("unexpected end of binary table")
    if payload[: len(MAGIC)] != MAGIC:
        raise BinaryTableError("input is not a GnuProp.data binary table")

    stored_checksum = struct.unpack("<I", payload[-4:])[0]
    computed_checksum = zlib.crc32(payload[len(MAGIC) : -4]) & 0xFFFFFFFF
    if computed_checksum != stored_checksum:
        raise BinaryTableError("binary table checksum mismatch")

    cursor = _Cursor(payload[: -4])
    cursor.take(len(MAGIC))

    major = cursor.u16()
    minor = cursor.u16()
    if major != FORMAT_MAJOR or minor > FORMAT_MINOR:
        raise BinaryTableError(
            f"unsupported GnuProp.data table format version {major}.{minor}"
        )
    flags = cursor.u32()
    if (
        not flags & CHECKSUM_FLAG
        or flags & ~SUPPORTED_FLAGS
        or (flags & REGULAR_AXES_FLAG and minor < 1)
    ):
        raise BinaryTableError("binary table uses unsupported format flags")
    compact_axes = bool(flags & REGULAR_AXES_FLAG)

    metadata_count = cursor.u32()
    axis_count = cursor.u32()
    field_count = cursor.u32()
    if (
        metadata_count > limits.max_metadata_entries
        or axis_count > limits.max_axes
        or field_count > limits.max_fields
    ):
        raise BinaryTableError(
            "binary table structure exceeds configured read limits"
        )

    metadata: Dict[str, str] = {}
    for _ in range(metadata_count):
        key = cursor.string(limits.max_string_bytes)
        value = cursor.string(limits.max_string_bytes)
        if key in metadata:
            raise BinaryTableError("binary table contains a duplicate metadata key")
        metadata[key] = value

    axes = []
    expected_values = 1
    for _ in range(axis_count):
        name = cursor.string(limits.max_string_bytes)
        unit = cursor.string(limits.max_string_bytes)
        scale = _decode_scale(cursor.u8())
        node_count = cursor.u64()
        if node_count > limits.max_axis_nodes:
            raise BinaryTableError("axis node count exceeds configured read limit")
        if compact_axes:
            minimum, maximum, step = cursor.doubles(3)
            if (
                node_count < 2
                or not np.all(np.isfinite((minimum, maximum, step)))
                or maximum <= minimum
                or step <= 0.0
                or (scale == LOGARITHMIC and minimum <= 0.0)
            ):
                raise BinaryTableError(
                    "binary table contains an invalid regular-axis descriptor"
                )
            coordinate_minimum = (
                np.log(minimum) if scale == LOGARITHMIC else minimum
            )
            coordinate_maximum = (
                np.log(maximum) if scale == LOGARITHMIC else maximum
            )
            expected_step = (coordinate_maximum - coordinate_minimum) / (
                node_count - 1
            )
            tolerance = 256 * np.finfo(float).eps
            if not np.isclose(
                step, expected_step, rtol=tolerance, atol=tolerance
            ):
                raise BinaryTableError(
                    "binary table regular-axis step is inconsistent with its range"
                )
            coordinates = coordinate_minimum + step * np.arange(node_count)
            nodes = np.exp(coordinates) if scale == LOGARITHMIC else coordinates
            nodes[0] = minimum
            nodes[-1] = maximum
        else:
            nodes = cursor.doubles(node_count)
        axis = Axis(name, unit, scale, nodes)
        _validate_axis(axis)
        axes.append(axis)
        expected_values *= node_count

    if field_count != 0 and expected_values * field_count > limits.max_total_values:
        raise BinaryTableError("field values exceed configured read limit")

    shape = tuple(axis.size for axis in axes)
    names = set(axis.name for axis in axes)
    if len(names) != len(axes):
        raise BinaryTableError("binary table contains a duplicate axis name")

    fields = []
    for _ in range(field_count):
        name = cursor.string(limits.max_string_bytes)
        unit = cursor.string(limits.max_string_bytes)
        value_count = cursor.u64()
        if value_count != expected_values:
            raise BinaryTableError(
                "field value count does not match the table shape"
            )
        if name in names:
            raise BinaryTableError(
                f"duplicate table component name '{name}'"
            )
        names.add(name)
        values = cursor.doubles(value_count)
        if not np.all(np.isfinite(values)):
            raise BinaryTableError(f"field '{name}' contains a non-finite value")
        fields.append(Field(name, unit, values.reshape(shape)))

    if cursor.offset != len(payload) - 4:
        raise BinaryTableError("binary table contains trailing data")
    if not axes:
        raise BinaryTableError("a table requires at least one axis")
    if not fields:
        raise BinaryTableError("a table requires at least one field")

    return Table(tuple(axes), tuple(fields), dict(metadata))
