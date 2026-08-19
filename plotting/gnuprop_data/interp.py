"""Grid interpolation matching the C++ consumer-side table readers.

The C++ readers (``PhotoPionLossTable``, ``ProtonPairProductionLossTable``,
``GammaGammaOpticalDepthTable``, ``PhotoPionSecondaryProductionTable``) all use
the same rule: bracket every axis in its declared interpolation coordinate,
then interpolate multilinearly in ``log(value)`` when every enclosing corner is
positive and in the value itself otherwise.  Reproducing that here means Python
figures and exported tables agree with what a propagation code actually sees.
"""

from __future__ import annotations

import itertools
from typing import Sequence, Tuple

import numpy as np

__all__ = ["GridInterpolator", "bracket"]


def bracket(
    nodes: np.ndarray,
    values: np.ndarray,
    logarithmic: bool,
    name: str = "axis",
) -> Tuple[np.ndarray, np.ndarray]:
    """Return the lower node index and the in-cell fraction for each value.

    Points outside the tabulated domain are an error, exactly as in C++: a
    silently clamped figure hides a table that is too small for the question.
    """
    values = np.asarray(values, dtype=float)
    if nodes.size < 2:
        raise ValueError(f"axis '{name}' needs at least two nodes to interpolate")
    if not np.all(np.isfinite(values)):
        raise ValueError(f"non-finite interpolation point on axis '{name}'")
    low, high = nodes[0], nodes[-1]
    if np.any(values < low) or np.any(values > high):
        raise ValueError(
            f"interpolation point outside the '{name}' domain [{low:g}, {high:g}]"
        )

    lower = np.searchsorted(nodes, values, side="right") - 1
    lower = np.clip(lower, 0, nodes.size - 2)
    left = nodes[lower]
    right = nodes[lower + 1]
    if logarithmic:
        fraction = np.log(values / left) / np.log(right / left)
    else:
        fraction = (values - left) / (right - left)
    return lower, fraction


class GridInterpolator:
    """Multilinear interpolation over one table's axes.

    Parameters
    ----------
    nodes
        One node array per axis, in table axis order.
    logarithmic
        Whether each axis is bracketed in ``log`` of its coordinate.
    names
        Axis names, used only for error messages.
    log_values
        Interpolate ``log(value)`` where all corners are positive.  Set to
        ``False`` for quantities that may legitimately be negative.
    """

    def __init__(
        self,
        nodes: Sequence[np.ndarray],
        logarithmic: Sequence[bool],
        names: Sequence[str] = (),
        log_values: bool = True,
    ) -> None:
        self._nodes = [np.asarray(item, dtype=float) for item in nodes]
        self._logarithmic = list(logarithmic)
        self._names = list(names) or [f"axis {i}" for i in range(len(self._nodes))]
        self._log_values = log_values
        if len(self._logarithmic) != len(self._nodes):
            raise ValueError("one scale flag is required per axis")

    @property
    def rank(self) -> int:
        return len(self._nodes)

    def __call__(self, grid: np.ndarray, *points) -> np.ndarray:
        if len(points) != self.rank:
            raise ValueError(
                f"this table has rank {self.rank}; got {len(points)} coordinates"
            )
        if grid.shape != tuple(item.size for item in self._nodes):
            raise ValueError("grid shape does not match the interpolator axes")

        arrays = [np.asarray(point, dtype=float) for point in points]
        scalar = all(item.ndim == 0 for item in arrays)
        shape = np.broadcast_shapes(*(item.shape for item in arrays))

        lowers, fractions = [], []
        for nodes, logarithmic, name, values in zip(
            self._nodes, self._logarithmic, self._names, arrays
        ):
            lower, fraction = bracket(
                nodes, np.broadcast_to(values, shape), logarithmic, name
            )
            lowers.append(lower)
            fractions.append(fraction)

        corners = np.empty((2 ** self.rank,) + shape, dtype=float)
        weights = np.empty_like(corners)
        for slot, offsets in enumerate(itertools.product((0, 1), repeat=self.rank)):
            corners[slot] = grid[
                tuple(lower + offset for lower, offset in zip(lowers, offsets))
            ]
            weight = np.ones(shape, dtype=float)
            for offset, fraction in zip(offsets, fractions):
                weight = weight * (fraction if offset else 1.0 - fraction)
            weights[slot] = weight

        linear = np.sum(weights * corners, axis=0)
        if not self._log_values:
            return float(linear) if scalar else linear

        positive = np.all(corners > 0.0, axis=0)
        safe = np.where(corners > 0.0, corners, 1.0)
        logarithmic_result = np.exp(np.sum(weights * np.log(safe), axis=0))
        result = np.where(positive, logarithmic_result, np.maximum(linear, 0.0))
        return float(result) if scalar else result
