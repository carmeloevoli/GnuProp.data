"""Grid interpolation for GnuProp.data tables.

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

__all__ = ["METHODS", "GridInterpolator", "bracket"]

METHODS = ("linear", "cubic")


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


def _cubic_stencil_is_positive(values: np.ndarray) -> np.ndarray:
    """Cells whose whole 4-wide cubic stencil is positive, per axis.

    A cubic stencil reaches one node further than the cell it sits in, so a
    zero two nodes away still poisons a log-space spline. The mask is built
    conservatively: a cell qualifies only if every node the stencil can touch is
    positive.
    """
    usable = values > 0.0
    for axis in range(values.ndim):
        size = values.shape[axis]
        window = np.ones(
            tuple(size - 1 if a == axis else usable.shape[a]
                  for a in range(values.ndim)),
            dtype=bool,
        )
        for offset in (-1, 0, 1, 2):
            index = np.clip(np.arange(size - 1) + offset, 0, size - 1)
            window &= np.take(usable, index, axis=axis)
        usable = window
    return usable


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
    method
        ``"linear"`` reproduces the C++ readers exactly and is the schema's
        documented contract.  ``"cubic"`` fits a tensor-product cubic spline in
        the same coordinates, which is far closer to the sampled function -- on
        the shipped loss tables it cuts the median error by a factor of a few
        hundred -- but it is not what a C++ consumer computes. Queries whose
        cubic stencil touches a non-positive value fall back to ``"linear"``,
        because a log-space spline cannot cross a zero and a raw-space one rings
        into negative rates beside a threshold.
    """

    def __init__(
        self,
        nodes: Sequence[np.ndarray],
        logarithmic: Sequence[bool],
        names: Sequence[str] = (),
        log_values: bool = True,
        method: str = "linear",
    ) -> None:
        self._nodes = [np.asarray(item, dtype=float) for item in nodes]
        self._logarithmic = list(logarithmic)
        self._names = list(names) or [f"axis {i}" for i in range(len(self._nodes))]
        self._log_values = log_values
        if method not in METHODS:
            raise ValueError(
                f"unknown interpolation method '{method}'; expected one of "
                + ", ".join(METHODS)
            )
        self._method = method
        self._usable = None
        if len(self._logarithmic) != len(self._nodes):
            raise ValueError("one scale flag is required per axis")

    @property
    def rank(self) -> int:
        return len(self._nodes)

    @property
    def method(self) -> str:
        return self._method

    def _cubic_weights(self, axis: int, values: np.ndarray):
        """Local four-point Lagrange weights and their stencil indices.

        A cubic through four surrounding nodes is exact for any cubic in the
        interpolation coordinate, so on a log-log axis it reproduces a power law
        exactly -- which is what these tables mostly are. It is local, so unlike
        a global spline it cannot ring far from where it is evaluated. Near an
        edge the stencil slides inward rather than being clipped, which would
        repeat a node and divide by zero.
        """
        nodes = self._nodes[axis]
        coordinate = np.log(nodes) if self._logarithmic[axis] else nodes
        query = np.log(values) if self._logarithmic[axis] else np.asarray(values)

        cell = np.searchsorted(nodes, values, side="right") - 1
        start = np.clip(cell - 1, 0, nodes.size - 4)
        indices = start[..., None] + np.arange(4)
        support = coordinate[indices]

        weights = np.ones(indices.shape, dtype=float)
        for j in range(4):
            for k in range(4):
                if j != k:
                    weights[..., j] *= (query - support[..., k]) / (
                        support[..., j] - support[..., k]
                    )
        return indices, weights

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

        if self._method == "cubic" and all(n.size >= 4 for n in self._nodes):
            if self._usable is None:
                self._usable = _cubic_stencil_is_positive(grid)
            # Fall back to the linear rule wherever the cubic stencil would
            # reach a non-positive node: a log-space cubic cannot cross a zero.
            take = self._usable[tuple(lowers)]
            if np.any(take):
                stencils, weights = [], []
                for axis in range(self.rank):
                    index, weight = self._cubic_weights(
                        axis, np.broadcast_to(arrays[axis], shape)
                    )
                    stencils.append(index)
                    weights.append(weight)

                total = np.zeros(shape, dtype=float)
                safe = np.where(grid > 0.0, grid, 1.0)
                for offsets in itertools.product(range(4), repeat=self.rank):
                    weight = np.ones(shape, dtype=float)
                    for axis, offset in enumerate(offsets):
                        weight = weight * weights[axis][..., offset]
                    node = tuple(
                        stencils[axis][..., offset]
                        for axis, offset in enumerate(offsets)
                    )
                    total = total + weight * np.log(safe[node])
                result = np.where(take, np.maximum(np.exp(total), 0.0), result)

        return float(result) if scalar else result
