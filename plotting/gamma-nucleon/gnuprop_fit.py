"""The shipped SOPHIA-fit inelasticity, with its constants read from the C++.

`SophiaFitPhotoPionInelasticity` lives in `src/sophia_fit_inelasticity.cpp`.
Rather than copying its four numbers into Python, where they would quietly go
stale, this module parses them out of the source, so a comparison always runs
against the model the library actually ships.

The closed form itself is mirrored here.  That is the one duplicated thing, so
`read_fit_parameters` checks that the source still has the shape this mirror
assumes and fails loudly if it does not.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Optional, Union

import numpy as np

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
SOURCE_PATH = REPOSITORY_ROOT / "src" / "sophia_fit_inelasticity.cpp"
HEADER_PATH = (
    REPOSITORY_ROOT / "include" / "gnuprop" / "physics" / "sophia_fit_inelasticity.hpp"
)

REQUIRED_CONSTANTS = (
    "normalization",
    "scale_eV",
    "low_energy_power",
    "transition_shape",
)

# Tokens that must still be present for the mirrored expression below to be a
# faithful copy of the C++ one.
REQUIRED_TOKENS = (
    "rest_frame_photon_energy_eV / scale_eV",
    "std::pow(x, low_energy_power)",
    "low_energy_power / transition_shape",
    "normalization * numerator / transition",
)

__all__ = [
    "FitParameters",
    "SOURCE_PATH",
    "mean_inelasticity",
    "read_fit_parameters",
]


class FitSourceError(RuntimeError):
    """Raised when the C++ source no longer matches what this module mirrors."""


@dataclass(frozen=True)
class FitParameters:
    """The four constants of `SophiaFitPhotoPionInelasticity`."""

    normalization: float
    scale_eV: float
    low_energy_power: float
    transition_shape: float
    model_id: str = "SOPHIAfit-inelasticity-v1"
    source: Optional[Path] = None

    @property
    def plateau(self) -> float:
        """The high-energy limit of the fit."""
        return self.normalization

    def summary(self) -> str:
        return (
            f"{self.model_id}: kappa = {self.normalization:g} x^{self.low_energy_power:g} "
            f"/ (1 + x^{self.low_energy_power / self.transition_shape:g})"
            f"^{self.transition_shape:g}, x = eps'/{self.scale_eV:g} eV"
        )


def _parse_constants(text: str) -> Dict[str, float]:
    pattern = re.compile(
        r"constexpr\s+double\s+(\w+)\s*=\s*([-+0-9.eE]+)\s*;", re.MULTILINE
    )
    return {name: float(value) for name, value in pattern.findall(text)}


def read_fit_parameters(path: Union[str, Path] = SOURCE_PATH) -> FitParameters:
    """Read the fit constants out of the C++ implementation."""
    path = Path(path)
    text = path.read_text()

    missing_tokens = [token for token in REQUIRED_TOKENS if token not in text]
    if missing_tokens:
        raise FitSourceError(
            f"'{path}' no longer has the expression this module mirrors "
            f"(missing: {'; '.join(missing_tokens)}). Update mean_inelasticity() "
            "here before trusting any comparison."
        )

    constants = _parse_constants(text)
    missing = [name for name in REQUIRED_CONSTANTS if name not in constants]
    if missing:
        raise FitSourceError(
            f"'{path}' does not define {', '.join(missing)}"
        )
    if constants["transition_shape"] == 0.0:
        raise FitSourceError("transition_shape cannot be zero")

    model_id = "SOPHIAfit-inelasticity-v1"
    if HEADER_PATH.exists():
        match = re.search(r'return\s+"([^"]+)"', HEADER_PATH.read_text())
        if match:
            model_id = match.group(1)

    return FitParameters(
        normalization=constants["normalization"],
        scale_eV=constants["scale_eV"],
        low_energy_power=constants["low_energy_power"],
        transition_shape=constants["transition_shape"],
        model_id=model_id,
        source=path,
    )


def mean_inelasticity(
    rest_frame_photon_energy_eV, parameters: Optional[FitParameters] = None
):
    """Evaluate the fit; a mirror of `SophiaFitPhotoPionInelasticity`.

    The argument is the photon energy in the nucleon rest frame, in eV.  The
    C++ model ignores the projectile, so protons and neutrons share one curve.
    """
    if parameters is None:
        parameters = read_fit_parameters()
    energy = np.asarray(rest_frame_photon_energy_eV, dtype=float)
    if np.any(~np.isfinite(energy)) or np.any(energy <= 0.0):
        raise ValueError("rest-frame photon energy must be finite and positive")

    x = energy / parameters.scale_eV
    numerator = x**parameters.low_energy_power
    transition = (
        1.0 + x ** (parameters.low_energy_power / parameters.transition_shape)
    ) ** parameters.transition_shape
    return parameters.normalization * numerator / transition
