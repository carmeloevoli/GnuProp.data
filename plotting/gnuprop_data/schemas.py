"""Schema-aware views over GnuProp.data tables.

Each class validates one physics schema (identifier, axis layout, field layout)
and exposes the grid together with an interpolator that reproduces the
corresponding C++ consumer-side reader.  Prose metadata conventions are left as
plain metadata: the structural contract is what a plot depends on.

The alternative EBL models are never combined. For electromagnetic tables the
``*_total`` helpers add the selected EBL and the Nitu2021 radio background to
the CMB component.
"""

from __future__ import annotations

from pathlib import Path
from typing import Mapping, Tuple, Union

import numpy as np

from .binary import LINEAR, LOGARITHMIC, Table, read_table
from .interp import GridInterpolator
from .units import electron_mass_eV

EBL_MODELS = ("saldana2021", "dominguez2011")
RADIO_MODELS = ("nitu2021",)

EBL_LABELS = {
    "cmb": "CMB",
    "saldana2021": "EBL (Saldana-Lopez 2021)",
    "dominguez2011": "EBL (Dominguez 2011)",
    "ebl": "EBL",
    "total": "total",
    "nitu2021": "radio background (Nitu et al. 2021)",
}

__all__ = [
    "EBL_LABELS",
    "EBL_MODELS",
    "RADIO_MODELS",
    "GammaGammaOpticalDepthTable",
    "GammaGammaPairProductionTable",
    "InverseComptonAbsorptionTable",
    "InverseComptonSecondaryProductionTable",
    "PhotoPionLossTable",
    "PhotoPionSecondaryProductionTable",
    "ProtonPairProductionLossTable",
    "ScalarTransportTable",
    "SchemaError",
    "open_table",
]


class SchemaError(ValueError):
    """Raised when a table does not match the schema a view requires."""


class _TableView:
    """Shared validation and accessors for a single physics schema."""

    SCHEMA: str = ""
    AXES: Tuple[Tuple[str, str, str], ...] = ()
    FIELD_UNIT: str = ""

    def __init__(self, table: Table, method: str = "linear") -> None:
        if table.schema != self.SCHEMA:
            found = table.schema or "no schema"
            raise SchemaError(
                f"expected a '{self.SCHEMA}' table, found '{found}'"
            )
        if len(table.axes) != len(self.AXES):
            raise SchemaError(
                f"'{self.SCHEMA}' requires {len(self.AXES)} axes, "
                f"found {len(table.axes)}"
            )
        for axis, (name, unit, scale) in zip(table.axes, self.AXES):
            if axis.name != name or axis.unit != unit or axis.scale != scale:
                raise SchemaError(
                    f"invalid axis in '{self.SCHEMA}' table: expected "
                    f"'{name} [{unit}]' ({scale}), found "
                    f"'{axis.name} [{axis.unit}]' ({axis.scale})"
                )
            if axis.size < 2:
                raise SchemaError(f"axis '{name}' needs at least two nodes")
        for name in self.field_names():
            field = table.field(name)
            if self.FIELD_UNIT and field.unit != self.FIELD_UNIT:
                raise SchemaError(
                    f"field '{name}' should carry unit '{self.FIELD_UNIT}', "
                    f"found '{field.unit}'"
                )

        self._table = table
        self._interpolator = GridInterpolator(
            [axis.nodes for axis in table.axes],
            [axis.is_logarithmic for axis in table.axes],
            [axis.name for axis in table.axes],
            method=method,
        )

    @classmethod
    def read(cls, path: Union[str, Path], method: str = "linear") -> "_TableView":
        """Read a ``.gpd`` file and validate it against this schema.

        ``method="linear"`` reproduces the C++ readers exactly. ``"cubic"`` is
        several hundred times closer to the sampled function; see
        ``docs/consuming-tables.md`` for the measured difference and for when
        the two matter.
        """
        return cls(read_table(path), method=method)

    @classmethod
    def field_names(cls) -> Tuple[str, ...]:
        raise NotImplementedError

    @property
    def table(self) -> Table:
        return self._table

    @property
    def metadata(self) -> Mapping[str, str]:
        return self._table.metadata

    @property
    def method(self) -> str:
        """The interpolation in use, ``"linear"`` or ``"cubic"``."""
        return self._interpolator.method

    @property
    def shape(self) -> Tuple[int, ...]:
        return self._table.shape

    def describe(self) -> str:
        return self._table.describe()

    def _axis(self, index: int) -> np.ndarray:
        return self._table.axes[index].nodes

    def _grid(self, name: str) -> np.ndarray:
        return self._table.values(name)

    def interpolate(self, field: str, *coordinates) -> np.ndarray:
        """Interpolate any field of this table, coordinates in axis order.

        The named helpers below are the readable way in; this one is for
        looping over fields without knowing the schema.
        """
        return self._interpolator(self._grid(field), *coordinates)

    def __repr__(self) -> str:
        return f"<{type(self).__name__} {self.SCHEMA} shape={self.shape}>"


class PhotoPionLossTable(_TableView):
    """``photopion-continuous-loss-v1``: nucleon photopion loss rates."""

    SCHEMA = "photopion-continuous-loss-v1"
    AXES = (
        ("nucleon_energy", "eV", LOGARITHMIC),
        ("redshift", "1", LINEAR),
    )
    FIELD_UNIT = "s^-1"
    NUCLEONS = ("proton", "neutron")
    COMPONENTS = ("cmb", "ebl", "total")

    @classmethod
    def field_names(cls) -> Tuple[str, ...]:
        return tuple(
            f"{nucleon}_beta_{component}"
            for nucleon in cls.NUCLEONS
            for component in cls.COMPONENTS
        )

    @property
    def energy_eV(self) -> np.ndarray:
        """The nucleon-energy axis."""
        return self._axis(0)

    @property
    def redshift(self) -> np.ndarray:
        return self._axis(1)

    @staticmethod
    def field_name(nucleon: str, component: str) -> str:
        if nucleon not in PhotoPionLossTable.NUCLEONS:
            raise SchemaError(f"unknown nucleon '{nucleon}'")
        if component not in PhotoPionLossTable.COMPONENTS:
            raise SchemaError(f"unknown photopion loss component '{component}'")
        return f"{nucleon}_beta_{component}"

    def grid(self, nucleon: str, component: str) -> np.ndarray:
        """Tabulated ``beta`` [s^-1] indexed as ``(energy, redshift)``."""
        return self._grid(self.field_name(nucleon, component))

    def beta(self, nucleon: str, component: str, energy_eV, redshift) -> np.ndarray:
        """Interpolated ``beta = -(1/E) dE/dt`` [s^-1] in local proper time."""
        return self._interpolator(
            self.grid(nucleon, component), energy_eV, redshift
        )


class ProtonPairProductionLossTable(_TableView):
    """``proton-pair-production-continuous-loss-v1``: Bethe-Heitler losses."""

    SCHEMA = "proton-pair-production-continuous-loss-v1"
    AXES = (
        ("proton_energy", "eV", LOGARITHMIC),
        ("redshift", "1", LINEAR),
    )
    FIELD_UNIT = "s^-1"
    COMPONENTS = ("cmb",) + EBL_MODELS

    @classmethod
    def field_names(cls) -> Tuple[str, ...]:
        return tuple(f"proton_beta_{component}" for component in cls.COMPONENTS)

    @property
    def energy_eV(self) -> np.ndarray:
        """The local total proton-energy axis."""
        return self._axis(0)

    @property
    def redshift(self) -> np.ndarray:
        return self._axis(1)

    @classmethod
    def field_name(cls, component: str) -> str:
        if component not in cls.COMPONENTS:
            raise SchemaError(
                f"unknown pair-production component '{component}'; "
                f"expected one of {', '.join(cls.COMPONENTS)}"
            )
        return f"proton_beta_{component}"

    def grid(self, component: str) -> np.ndarray:
        """Tabulated ``beta`` [s^-1] indexed as ``(energy, redshift)``."""
        return self._grid(self.field_name(component))

    def beta(self, component: str, energy_eV, redshift) -> np.ndarray:
        """Interpolated ``beta_p = -(1/E_p) dE_p/dt`` [s^-1]."""
        return self._interpolator(self.grid(component), energy_eV, redshift)

    def beta_total(self, ebl_model: str, energy_eV, redshift) -> np.ndarray:
        """CMB plus one EBL model; the two EBL models are never added."""
        _require_ebl_model(ebl_model)
        return self.beta("cmb", energy_eV, redshift) + self.beta(
            ebl_model, energy_eV, redshift
        )


class GammaGammaOpticalDepthTable(_TableView):
    """``gamma-gamma-optical-depth-v2``: line-of-sight gamma-ray attenuation."""

    SCHEMA = "gamma-gamma-optical-depth-v2"
    AXES = (
        ("observed_gamma_energy", "eV", LOGARITHMIC),
        ("source_redshift", "1", LINEAR),
    )
    FIELD_UNIT = "1"
    COMPONENTS = ("cmb",) + EBL_MODELS + RADIO_MODELS

    @classmethod
    def field_names(cls) -> Tuple[str, ...]:
        return tuple(f"tau_{component}" for component in cls.COMPONENTS)

    @property
    def energy_eV(self) -> np.ndarray:
        """The observed gamma-ray energy axis, measured at ``z=0``."""
        return self._axis(0)

    @property
    def redshift(self) -> np.ndarray:
        """The source-redshift axis."""
        return self._axis(1)

    @classmethod
    def field_name(cls, component: str) -> str:
        if component not in cls.COMPONENTS:
            raise SchemaError(
                f"unknown gamma-gamma component '{component}'; "
                f"expected one of {', '.join(cls.COMPONENTS)}"
            )
        return f"tau_{component}"

    def grid(self, component: str) -> np.ndarray:
        """Tabulated ``tau`` indexed as ``(observed energy, source redshift)``."""
        return self._grid(self.field_name(component))

    def tau(self, component: str, observed_energy_eV, source_redshift) -> np.ndarray:
        """Interpolated optical depth of one component."""
        return self._interpolator(
            self.grid(component), observed_energy_eV, source_redshift
        )

    def tau_total(
        self, ebl_model: str, observed_energy_eV, source_redshift,
        radio_model: str = "nitu2021",
    ):
        """CMB plus one EBL and the selected radio-background model."""
        _require_ebl_model(ebl_model)
        _require_radio_model(radio_model)
        return (
            self.tau("cmb", observed_energy_eV, source_redshift)
            + self.tau(ebl_model, observed_energy_eV, source_redshift)
            + self.tau(radio_model, observed_energy_eV, source_redshift)
        )

    def attenuation(
        self, ebl_model: str, observed_energy_eV, source_redshift,
        radio_model: str = "nitu2021",
    ):
        """``exp(-tau)`` for CMB plus one EBL and one radio model."""
        return np.exp(
            -np.asarray(
                self.tau_total(
                    ebl_model, observed_energy_eV, source_redshift, radio_model
                )
            )
        )

    def horizon_energy_eV(
        self,
        source_redshift,
        ebl_model: str = "dominguez2011",
        level: float = 1.0,
        samples: int = 2048,
    ) -> np.ndarray:
        """Lowest observed energy at which ``tau`` reaches ``level``.

        ``tau`` is not monotonic in energy once the CMB takes over from the
        EBL, so the *lowest* crossing is reported and ``nan`` is returned when
        the curve never reaches ``level`` inside the tabulated range.
        """
        _require_ebl_model(ebl_model)
        energies = np.geomspace(self.energy_eV[0], self.energy_eV[-1], samples)
        redshifts = np.atleast_1d(np.asarray(source_redshift, dtype=float))
        result = np.full(redshifts.shape, np.nan)
        for index, redshift in enumerate(redshifts.ravel()):
            curve = np.asarray(self.tau_total(ebl_model, energies, redshift))
            above = np.flatnonzero(curve >= level)
            if above.size == 0 or above[0] == 0:
                continue
            upper = above[0]
            lower = upper - 1
            span = curve[upper] - curve[lower]
            weight = 0.0 if span == 0.0 else (level - curve[lower]) / span
            result.ravel()[index] = np.exp(
                np.log(energies[lower])
                + weight * np.log(energies[upper] / energies[lower])
            )
        if np.ndim(source_redshift) == 0:
            return float(result.ravel()[0])
        return result


class InverseComptonAbsorptionTable(_TableView):
    """Per-lepton inverse-Compton scattering destruction rates."""

    SCHEMA = "inverse-compton-absorption-rate-v1"
    AXES = (
        ("local_lepton_energy", "eV", LOGARITHMIC),
        ("redshift", "1", LINEAR),
    )
    FIELD_UNIT = "s^-1"
    COMPONENTS = ("cmb",) + EBL_MODELS + RADIO_MODELS

    def __init__(self, table: Table, method: str = "linear") -> None:
        super().__init__(table, method=method)
        if self.metadata.get("rate_convention") != (
            "local proper-time destruction rate per lepton; no dt/dz factor"
        ):
            raise SchemaError(
                "inverse-Compton table has an unsupported rate convention"
            )
        if self.metadata.get("particle_convention") != (
            "same rate for electron, positron, or their summed distribution; "
            "no factor two"
        ):
            raise SchemaError(
                "inverse-Compton table has an unsupported particle convention"
            )
        if self.energy_eV[0] < electron_mass_eV or self.redshift[0] < 0.0:
            raise SchemaError("inverse-Compton axes exceed their domains")
        for component in self.COMPONENTS:
            values = self.grid(component)
            if not np.all(np.isfinite(values)) or np.any(values < 0.0):
                raise SchemaError(
                    "inverse-Compton absorption rates must be non-negative"
                )

    @classmethod
    def field_names(cls) -> Tuple[str, ...]:
        return tuple(
            f"lepton_absorption_rate_{component}"
            for component in cls.COMPONENTS
        )

    @property
    def energy_eV(self) -> np.ndarray:
        """Local total electron or positron energy, including rest energy."""
        return self._axis(0)

    @property
    def redshift(self) -> np.ndarray:
        return self._axis(1)

    def grid(self, component: str) -> np.ndarray:
        if component not in self.COMPONENTS:
            raise SchemaError(
                f"unknown inverse-Compton component '{component}'"
            )
        return self._grid(f"lepton_absorption_rate_{component}")

    def rate(self, component: str, lepton_energy_eV, redshift) -> np.ndarray:
        """Local proper-time destruction rate for one target component."""
        return self._interpolator(
            self.grid(component), lepton_energy_eV, redshift
        )

    def rate_total(
        self, ebl_model: str, lepton_energy_eV, redshift,
        radio_model: str = "nitu2021",
    ) -> np.ndarray:
        """CMB plus one EBL plus the selected radio background."""
        _require_ebl_model(ebl_model)
        _require_radio_model(radio_model)
        return sum(
            self.rate(component, lepton_energy_eV, redshift)
            for component in ("cmb", ebl_model, radio_model)
        )


class InverseComptonSecondaryProductionTable(_TableView):
    """Photon and scattered-lepton sources from inverse-Compton scattering."""

    SCHEMA = "inverse-compton-secondary-production-rate-v1"
    AXES = (
        ("redshift", "1", LINEAR),
        ("energy_transfer_odds", "1", LOGARITHMIC),
        ("parent_lepton_energy", "eV", LOGARITHMIC),
    )
    FIELD_UNIT = "s^-1"
    SECONDARIES = ("gamma", "lepton")
    COMPONENTS = ("cmb",) + EBL_MODELS + RADIO_MODELS

    def __init__(self, table: Table, method: str = "linear") -> None:
        super().__init__(table, method=method)
        expected = {
            "rate_convention": (
                "local proper-time rate per incident lepton; one photon and "
                "one charge-preserving outgoing lepton per scattering"
            ),
            "particle_convention": (
                "same kernel for electron, positron, or their summed "
                "distribution; no factor two"
            ),
            "transfer_definition": "o=y/(1-y), 0<y<1",
            "gamma_mapping": "y=E_gamma/E_parent",
            "lepton_mapping": "y=1-E_lepton_out/E_parent",
        }
        for key, value in expected.items():
            if self.metadata.get(key) != value:
                raise SchemaError(
                    f"inverse-Compton secondary table has an unsupported "
                    f"{key.replace('_', ' ')}"
                )
        if (
            self.redshift[0] < 0.0
            or self.energy_transfer_odds[0] <= 0.0
            or self.parent_energy_eV[0] < 1.0e9
        ):
            raise SchemaError(
                "inverse-Compton secondary axes exceed their domains"
            )
        for secondary in self.SECONDARIES:
            for component in self.COMPONENTS:
                values = self.grid(secondary, component)
                if not np.all(np.isfinite(values)) or np.any(values < 0.0):
                    raise SchemaError(
                        "inverse-Compton secondary rates must be non-negative"
                    )

    @classmethod
    def field_names(cls) -> Tuple[str, ...]:
        return tuple(
            f"{secondary}_rate_{component}"
            for component in cls.COMPONENTS
            for secondary in cls.SECONDARIES
        )

    @property
    def redshift(self) -> np.ndarray:
        return self._axis(0)

    @property
    def energy_transfer_odds(self) -> np.ndarray:
        """``o=y/(1-y)`` where ``y`` is the lepton energy transfer."""
        return self._axis(1)

    @property
    def energy_transfer_fraction(self) -> np.ndarray:
        odds = self.energy_transfer_odds
        return odds / (1.0 + odds)

    @property
    def parent_energy_eV(self) -> np.ndarray:
        """Local total energy of the incident electron or positron."""
        return self._axis(2)

    @classmethod
    def field_name(cls, secondary: str, component: str) -> str:
        if secondary not in cls.SECONDARIES:
            raise SchemaError(
                f"unknown inverse-Compton secondary '{secondary}'"
            )
        if component not in cls.COMPONENTS:
            raise SchemaError(
                f"unknown inverse-Compton component '{component}'"
            )
        return f"{secondary}_rate_{component}"

    def grid(self, secondary: str, component: str) -> np.ndarray:
        """Rate grid indexed as ``(redshift, transfer odds, parent energy)``."""
        return self._grid(self.field_name(secondary, component))

    def rate(
        self, secondary: str, component: str, parent_energy_eV,
        secondary_energy_fraction, redshift,
    ) -> np.ndarray:
        """Rate versus ``E_gamma/E_parent`` or ``E_lepton_out/E_parent``.

        For ``secondary="gamma"`` the supplied fraction is the photon energy
        fraction. For ``secondary="lepton"`` it is the outgoing-lepton energy
        fraction. Values beyond the stored endpoint coverage return zero.
        """
        if secondary not in self.SECONDARIES:
            raise SchemaError(
                f"unknown inverse-Compton secondary '{secondary}'"
            )
        fraction = np.asarray(secondary_energy_fraction, dtype=float)
        valid_fraction = (
            np.isfinite(fraction) & (fraction > 0.0) & (fraction < 1.0)
        )
        safe_fraction = np.where(valid_fraction, fraction, 0.5)
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            odds = (
                safe_fraction / (1.0 - safe_fraction)
                if secondary == "gamma"
                else (1.0 - safe_fraction) / safe_fraction
            )
        valid = (
            valid_fraction
            & (odds >= self.energy_transfer_odds[0])
            & (odds <= self.energy_transfer_odds[-1])
        )
        safe_odds = np.where(valid, odds, self.energy_transfer_odds[0])
        values = self._interpolator(
            self.grid(secondary, component), redshift, safe_odds,
            parent_energy_eV,
        )
        result = np.where(valid, values, 0.0)
        return float(result) if result.ndim == 0 else result

    def rate_total(
        self, secondary: str, ebl_model: str, parent_energy_eV,
        secondary_energy_fraction, redshift, radio_model: str = "nitu2021",
    ) -> np.ndarray:
        """CMB plus one EBL plus the selected radio background."""
        _require_ebl_model(ebl_model)
        _require_radio_model(radio_model)
        return sum(
            self.rate(
                secondary, component, parent_energy_eV,
                secondary_energy_fraction, redshift,
            )
            for component in ("cmb", ebl_model, radio_model)
        )


class PhotoPionSecondaryProductionTable(_TableView):
    """``photopion-secondary-production-rate-v1``: gamma and neutrino yields."""

    SCHEMA = "photopion-secondary-production-rate-v1"
    AXES = (
        ("redshift", "1", LINEAR),
        ("secondary_energy_fraction", "1", LOGARITHMIC),
        ("proton_energy", "eV", LOGARITHMIC),
    )
    FIELD_UNIT = "s^-1"
    SECONDARIES = ("gamma", "neutrino")
    COMPONENTS = ("cmb",) + EBL_MODELS

    @classmethod
    def field_names(cls) -> Tuple[str, ...]:
        return tuple(
            f"{secondary}_rate_{component}"
            for secondary in cls.SECONDARIES
            for component in cls.COMPONENTS
        )

    @property
    def redshift(self) -> np.ndarray:
        return self._axis(0)

    @property
    def energy_fraction(self) -> np.ndarray:
        """``x = E_secondary / E_proton`` using local energies."""
        return self._axis(1)

    @property
    def proton_energy_eV(self) -> np.ndarray:
        """The local total proton-energy axis."""
        return self._axis(2)

    @classmethod
    def field_name(cls, secondary: str, component: str) -> str:
        if secondary not in cls.SECONDARIES:
            raise SchemaError(
                f"unknown secondary '{secondary}'; v1 tables store "
                f"{' and '.join(cls.SECONDARIES)} rates"
            )
        if component not in cls.COMPONENTS:
            raise SchemaError(
                f"unknown photopion production component '{component}'"
            )
        return f"{secondary}_rate_{component}"

    def grid(self, secondary: str, component: str) -> np.ndarray:
        """Tabulated rate [s^-1] indexed as ``(redshift, x, proton energy)``."""
        return self._grid(self.field_name(secondary, component))

    def rate(
        self,
        secondary: str,
        component: str,
        proton_energy_eV,
        energy_fraction,
        redshift,
    ) -> np.ndarray:
        """Interpolated ``R(E_p, x, z)`` [s^-1] of local proper time."""
        return self._interpolator(
            self.grid(secondary, component),
            redshift,
            energy_fraction,
            proton_energy_eV,
        )

    def rate_total(
        self,
        secondary: str,
        ebl_model: str,
        proton_energy_eV,
        energy_fraction,
        redshift,
    ) -> np.ndarray:
        """CMB plus one EBL model; the two EBL models are never added."""
        _require_ebl_model(ebl_model)
        return self.rate(
            secondary, "cmb", proton_energy_eV, energy_fraction, redshift
        ) + self.rate(
            secondary, ebl_model, proton_energy_eV, energy_fraction, redshift
        )


class GammaGammaPairProductionTable(_TableView):
    """Inclusive electron+positron source from gamma-gamma absorption."""

    SCHEMA = "gamma-gamma-pair-production-rate-v1"
    AXES = (
        ("redshift", "1", LINEAR),
        ("symmetric_lepton_energy_fraction", "1", LOGARITHMIC),
        ("gamma_energy", "eV", LOGARITHMIC),
    )
    FIELD_UNIT = "s^-1"
    COMPONENTS = ("cmb",) + EBL_MODELS + RADIO_MODELS

    def __init__(self, table: Table, method: str = "linear") -> None:
        super().__init__(table, method=method)
        if self.metadata.get("rate_convention") != (
            "local proper-time rate; electron and positron multiplicity "
            "included"
        ):
            raise SchemaError(
                "gamma-gamma pair table has an unsupported multiplicity "
                "convention"
            )
        if (
            self.redshift[0] < 0.0
            or self.symmetric_energy_fraction[0] <= 0.0
            or self.symmetric_energy_fraction[-1] > 0.5
            or self.gamma_energy_eV[0] <= 0.0
        ):
            raise SchemaError("gamma-gamma pair axes exceed their domains")
        for component in self.COMPONENTS:
            values = self.grid(component)
            if not np.all(np.isfinite(values)) or np.any(values < 0.0):
                raise SchemaError("gamma-gamma pair rates must be non-negative")

    @classmethod
    def field_names(cls) -> Tuple[str, ...]:
        return tuple(
            f"electron_positron_rate_{component}"
            for component in cls.COMPONENTS
        )

    @property
    def redshift(self) -> np.ndarray:
        return self._axis(0)

    @property
    def symmetric_energy_fraction(self) -> np.ndarray:
        return self._axis(1)

    @property
    def gamma_energy_eV(self) -> np.ndarray:
        return self._axis(2)

    def grid(self, component: str) -> np.ndarray:
        if component not in self.COMPONENTS:
            raise SchemaError(
                f"unknown gamma-gamma pair-production component '{component}'"
            )
        return self._grid(f"electron_positron_rate_{component}")

    def rate(
        self, component: str, gamma_energy_eV, lepton_energy_fraction,
        redshift,
    ) -> np.ndarray:
        """Combined e-+e+ rate, using exact x <-> 1-x symmetry."""
        fraction = np.asarray(lepton_energy_fraction, dtype=float)
        symmetric = np.minimum(fraction, 1.0 - fraction)
        valid = (
            np.isfinite(fraction)
            & (fraction > 0.0)
            & (fraction < 1.0)
            & (symmetric >= self.symmetric_energy_fraction[0])
        )
        safe = np.where(
            valid, symmetric, self.symmetric_energy_fraction[0]
        )
        values = self._interpolator(
            self.grid(component), redshift, safe, gamma_energy_eV
        )
        result = np.where(valid, values, 0.0)
        return float(result) if result.ndim == 0 else result

    def rate_total(
        self, ebl_model: str, gamma_energy_eV, lepton_energy_fraction,
        redshift, radio_model: str = "nitu2021",
    ) -> np.ndarray:
        """CMB plus one EBL plus the selected radio background."""
        _require_ebl_model(ebl_model)
        _require_radio_model(radio_model)
        return sum(
            self.rate(
                component, gamma_energy_eV, lepton_energy_fraction, redshift
            )
            for component in ("cmb", ebl_model, radio_model)
        )


class ScalarTransportTable(_TableView):
    """One published scalar transport quantity on one regular grid."""

    SCHEMA = "scalar-transport-table-v1"
    FIELD_UNIT = ""

    _SPECS = {
        "photopion_fractional_energy_loss_rate": (
            "photopion-continuous-loss-v1", "s^-1",
            (("nucleon_energy", "eV", LOGARITHMIC),
             ("redshift", "1", LINEAR)),
        ),
        "bethe_heitler_fractional_energy_loss_rate": (
            "proton-pair-production-continuous-loss-v1", "s^-1",
            (("proton_energy", "eV", LOGARITHMIC),
             ("redshift", "1", LINEAR)),
        ),
        "gamma_gamma_optical_depth": (
            "gamma-gamma-optical-depth-v2", "1",
            (("observed_gamma_energy", "eV", LOGARITHMIC),
             ("source_redshift", "1", LINEAR)),
        ),
        "gamma_gamma_absorption_rate": (
            "gamma-gamma-absorption-rate-v1", "s^-1",
            (("local_gamma_energy", "eV", LOGARITHMIC),
             ("redshift", "1", LINEAR)),
        ),
        "photopion_secondary_production_rate": (
            "photopion-secondary-production-rate-v1", "s^-1",
            (("redshift", "1", LINEAR),
             ("secondary_energy_fraction", "1", LOGARITHMIC),
             ("proton_energy", "eV", LOGARITHMIC)),
        ),
        "gamma_gamma_pair_production_rate": (
            "gamma-gamma-pair-production-rate-v1", "s^-1",
            (("redshift", "1", LINEAR),
             ("symmetric_lepton_energy_fraction", "1", LOGARITHMIC),
             ("gamma_energy", "eV", LOGARITHMIC)),
        ),
        "inverse_compton_absorption_rate": (
            "inverse-compton-absorption-rate-v1", "s^-1",
            (("local_lepton_energy", "eV", LOGARITHMIC),
             ("redshift", "1", LINEAR)),
        ),
        "inverse_compton_secondary_production_rate": (
            "inverse-compton-secondary-production-rate-v1", "s^-1",
            (("redshift", "1", LINEAR),
             ("energy_transfer_odds", "1", LOGARITHMIC),
             ("parent_lepton_energy", "eV", LOGARITHMIC)),
        ),
    }

    def __init__(self, table: Table, method: str = "linear") -> None:
        if table.schema != self.SCHEMA:
            raise SchemaError(f"expected a '{self.SCHEMA}' table")
        required = (
            "source_schema", "quantity_id", "projectile",
            "target_photon_field", "value_interpolation",
        )
        for key in required:
            if not table.metadata.get(key):
                raise SchemaError(
                    f"scalar transport table requires '{key}' metadata"
                )
        if table.metadata["value_interpolation"] != "hybrid-log-linear":
            raise SchemaError("unsupported scalar interpolation contract")

        quantity_id = table.metadata["quantity_id"]
        try:
            source_schema, unit, axes = self._SPECS[quantity_id]
        except KeyError:
            raise SchemaError(
                f"unknown scalar transport quantity '{quantity_id}'"
            ) from None
        if table.metadata["source_schema"] != source_schema:
            raise SchemaError("scalar quantity does not match its source schema")
        if len(table.axes) != len(axes):
            raise SchemaError("scalar quantity has the wrong rank")
        for axis, (name, expected_unit, scale) in zip(table.axes, axes):
            if (axis.name, axis.unit, axis.scale) != (name, expected_unit, scale):
                raise SchemaError(f"invalid scalar transport axis '{axis.name}'")
            coordinates = np.log(axis.nodes) if axis.is_logarithmic else axis.nodes
            expected = np.linspace(coordinates[0], coordinates[-1], axis.size)
            if not np.allclose(
                coordinates, expected,
                rtol=256 * np.finfo(float).eps,
                atol=256 * np.finfo(float).eps,
            ):
                raise SchemaError("scalar transport axes must be regular")
        if table.field_names != ("value",) or table.field("value").unit != unit:
            raise SchemaError(
                "scalar table must contain one dimensioned value field"
            )
        if np.any(table.values("value") < 0.0):
            raise SchemaError("scalar transport values cannot be negative")

        secondary = table.metadata.get("secondary", "")
        if quantity_id == "photopion_secondary_production_rate":
            if secondary not in ("gamma", "all_neutrinos"):
                raise SchemaError("invalid photopion secondary identity")
        elif quantity_id == "gamma_gamma_pair_production_rate":
            if secondary != "electron_positron":
                raise SchemaError("invalid gamma-gamma pair secondary identity")
            if table.metadata.get("rate_convention") != (
                "local proper-time rate; electron and positron multiplicity "
                "included"
            ):
                raise SchemaError(
                    "gamma-gamma pair table has an unsupported multiplicity "
                    "convention"
                )
            if table.axes[0].nodes[0] < 0.0 or table.axes[1].nodes[-1] > 0.5:
                raise SchemaError("gamma-gamma pair axes exceed their domains")
        elif quantity_id == "inverse_compton_absorption_rate":
            if table.metadata["projectile"] != "electron_positron":
                raise SchemaError("invalid inverse-Compton projectile identity")
            if secondary or table.axes[0].nodes[0] < electron_mass_eV:
                raise SchemaError(
                    "inverse-Compton table has an invalid particle or energy domain"
                )
            if table.metadata.get("rate_convention") != (
                "local proper-time destruction rate per lepton; no dt/dz factor"
            ) or table.metadata.get("particle_convention") != (
                "same rate for electron, positron, or their summed distribution; "
                "no factor two"
            ):
                raise SchemaError(
                    "inverse-Compton table has unsupported rate conventions"
                )
        elif quantity_id == "inverse_compton_secondary_production_rate":
            if table.metadata["projectile"] != "electron_positron":
                raise SchemaError("invalid inverse-Compton projectile identity")
            if secondary not in ("gamma", "electron_positron"):
                raise SchemaError("invalid inverse-Compton secondary identity")
            if (
                table.axes[0].nodes[0] < 0.0
                or table.axes[1].nodes[0] <= 0.0
                or table.axes[2].nodes[0] < 1.0e9
            ):
                raise SchemaError(
                    "inverse-Compton secondary table has an invalid domain"
                )
            if table.metadata.get("rate_convention") != (
                "local proper-time rate per incident lepton; one photon and one "
                "charge-preserving outgoing lepton per scattering"
            ) or table.metadata.get("particle_convention") != (
                "same kernel for electron, positron, or their summed distribution; "
                "no factor two"
            ) or table.metadata.get("transfer_definition") != (
                "o=y/(1-y), 0<y<1"
            ) or table.metadata.get(
                "gamma_mapping" if secondary == "gamma" else "lepton_mapping"
            ) != (
                "y=E_gamma/E_parent"
                if secondary == "gamma"
                else "y=1-E_lepton_out/E_parent"
            ):
                raise SchemaError(
                    "inverse-Compton secondary table has unsupported conventions"
                )
        elif secondary:
            raise SchemaError("non-production scalar table declares a secondary")

        self._table = table
        self._interpolator = GridInterpolator(
            [axis.nodes for axis in table.axes],
            [axis.is_logarithmic for axis in table.axes],
            [axis.name for axis in table.axes],
            method=method,
        )

    @classmethod
    def field_names(cls) -> Tuple[str, ...]:
        return ("value",)

    @property
    def quantity_id(self) -> str:
        return self.metadata["quantity_id"]

    @property
    def projectile(self) -> str:
        return self.metadata["projectile"]

    @property
    def target_photon_field(self) -> str:
        return self.metadata["target_photon_field"]

    @property
    def secondary(self) -> str:
        return self.metadata.get("secondary", "")

    def value(self, *coordinates) -> np.ndarray:
        return self._interpolator(self._grid("value"), *coordinates)

    def require_identity(
        self, quantity_id: str, projectile: str, target: str,
        secondary: str = "",
    ) -> None:
        expected = (quantity_id, projectile, target, secondary)
        found = (
            self.quantity_id, self.projectile,
            self.target_photon_field, self.secondary,
        )
        if expected != found:
            raise SchemaError(
                f"scalar transport identity mismatch: {found} != {expected}"
            )


_VIEWS = (
    ScalarTransportTable,
    PhotoPionLossTable,
    ProtonPairProductionLossTable,
    GammaGammaOpticalDepthTable,
    InverseComptonAbsorptionTable,
    InverseComptonSecondaryProductionTable,
    GammaGammaPairProductionTable,
    PhotoPionSecondaryProductionTable,
)


def _require_ebl_model(ebl_model: str) -> None:
    if ebl_model not in EBL_MODELS:
        raise SchemaError(
            f"unknown EBL model '{ebl_model}'; expected one of "
            f"{', '.join(EBL_MODELS)}"
        )


def _require_radio_model(radio_model: str) -> None:
    if radio_model not in RADIO_MODELS:
        raise SchemaError(
            f"unknown radio-background model '{radio_model}'; expected one of "
            f"{', '.join(RADIO_MODELS)}"
        )


def open_table(path: Union[str, Path], method: str = "linear") -> _TableView:
    """Read a ``.gpd`` file and return the view matching its ``schema``."""
    table = read_table(path)
    for view in _VIEWS:
        if table.schema == view.SCHEMA:
            return view(table, method=method)
    known = ", ".join(view.SCHEMA for view in _VIEWS)
    found = table.schema or "none"
    raise SchemaError(f"no view for schema '{found}'; known schemas: {known}")
