"""Tests for the Python companion package.

Run them from the ``plotting`` directory::

    python -m unittest discover tests

They build their own binary tables in memory, so they pass without any
generated ``.gpd`` file.  The tables that happen to be present in the usual
build directories are exercised as well.
"""

from __future__ import annotations

import io
import struct
import sys
import unittest
import zlib
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


from gnuprop_data import (  # noqa: E402
    BinaryTableError,
    GammaGammaOpticalDepthTable,
    GammaGammaPairProductionTable,
    InverseComptonAbsorptionTable,
    InverseComptonSecondaryProductionTable,
    PhotoPionLossTable,
    ProtonPairProductionLossTable,
    SchemaError,
    extract,
    format_slice,
    nitu2021_spectral_number_density,
    open_table,
    read_table,
)
from gnuprop_data.binary import LINEAR, LOGARITHMIC, MAGIC  # noqa: E402
from gnuprop_data.interp import METHODS, GridInterpolator  # noqa: E402
from gnuprop_data.paths import SEARCH_DIRECTORIES  # noqa: E402

SCALE_CODES = {LINEAR: 0, LOGARITHMIC: 1}


def encode_table(
    axes,
    fields,
    metadata,
    flags=1,
    magic=MAGIC,
    corrupt=False,
    minor=0,
    compact_axes=False,
):
    """Write a table in the v1 envelope, mirroring ``src/binary_table.cpp``."""
    body = io.BytesIO()
    body.write(
        struct.pack("<HHIIII", 1, minor, flags, len(metadata), len(axes), len(fields))
    )

    def string(text):
        encoded = text.encode("utf-8")
        body.write(struct.pack("<I", len(encoded)))
        body.write(encoded)

    for key, value in metadata.items():
        string(key)
        string(value)
    for name, unit, scale, nodes in axes:
        string(name)
        string(unit)
        body.write(struct.pack("<B", SCALE_CODES[scale]))
        body.write(struct.pack("<Q", len(nodes)))
        if compact_axes:
            nodes = np.asarray(nodes, dtype=float)
            coordinates = np.log(nodes) if scale == LOGARITHMIC else nodes
            step = (coordinates[-1] - coordinates[0]) / (nodes.size - 1)
            body.write(struct.pack("<ddd", nodes[0], nodes[-1], step))
        else:
            body.write(np.asarray(nodes, dtype="<f8").tobytes())
    for name, unit, values in fields:
        string(name)
        string(unit)
        flat = np.asarray(values, dtype="<f8").ravel()
        body.write(struct.pack("<Q", flat.size))
        body.write(flat.tobytes())

    payload = body.getvalue()
    checksum = zlib.crc32(payload) & 0xFFFFFFFF
    if corrupt:
        checksum ^= 0xFFFF
    return magic + payload + struct.pack("<I", checksum)


def photopion_bytes(energies=(1.0e18, 1.0e19, 1.0e20), redshifts=(0.0, 1.0, 2.0)):
    """A minimal but schema-valid photopion loss table."""
    energy = np.asarray(energies)
    redshift = np.asarray(redshifts)
    # beta ~ E^2 (1+z), so log-energy interpolation is exact by construction.
    base = (energy[:, None] / 1.0e18) ** 2 * (1.0 + redshift[None, :]) * 1.0e-20
    fields = []
    for nucleon, weight in (("proton", 1.0), ("neutron", 0.5)):
        for component, share in (("cmb", 0.75), ("ebl", 0.25), ("total", 1.0)):
            fields.append(
                (f"{nucleon}_beta_{component}", "s^-1", weight * share * base)
            )
    return encode_table(
        [
            ("nucleon_energy", "eV", LOGARITHMIC, energy),
            ("redshift", "1", LINEAR, redshift),
        ],
        fields,
        {"schema": "photopion-continuous-loss-v1"},
    )


def gamma_gamma_bytes(
    energies=(1.0e12, 1.0e16, 1.0e20), redshifts=(0.0, 1.0, 2.0)
):
    """A minimal gamma-gamma master including the Nitu2021 component."""
    energy = np.asarray(energies)
    redshift = np.asarray(redshifts)
    base = (energy[:, None] / 1.0e12) ** 0.25 * (1.0 + redshift[None, :])
    fields = [
        ("tau_cmb", "1", 0.5 * base),
        ("tau_saldana2021", "1", 0.2 * base),
        ("tau_dominguez2011", "1", 0.25 * base),
        ("tau_nitu2021", "1", 0.05 * base),
    ]
    return encode_table(
        [
            ("observed_gamma_energy", "eV", LOGARITHMIC, energy),
            ("source_redshift", "1", LINEAR, redshift),
        ],
        fields,
        {"schema": "gamma-gamma-optical-depth-v2"},
    )


def gamma_pair_bytes(
    energies=(1.0e14, 1.0e16), fractions=(1.0e-4, 1.0e-2, 0.5),
    redshifts=(0.0, 1.0),
):
    """A minimal combined electron+positron production master."""
    energy = np.asarray(energies)
    fraction = np.asarray(fractions)
    redshift = np.asarray(redshifts)
    base = (
        (1.0 + redshift[:, None, None])
        * (fraction[None, :, None] / 1.0e-4) ** 0.25
        * (energy[None, None, :] / 1.0e14) ** 0.5
    )
    fields = [
        ("electron_positron_rate_cmb", "s^-1", 0.5 * base),
        ("electron_positron_rate_saldana2021", "s^-1", 0.2 * base),
        ("electron_positron_rate_dominguez2011", "s^-1", 0.25 * base),
        ("electron_positron_rate_nitu2021", "s^-1", 0.05 * base),
    ]
    return encode_table(
        [
            ("redshift", "1", LINEAR, redshift),
            ("symmetric_lepton_energy_fraction", "1", LOGARITHMIC, fraction),
            ("gamma_energy", "eV", LOGARITHMIC, energy),
        ],
        fields,
        {
            "schema": "gamma-gamma-pair-production-rate-v1",
            "rate_convention": (
                "local proper-time rate; electron and positron multiplicity "
                "included"
            ),
        },
    )


def inverse_compton_bytes(
    energies=(1.0e9, 1.0e12, 1.0e15), redshifts=(0.0, 1.0, 2.0),
    particle_convention=(
        "same rate for electron, positron, or their summed distribution; "
        "no factor two"
    ),
):
    """A minimal inverse-Compton pair-absorption master."""
    energy = np.asarray(energies)
    redshift = np.asarray(redshifts)
    base = (energy[:, None] / 1.0e9) ** -0.25 * (
        1.0 + redshift[None, :]
    )
    fields = [
        ("lepton_absorption_rate_cmb", "s^-1", 0.5 * base),
        ("lepton_absorption_rate_saldana2021", "s^-1", 0.2 * base),
        ("lepton_absorption_rate_dominguez2011", "s^-1", 0.25 * base),
        ("lepton_absorption_rate_nitu2021", "s^-1", 0.05 * base),
    ]
    return encode_table(
        [
            ("local_lepton_energy", "eV", LOGARITHMIC, energy),
            ("redshift", "1", LINEAR, redshift),
        ],
        fields,
        {
            "schema": "inverse-compton-absorption-rate-v1",
            "rate_convention": (
                "local proper-time destruction rate per lepton; no dt/dz factor"
            ),
            "particle_convention": particle_convention,
        },
    )


def inverse_compton_secondary_bytes(
    energies=(1.0e9, 1.0e12), odds=(1.0e-4, 1.0, 1.0e4),
    redshifts=(0.0, 1.0), transfer_definition="o=y/(1-y), 0<y<1",
):
    """A minimal inverse-Compton photon and scattered-lepton source master."""
    energy = np.asarray(energies)
    odds = np.asarray(odds)
    redshift = np.asarray(redshifts)
    base = (
        (1.0 + redshift[:, None, None])
        * odds[None, :, None] ** 0.1
        * (energy[None, None, :] / 1.0e9) ** 0.25
    )
    fields = []
    for component, weight in (
        ("cmb", 0.5),
        ("saldana2021", 0.2),
        ("dominguez2011", 0.25),
        ("nitu2021", 0.05),
    ):
        fields.append((f"gamma_rate_{component}", "s^-1", weight * base))
        fields.append((f"lepton_rate_{component}", "s^-1", 2.0 * weight * base))
    return encode_table(
        [
            ("redshift", "1", LINEAR, redshift),
            ("energy_transfer_odds", "1", LOGARITHMIC, odds),
            ("parent_lepton_energy", "eV", LOGARITHMIC, energy),
        ],
        fields,
        {
            "schema": "inverse-compton-secondary-production-rate-v1",
            "rate_convention": (
                "local proper-time rate per incident lepton; one photon and one "
                "charge-preserving outgoing lepton per scattering"
            ),
            "particle_convention": (
                "same kernel for electron, positron, or their summed distribution; "
                "no factor two"
            ),
            "transfer_definition": transfer_definition,
            "gamma_mapping": "y=E_gamma/E_parent",
            "lepton_mapping": "y=1-E_lepton_out/E_parent",
        },
    )


class RadioBackgroundTest(unittest.TestCase):
    def test_reference_values_and_constant_comoving_scaling(self):
        planck_eV_s = 4.135667696923859e-15
        density = nitu2021_spectral_number_density(planck_eV_s * 1.0e6, 0.0)
        self.assertAlmostEqual(density / 2.1756423097862202e8, 1.0, places=13)
        self.assertAlmostEqual(
            nitu2021_spectral_number_density(planck_eV_s * 1.0e6, 2.0)
            / density,
            27.0,
            places=13,
        )

    def test_frequency_support_and_validation(self):
        planck_eV_s = 4.135667696923859e-15
        self.assertEqual(
            nitu2021_spectral_number_density(planck_eV_s * 500.0), 0.0
        )
        self.assertEqual(
            nitu2021_spectral_number_density(planck_eV_s * 2.0e12), 0.0
        )
        with self.assertRaises(ValueError):
            nitu2021_spectral_number_density(1.0e-8, -0.1)


class BinaryFormatTest(unittest.TestCase):
    def setUp(self):
        self.directory = Path(__file__).with_name("_scratch")
        self.directory.mkdir(exist_ok=True)
        self.path = self.directory / "table.gpd"

    def tearDown(self):
        if self.path.exists():
            self.path.unlink()
        if self.directory.exists() and not any(self.directory.iterdir()):
            self.directory.rmdir()

    def write(self, payload: bytes) -> Path:
        self.path.write_bytes(payload)
        return self.path

    def test_reads_axes_fields_and_metadata(self):
        table = read_table(self.write(photopion_bytes()))
        self.assertEqual(table.shape, (3, 3))
        self.assertEqual(table.axis_names, ("nucleon_energy", "redshift"))
        self.assertEqual(table.schema, "photopion-continuous-loss-v1")
        self.assertEqual(table.axis("redshift").scale, LINEAR)
        self.assertEqual(table.axis("nucleon_energy").unit, "eV")
        self.assertEqual(len(table.fields), 6)

    def test_last_axis_varies_fastest(self):
        axes = [
            ("energy", "eV", LOGARITHMIC, [1.0, 10.0]),
            ("redshift", "1", LINEAR, [0.0, 1.0, 2.0]),
        ]
        values = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
        table = read_table(
            self.write(encode_table(axes, [("rate", "s^-1", values)], {}))
        )
        np.testing.assert_allclose(
            table.values("rate"), [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]
        )

    def test_reconstructs_compact_regular_axes(self):
        energy = np.geomspace(1.0, 1.0e4, 5)
        redshift = np.linspace(0.0, 2.0, 3)
        payload = encode_table(
            [
                ("proton_energy", "eV", LOGARITHMIC, energy),
                ("redshift", "1", LINEAR, redshift),
            ],
            [("value", "s^-1", np.arange(15.0))],
            {"schema": "scalar-transport-table-v1"},
            flags=3,
            minor=1,
            compact_axes=True,
        )
        table = read_table(self.write(payload))
        np.testing.assert_allclose(table.axes[0].nodes, energy)
        np.testing.assert_allclose(table.axes[1].nodes, redshift)

    def test_opens_a_compact_scalar_transport_table(self):
        energy = np.geomspace(1.0e18, 1.0e20, 3)
        redshift = np.linspace(0.0, 2.0, 3)
        values = (energy[:, None] / 1.0e18) ** 2 * np.exp(redshift[None, :])
        payload = encode_table(
            [
                ("proton_energy", "eV", LOGARITHMIC, energy),
                ("redshift", "1", LINEAR, redshift),
            ],
            [("value", "s^-1", values)],
            {
                "schema": "scalar-transport-table-v1",
                "source_schema": "proton-pair-production-continuous-loss-v1",
                "quantity_id": "bethe_heitler_fractional_energy_loss_rate",
                "projectile": "proton",
                "target_photon_field": "CMB",
                "value_interpolation": "hybrid-log-linear",
            },
            flags=3,
            minor=1,
            compact_axes=True,
        )
        view = open_table(self.write(payload))
        view.require_identity(
            "bethe_heitler_fractional_energy_loss_rate", "proton", "CMB"
        )
        self.assertAlmostEqual(
            view.value(1.0e19, 0.5), 100.0 * np.exp(0.5), places=11
        )

    def test_opens_a_compact_gamma_pair_transport_table(self):
        redshift = np.linspace(0.0, 1.0, 2)
        fraction = np.geomspace(1.0e-4, 0.5, 3)
        energy = np.geomspace(1.0e14, 1.0e16, 2)
        values = (
            (1.0 + redshift[:, None, None])
            * fraction[None, :, None]
            * (energy[None, None, :] / 1.0e14)
        )
        payload = encode_table(
            [
                ("redshift", "1", LINEAR, redshift),
                (
                    "symmetric_lepton_energy_fraction",
                    "1",
                    LOGARITHMIC,
                    fraction,
                ),
                ("gamma_energy", "eV", LOGARITHMIC, energy),
            ],
            [("value", "s^-1", values)],
            {
                "schema": "scalar-transport-table-v1",
                "source_schema": "gamma-gamma-pair-production-rate-v1",
                "quantity_id": "gamma_gamma_pair_production_rate",
                "projectile": "gamma",
                "secondary": "electron_positron",
                "target_photon_field": "CMB_Dominguez2011_Nitu2021",
                "rate_convention": (
                    "local proper-time rate; electron and positron "
                    "multiplicity included"
                ),
                "value_interpolation": "hybrid-log-linear",
            },
            flags=3,
            minor=1,
            compact_axes=True,
        )
        view = open_table(self.write(payload))
        view.require_identity(
            "gamma_gamma_pair_production_rate",
            "gamma",
            "CMB_Dominguez2011_Nitu2021",
            "electron_positron",
        )
        self.assertGreater(view.value(0.5, fraction[1], 1.0e15), 0.0)

    def test_opens_a_compact_inverse_compton_secondary_table(self):
        redshift = np.linspace(0.0, 1.0, 2)
        odds = np.geomspace(1.0e-6, 1.0e6, 3)
        energy = np.geomspace(1.0e9, 1.0e15, 2)
        values = (
            (1.0 + redshift[:, None, None])
            * odds[None, :, None] ** 0.1
            * (energy[None, None, :] / 1.0e9) ** 0.25
        )
        payload = encode_table(
            [
                ("redshift", "1", LINEAR, redshift),
                ("energy_transfer_odds", "1", LOGARITHMIC, odds),
                ("parent_lepton_energy", "eV", LOGARITHMIC, energy),
            ],
            [("value", "s^-1", values)],
            {
                "schema": "scalar-transport-table-v1",
                "source_schema": (
                    "inverse-compton-secondary-production-rate-v1"
                ),
                "quantity_id": (
                    "inverse_compton_secondary_production_rate"
                ),
                "projectile": "electron_positron",
                "secondary": "gamma",
                "target_photon_field": "CMB_Dominguez2011_Nitu2021",
                "rate_convention": (
                    "local proper-time rate per incident lepton; one photon "
                    "and one charge-preserving outgoing lepton per scattering"
                ),
                "particle_convention": (
                    "same kernel for electron, positron, or their summed "
                    "distribution; no factor two"
                ),
                "transfer_definition": "o=y/(1-y), 0<y<1",
                "gamma_mapping": "y=E_gamma/E_parent",
                "lepton_mapping": "y=1-E_lepton_out/E_parent",
                "value_interpolation": "hybrid-log-linear",
            },
            flags=3,
            minor=1,
            compact_axes=True,
        )
        view = open_table(self.write(payload))
        view.require_identity(
            "inverse_compton_secondary_production_rate",
            "electron_positron",
            "CMB_Dominguez2011_Nitu2021",
            "gamma",
        )
        self.assertGreater(view.value(0.5, 1.0, 1.0e12), 0.0)

    def test_rejects_foreign_magic(self):
        with self.assertRaises(BinaryTableError):
            read_table(self.write(encode_table([], [], {}, magic=b"NOTGNUPD")))

    def test_rejects_corrupt_checksum(self):
        with self.assertRaises(BinaryTableError):
            read_table(self.write(photopion_bytes()[:-4] + b"\x00\x00\x00\x00"))

    def test_rejects_trailing_data(self):
        with self.assertRaises(BinaryTableError):
            read_table(self.write(photopion_bytes() + b"junk"))

    def test_rejects_unknown_flags(self):
        with self.assertRaises(BinaryTableError):
            read_table(
                self.write(
                    encode_table(
                        [("energy", "eV", LOGARITHMIC, [1.0, 2.0])],
                        [("rate", "s^-1", [1.0, 2.0])],
                        {},
                        flags=5,
                    )
                )
            )

    def test_rejects_non_monotonic_axis(self):
        with self.assertRaises(BinaryTableError):
            read_table(
                self.write(
                    encode_table(
                        [("energy", "eV", LOGARITHMIC, [1.0, 1.0])],
                        [("rate", "s^-1", [1.0, 2.0])],
                        {},
                    )
                )
            )

    def test_rejects_mismatched_field_length(self):
        with self.assertRaises(BinaryTableError):
            read_table(
                self.write(
                    encode_table(
                        [("energy", "eV", LOGARITHMIC, [1.0, 2.0, 3.0])],
                        [("rate", "s^-1", [1.0, 2.0])],
                        {},
                    )
                )
            )


class InterpolationTest(unittest.TestCase):
    def setUp(self):
        self.directory = Path(__file__).with_name("_scratch")
        self.directory.mkdir(exist_ok=True)
        self.path = self.directory / "photopion.gpd"
        self.path.write_bytes(photopion_bytes())
        self.table = PhotoPionLossTable.read(self.path)

    def tearDown(self):
        self.path.unlink()
        if not any(self.directory.iterdir()):
            self.directory.rmdir()

    def test_reproduces_node_values(self):
        grid = self.table.grid("proton", "total")
        for i, energy in enumerate(self.table.energy_eV):
            for j, redshift in enumerate(self.table.redshift):
                self.assertAlmostEqual(
                    self.table.beta("proton", "total", energy, redshift)
                    / grid[i, j],
                    1.0,
                    places=12,
                )

    def test_power_law_is_exact_in_log_energy(self):
        # beta ~ E^2 at fixed z, so log-log interpolation must be exact.
        expected = (5.0e18 / 1.0e18) ** 2 * 1.0e-20
        self.assertAlmostEqual(
            self.table.beta("proton", "total", 5.0e18, 0.0) / expected, 1.0, places=12
        )

    def test_accepts_arrays_and_broadcasting(self):
        energies = np.array([1.0e18, 1.0e19, 1.0e20])
        result = self.table.beta("proton", "cmb", energies, 0.0)
        self.assertEqual(result.shape, energies.shape)
        np.testing.assert_allclose(
            result, self.table.grid("proton", "cmb")[:, 0], rtol=1.0e-12
        )

    def test_rejects_points_outside_the_domain(self):
        with self.assertRaises(ValueError):
            self.table.beta("proton", "total", 1.0e21, 0.0)
        with self.assertRaises(ValueError):
            self.table.beta("proton", "total", 1.0e19, 4.0)

    def test_rejects_unknown_component(self):
        with self.assertRaises(SchemaError):
            self.table.beta("proton", "saldana2021", 1.0e19, 0.0)

    def test_rejects_a_foreign_schema(self):
        with self.assertRaises(SchemaError):
            ProtonPairProductionLossTable.read(self.path)

    def test_falls_back_to_linear_at_a_zero_corner(self):
        nodes = [np.array([1.0, 10.0]), np.array([0.0, 1.0])]
        interpolate = GridInterpolator(nodes, [True, False], ["energy", "z"])
        grid = np.array([[0.0, 2.0], [4.0, 6.0]])
        # All four corners enclose a zero, so the result is the plain average.
        self.assertAlmostEqual(interpolate(grid, np.sqrt(10.0), 0.5), 3.0)

    def test_never_returns_a_negative_rate(self):
        nodes = [np.array([1.0, 10.0]), np.array([0.0, 1.0])]
        interpolate = GridInterpolator(nodes, [True, False], ["energy", "z"])
        grid = np.array([[-4.0, 0.0], [0.0, 0.0]])
        self.assertEqual(interpolate(grid, 1.0, 0.0), 0.0)


class GammaGammaSchemaTest(unittest.TestCase):
    def setUp(self):
        self.directory = Path(__file__).with_name("_scratch")
        self.directory.mkdir(exist_ok=True)
        self.path = self.directory / "gamma-gamma.gpd"
        self.path.write_bytes(gamma_gamma_bytes())
        self.table = GammaGammaOpticalDepthTable.read(self.path)

    def tearDown(self):
        self.path.unlink()
        if not any(self.directory.iterdir()):
            self.directory.rmdir()

    def test_requires_the_nitu2021_component(self):
        self.assertEqual(
            self.table.table.field_names,
            (
                "tau_cmb",
                "tau_saldana2021",
                "tau_dominguez2011",
                "tau_nitu2021",
            ),
        )

    def test_total_adds_cmb_one_ebl_and_radio(self):
        energy = self.table.energy_eV[-1]
        redshift = self.table.redshift[-1]
        expected = sum(
            self.table.tau(component, energy, redshift)
            for component in ("cmb", "dominguez2011", "nitu2021")
        )
        self.assertAlmostEqual(
            self.table.tau_total("dominguez2011", energy, redshift), expected
        )

    def test_rejects_an_unknown_radio_model(self):
        with self.assertRaises(SchemaError):
            self.table.tau_total(
                "dominguez2011", self.table.energy_eV[0], 0.0, "unknown"
            )


class GammaGammaPairProductionSchemaTest(unittest.TestCase):
    def setUp(self):
        self.directory = Path(__file__).with_name("_scratch")
        self.directory.mkdir(exist_ok=True)
        self.path = self.directory / "gamma-gamma-pairs.gpd"
        self.path.write_bytes(gamma_pair_bytes())
        self.table = GammaGammaPairProductionTable.read(self.path)

    def tearDown(self):
        self.path.unlink()
        if not any(self.directory.iterdir()):
            self.directory.rmdir()

    def test_applies_pair_energy_symmetry(self):
        lower = self.table.rate("cmb", 1.0e15, 1.0e-2, 0.5)
        upper = self.table.rate("cmb", 1.0e15, 0.99, 0.5)
        self.assertAlmostEqual(lower / upper, 1.0, places=12)

    def test_total_adds_cmb_one_ebl_and_radio(self):
        expected = sum(
            self.table.rate(component, 1.0e15, 1.0e-2, 0.5)
            for component in ("cmb", "dominguez2011", "nitu2021")
        )
        self.assertAlmostEqual(
            self.table.rate_total(
                "dominguez2011", 1.0e15, 1.0e-2, 0.5
            ),
            expected,
        )

    def test_returns_zero_outside_stored_fraction_tail(self):
        self.assertEqual(self.table.rate("cmb", 1.0e15, 1.0, 0.0), 0.0)
        self.assertEqual(self.table.rate("cmb", 1.0e15, 1.0e-8, 0.0), 0.0)
        self.assertEqual(self.table.rate("cmb", 1.0e15, np.nan, 0.0), 0.0)


class InverseComptonAbsorptionSchemaTest(unittest.TestCase):
    def setUp(self):
        self.directory = Path(__file__).with_name("_scratch")
        self.directory.mkdir(exist_ok=True)
        self.path = self.directory / "inverse-compton.gpd"
        self.path.write_bytes(inverse_compton_bytes())
        self.table = InverseComptonAbsorptionTable.read(self.path)

    def tearDown(self):
        self.path.unlink()
        if not any(self.directory.iterdir()):
            self.directory.rmdir()

    def test_total_adds_cmb_one_ebl_and_radio(self):
        expected = sum(
            self.table.rate(component, 1.0e12, 1.0)
            for component in ("cmb", "dominguez2011", "nitu2021")
        )
        self.assertAlmostEqual(
            self.table.rate_total("dominguez2011", 1.0e12, 1.0), expected
        )

    def test_rejects_wrong_particle_convention(self):
        bad = self.directory / "inverse-compton-bad.gpd"
        bad.write_bytes(inverse_compton_bytes(particle_convention="inclusive"))
        try:
            with self.assertRaises(SchemaError):
                InverseComptonAbsorptionTable.read(bad)
        finally:
            bad.unlink()

    def test_rejects_sub_rest_energy(self):
        bad = self.directory / "inverse-compton-sub-rest.gpd"
        bad.write_bytes(inverse_compton_bytes(energies=(1.0e4, 1.0e5, 1.0e6)))
        try:
            with self.assertRaises(SchemaError):
                InverseComptonAbsorptionTable.read(bad)
        finally:
            bad.unlink()


class InverseComptonSecondarySchemaTest(unittest.TestCase):
    def setUp(self):
        self.directory = Path(__file__).with_name("_scratch")
        self.directory.mkdir(exist_ok=True)
        self.path = self.directory / "inverse-compton-secondaries.gpd"
        self.path.write_bytes(inverse_compton_secondary_bytes())
        self.table = InverseComptonSecondaryProductionTable.read(self.path)

    def tearDown(self):
        self.path.unlink()
        if not any(self.directory.iterdir()):
            self.directory.rmdir()

    def test_maps_photon_and_outgoing_lepton_fractions_to_transfer_odds(self):
        transfer = 1.0 / (1.0 + 1.0e4)
        gamma = self.table.rate("gamma", "cmb", 1.0e9, transfer, 0.0)
        lepton = self.table.rate("lepton", "cmb", 1.0e9, 1.0 - transfer, 0.0)
        self.assertAlmostEqual(gamma, self.table.grid("gamma", "cmb")[0, 0, 0])
        self.assertAlmostEqual(
            lepton, self.table.grid("lepton", "cmb")[0, 0, 0]
        )

    def test_total_adds_cmb_one_ebl_and_radio(self):
        expected = sum(
            self.table.rate("gamma", component, 1.0e12, 0.5, 1.0)
            for component in ("cmb", "dominguez2011", "nitu2021")
        )
        self.assertAlmostEqual(
            self.table.rate_total(
                "gamma", "dominguez2011", 1.0e12, 0.5, 1.0
            ),
            expected,
        )

    def test_returns_zero_outside_stored_endpoint_coverage(self):
        self.assertEqual(
            self.table.rate("gamma", "cmb", 1.0e12, 1.0e-8, 0.0), 0.0
        )
        self.assertEqual(
            self.table.rate("lepton", "cmb", 1.0e12, 1.0, 0.0), 0.0
        )
        self.assertEqual(
            self.table.rate("lepton", "cmb", 1.0e12, 1.0e-300, 0.0), 0.0
        )

    def test_rejects_wrong_transfer_coordinate(self):
        bad = self.directory / "inverse-compton-secondaries-bad.gpd"
        bad.write_bytes(
            inverse_compton_secondary_bytes(transfer_definition="y=E_gamma/E")
        )
        try:
            with self.assertRaises(SchemaError):
                InverseComptonSecondaryProductionTable.read(bad)
        finally:
            bad.unlink()


class ExportTest(unittest.TestCase):
    def setUp(self):
        self.directory = Path(__file__).with_name("_scratch")
        self.directory.mkdir(exist_ok=True)
        self.path = self.directory / "photopion.gpd"
        self.path.write_bytes(photopion_bytes())
        self.table = read_table(self.path)

    def tearDown(self):
        self.path.unlink()
        if not any(self.directory.iterdir()):
            self.directory.rmdir()

    def test_pinning_an_axis_leaves_one_column_per_field(self):
        data = extract(
            self.table,
            fields=["proton_beta_total"],
            fixed={"redshift": 1.0},
            source="photopion.gpd",
        )
        self.assertEqual(len(data.columns), 2)
        self.assertEqual(data.row_count, 3)
        np.testing.assert_allclose(
            data.columns[1].values, self.table.values("proton_beta_total")[:, 1]
        )
        self.assertEqual(data.fixed["redshift"], (1.0, 1.0))

    def test_pinning_snaps_to_the_nearest_node(self):
        data = extract(self.table, fixed={"redshift": 1.2})
        self.assertEqual(data.fixed["redshift"], (1.2, 1.0))

    def test_free_axes_give_one_row_per_cell(self):
        data = extract(self.table, fields=["proton_beta_cmb"])
        self.assertEqual(data.row_count, 9)
        self.assertEqual(len(data.columns), 3)

    def test_text_output_reads_back_with_loadtxt(self):
        data = extract(
            self.table, fields=["proton_beta_total"], fixed={"redshift": 0.0}
        )
        text = format_slice(data, "text", precision=12)
        energy, beta = np.loadtxt(io.StringIO(text), unpack=True)
        np.testing.assert_allclose(energy, self.table.axis(0).nodes, rtol=1.0e-10)
        np.testing.assert_allclose(
            beta, self.table.values("proton_beta_total")[:, 0], rtol=1.0e-10
        )

    def test_csv_output_reads_back_with_loadtxt(self):
        data = extract(
            self.table, fields=["proton_beta_total"], fixed={"redshift": 0.0}
        )
        text = format_slice(data, "csv", precision=12)
        rows = [line for line in text.splitlines() if not line.startswith("#")]
        self.assertEqual(
            rows[0], "nucleon_energy [eV],proton_beta_total [s^-1]"
        )
        energy, beta = np.loadtxt(
            io.StringIO("\n".join(rows[1:])), delimiter=",", unpack=True
        )
        np.testing.assert_allclose(energy, self.table.axis(0).nodes, rtol=1.0e-10)
        np.testing.assert_allclose(
            beta, self.table.values("proton_beta_total")[:, 0], rtol=1.0e-10
        )

    def test_every_style_carries_the_schema(self):
        data = extract(
            self.table, fixed={"redshift": 0.0}, source="photopion.gpd"
        )
        for style in ("text", "csv", "markdown", "latex"):
            self.assertIn(
                "photopion-continuous-loss-v1", format_slice(data, style)
            )

    def test_rejects_an_unknown_axis(self):
        with self.assertRaises(KeyError):
            extract(self.table, fixed={"rapidity": 1.0})


class GeneratedTableTest(unittest.TestCase):
    """Exercise whatever real tables this checkout happens to have."""

    def test_generated_tables_open_and_interpolate(self):
        found = sorted(
            {
                path.name: path
                for directory in SEARCH_DIRECTORIES
                if directory.is_dir()
                for path in sorted(directory.glob("*.gpd"))
            }.values()
        )
        if not found:
            self.skipTest("no generated .gpd tables in this checkout")
        for path in found:
            with self.subTest(table=path.name):
                table = read_table(path)
                self.assertGreater(table.cell_count, 0)
                self.assertIn("shape:", table.describe())
                if not table.schema:
                    continue
                try:
                    view = open_table(path)
                except SchemaError:
                    continue
                centre = [axis.nodes[axis.size // 2] for axis in table.axes]
                for field in table.field_names:
                    self.assertTrue(
                        np.isfinite(view.interpolate(field, *centre))
                    )


if __name__ == "__main__":
    unittest.main()


class CubicInterpolationTest(unittest.TestCase):
    """The cubic mode has to beat linear without breaking the zero contract."""

    NODES = np.geomspace(1.0, 1.0e4, 40)

    def interpolator(self, method):
        return GridInterpolator([self.NODES], [True], ["energy"], method=method)

    def test_reproduces_a_power_law_exactly(self):
        # A power law is a straight line in log-log, so both methods are exact.
        query = np.geomspace(1.05, 9.0e3, 400)
        for method in METHODS:
            values = self.interpolator(method)(self.NODES**-2.5, query)
            np.testing.assert_allclose(values, query**-2.5, rtol=1.0e-12)

    def test_beats_linear_on_curvature(self):
        # log(y) quadratic in log(x): a cubic stencil captures it exactly, a
        # linear one cannot.
        grid = np.exp(-0.35 * np.log(self.NODES) ** 2)
        query = np.geomspace(1.05, 9.0e3, 400)
        expected = np.exp(-0.35 * np.log(query) ** 2)
        linear = np.abs(self.interpolator("linear")(grid, query) / expected - 1.0)
        cubic = np.abs(self.interpolator("cubic")(grid, query) / expected - 1.0)
        self.assertGreater(linear.max(), 1.0e-3)
        self.assertLess(cubic.max(), 1.0e-12)

    def test_never_rings_negative_across_a_threshold(self):
        grid = np.where(self.NODES < 100.0, 0.0, self.NODES**-2.5)
        values = self.interpolator("cubic")(grid, np.geomspace(1.05, 9.0e3, 2000))
        self.assertTrue(np.all(values >= 0.0))
        self.assertTrue(np.all(np.isfinite(values)))

    def test_falls_back_to_linear_beside_a_zero(self):
        grid = np.where(self.NODES < 100.0, 0.0, self.NODES**-2.5)
        # A point in the first cell above the threshold has zeros in its cubic
        # stencil, so both methods must agree there.
        first = np.flatnonzero(grid > 0.0)[0]
        query = np.sqrt(self.NODES[first] * self.NODES[first + 1])
        self.assertAlmostEqual(
            self.interpolator("cubic")(grid, query),
            self.interpolator("linear")(grid, query),
            places=15,
        )

    def test_rejects_an_unknown_method(self):
        with self.assertRaises(ValueError):
            GridInterpolator([self.NODES], [True], ["energy"], method="quadratic")

    def test_schema_views_expose_the_method(self):
        directory = Path(__file__).with_name("_scratch")
        directory.mkdir(exist_ok=True)
        path = directory / "photopion.gpd"
        path.write_bytes(photopion_bytes())
        try:
            for method in METHODS:
                view = PhotoPionLossTable.read(path, method=method)
                self.assertEqual(view.method, method)
                self.assertTrue(
                    np.isfinite(view.beta("proton", "total", 5.0e18, 0.0))
                )
        finally:
            path.unlink()
            if not any(directory.iterdir()):
                directory.rmdir()
