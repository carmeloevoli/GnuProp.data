"""Python companion to GnuProp.data: read the tables, plot them, export them.

The package is read-only with respect to the C++ project.  It parses the
``.gpd`` binary format, reproduces the consumer-side interpolation of the C++
readers, and turns slices into figures or into plain-text, CSV, Markdown, and
LaTeX tables.

    from gnuprop_data import open_table
    tau = open_table("gamma-gamma-optical-depth.gpd")
    tau.tau_total("dominguez2011", 1.0e12, 0.5)
"""

from __future__ import annotations

from .binary import Axis, BinaryTableError, Field, ReadLimits, Table, read_table
from .cmb import CMB_TEMPERATURE_K, cmb_spectral_number_density
from .exports import extract, format_slice, write_slice
from .interp import GridInterpolator
from .paths import (
    DATA_DIRECTORY,
    FIGURE_DIRECTORY,
    REPOSITORY_ROOT,
    TABLE_DIRECTORY,
    find_table,
)
from .radio import nitu2021_spectral_number_density
from .schemas import (
    EBL_LABELS,
    EBL_MODELS,
    RADIO_MODELS,
    GammaGammaOpticalDepthTable,
    GammaGammaPairProductionTable,
    InverseComptonAbsorptionTable,
    InverseComptonSecondaryProductionTable,
    PhotoPionLossTable,
    PhotoPionSecondaryProductionTable,
    ProtonPairProductionLossTable,
    ScalarTransportTable,
    SchemaError,
    open_table,
)
from .textio import read_photon_field, read_sophia_cross_section

__version__ = "0.2.0"

__all__ = [
    "Axis",
    "BinaryTableError",
    "CMB_TEMPERATURE_K",
    "DATA_DIRECTORY",
    "EBL_LABELS",
    "EBL_MODELS",
    "RADIO_MODELS",
    "FIGURE_DIRECTORY",
    "Field",
    "GammaGammaOpticalDepthTable",
    "GammaGammaPairProductionTable",
    "InverseComptonAbsorptionTable",
    "InverseComptonSecondaryProductionTable",
    "GridInterpolator",
    "PhotoPionLossTable",
    "PhotoPionSecondaryProductionTable",
    "ProtonPairProductionLossTable",
    "ScalarTransportTable",
    "REPOSITORY_ROOT",
    "ReadLimits",
    "SchemaError",
    "TABLE_DIRECTORY",
    "Table",
    "cmb_spectral_number_density",
    "extract",
    "find_table",
    "format_slice",
    "nitu2021_spectral_number_density",
    "open_table",
    "read_photon_field",
    "read_sophia_cross_section",
    "read_table",
    "write_slice",
    "__version__",
]
