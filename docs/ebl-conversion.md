# EBL source provenance and conversion

Author-supplied tables and GnuProp.data runtime tables have different roles:

```text
unchanged author files -> model-specific converter -> canonical photon density
                       -> generic PhotonField      -> interaction tables
```

The author files are archival inputs. They retain the original column layout,
units, conventions, headers, and numerical precision. Converted files are
generated artifacts and should not replace them. Each EBL model gets its own
converter because wavelength units, tabulated quantities, redshift grids, and
proper/comoving conventions differ across publications.

Archived inputs live in `data/original/<model>/`. Only each model's fiducial
intensity table is currently converted. Uncertainty and optical-depth tables
are checksum-protected provenance material, not runtime inputs.

## Canonical photon-field table

`write_ebl_photon_field` writes a comment header followed by four columns:

```text
redshift, photon_energy_eV,
spectral_number_density_m^-3_eV^-1,
integral_n_over_E2_m^-3_eV^-2
```

Rows are grouped by increasing redshift; photon energy increases within each
group. `photon_energy_eV` is the local proper photon energy measured by a
comoving observer at that tabulated redshift; it is not the energy to which the
same photon would redshift at `z=0`. Both density columns are physical densities
at that redshift. A consumer converts units as needed but must not apply another
`(1+z)^3` factor or redshift the energy axis again before evaluating the local
interaction rate.

`TabulatedPhotonField` uses logarithmic interpolation where all required values
are positive and non-negative linear interpolation next to true zero-valued
source boundaries. This permits models such as Saldana-Lopez et al. (2021),
whose supplied `z=6` intensity slice is zero, without replacing physical zeros
with arbitrary floors.

## Saldana-Lopez et al. (2021)

The source table contains wavelength in micrometres and comoving
`lambda I_lambda` in `nW m^-2 sr^-1` at 37 redshifts. For each source cell the
model-specific converter uses

```text
E[eV] = hc / lambda
n_physical(E,z) = (1+z)^3 (4 pi / c) (lambda I_lambda) / E^2,
```

including the `nW -> W` and `J -> eV` unit conversions. The factor `(1+z)^3`
turns the author table's comoving density convention into the physical density
required by the local interaction rate.

The cumulative integral is evaluated segment by segment. Positive density
nodes are treated as a power law in energy; a non-negative trapezoid in
`log(E)` is used when a segment contains an exact zero.

Parsing is based on comments and numeric columns, not a fixed number of header
lines. Consequently all 250 author-supplied wavelength rows are retained, and
the failure mode of a fixed line count -- skipping ten lines past a seven-line
header, silently discarding the first three data rows -- cannot occur.

```sh
build/gnuprop-convert-saldana2021 \
  --source-dir data/original/ebl_saldana_2021 \
  --output build/ebl-saldana2021-fiducial.txt
```

## Domínguez et al. (2011)

The author table contains 50 wavelengths from `0.101` to `1000 micrometres`
and comoving `lambda I_lambda` in `nW m^-2 sr^-1` at 18 redshifts from `0` to
`3.9`. Its dedicated converter validates this exact layout and applies the
same intensity-to-physical-density equation above. It does not reuse the
Saldana-Lopez parser or assume that another EBL model has identical axes.

This interpretation follows equation 7 of the supplied publication, which
labels the EBL spectrum as comoving, while equation 15 uses the proper photon
number density in the interaction integral. Thus `(1+z)^3` is applied once in
the converter. At every redshift the source wavelength is converted through
`E=hc/lambda` into the corresponding local proper photon energy.

```sh
build/gnuprop-convert-dominguez2011 \
  --source-dir data/original/ebl_dominguez_2011 \
  --output build/ebl-dominguez2011-fiducial.txt
```

## Adding another EBL model

A new converter should:

- keep the downloaded author files unchanged and record their official URLs,
  publication, version or date, and checksums;
- validate the model's exact column count, axes, units, and allowed values;
- document whether its source density is proper or comoving;
- return the canonical two-axis `data::Table` schema;
- add conversion reference values and boundary tests;
- use `write_ebl_photon_field` for the common output representation.
