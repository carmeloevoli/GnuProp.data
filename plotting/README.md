# Plotting and derived tables

Python routines that read the generated `.gpd` tables, draw them, and export
slices as plain-text, CSV, Markdown, or LaTeX tables.

Nothing here is a physics input. The C++ library owns the physics; this
directory owns presentation, and reproduces the C++ consumer-side interpolation
so a figure shows what a propagation code actually sees. It is tooling for this
repository: the supported way to consume the tables is the C++ readers, see
[consuming the tables](../docs/consuming-tables.md).

## Requirements

NumPy for reading and exporting; Matplotlib as well for the figures.

```sh
python3 -m pip install -r requirements.txt
```

The style sheet asks for LaTeX text rendering. When no `latex` binary is on
`PATH` the scripts fall back to Matplotlib's own mathtext, and `--no-usetex`
forces that fallback.

## Generating the tables to plot

The scripts look for a `.gpd` file by name in `build/`, `build-release/`,
`build-clang/`, and the repository root, so a bare file name is usually enough.
Generate them first from the repository root:

```sh
build/gnuprop-generate-photopion            --data-dir data --output build/photopion-continuous-loss.gpd
build/gnuprop-generate-pair-production      --data-dir data --output build/proton-pair-production-loss.gpd
build/gnuprop-generate-optical-depth        --data-dir data --output build/gamma-gamma-optical-depth.gpd
build/gnuprop-generate-photopion-secondaries --data-dir data --output build/photopion-secondary-production.gpd
build/gnuprop-generate-gamma-gamma-pairs    --data-dir data --output build/gamma-gamma-pair-production.gpd
build/gnuprop-generate-pair-absorption      --data-dir data --output build/inverse-compton-absorption-rate.gpd
build/gnuprop-generate-inverse-compton-secondaries --data-dir data --output build/inverse-compton-secondary-production.gpd
```

## Figures

Each script takes `--table` (name or path), `-o/--output` (written under
`figures/`), `--show`, and `--no-usetex`; `--help` lists the rest.

Figures are numbered so they can be referred to by number, and each script
writes exactly one. The order follows the cascade: the target photon fields and
the opacity they cause first, then what a proton loses to them, then what it
makes, then what becomes of the gamma rays and the pairs.

| # | Script | Schema | Shows |
| --- | --- | --- | --- |
| 01 | `plot_photon_fields.py` | analytic and `data/ebl_*_fiducial.txt` fields | CMB, Nitu2021 radio and both EBL models at one redshift, over the whole range |
| 02 | `plot_ebl_evolution.py` | `data/ebl_*_fiducial.txt` | how one EBL model evolves with redshift, with the radio background dashed for scale |
| 03 | `plot_optical_depth.py` | `gamma-gamma-optical-depth-v2` | `tau` from each background separately and their sum, and the gamma-ray horizon versus redshift |
| 04 | `plot_photopion_losses.py` | `photopion-continuous-loss-v1` | proton and neutron loss lengths, by component and redshift |
| 05 | `plot_pair_production_losses.py` | `proton-pair-production-continuous-loss-v1` | Bethe-Heitler loss lengths; `--photopion` overlays the photopion table |
| 06 | `plot_photopion_secondaries.py` | `photopion-secondary-production-rate-v1` | `x^2 R(x)` for gamma rays and neutrinos |
| 07 | `plot_gamma_gamma_pairs.py` | `gamma-gamma-pair-production-rate-v1` | inclusive electron-plus-positron kernel versus the symmetric fraction `u=min(x,1-x)` |
| 08 | `plot_inverse_compton_absorption.py` | `inverse-compton-absorption-rate-v1` | electron/positron inverse-Compton scattering mean free paths by radiation component and redshift |
| 09 | `plot_inverse_compton_secondaries.py` | `inverse-compton-secondary-production-rate-v1` | photon and scattered-lepton source kernels per logarithmic transfer-odds interval |

Figure 03 separates the backgrounds rather than showing only their sum, because
each owns a range of gamma-ray energy set by its own photon energies through the
pair-production threshold: the EBL below about 10^13 eV, the CMB through the
peak at 10^15, and the radio background filling the dip above 10^19 that would
otherwise look transparent. Its colours match Figure 01, so a field there maps
onto the opacity it causes.

Figures 01 and 02 plot `e dn/de`, photons per logarithmic energy interval, not
the `e^2 dn/de` of a conventional SED. An interaction rate integrates the target
*number* against the cross section, so this is the weighting that decides what
absorbs what -- and it is why the radio background, five decades below the EBL
in `e^2 dn/de`, carries a comparable photon number and dominates the target
range for the highest-energy photons.

```sh
./plot_ebl_evolution.py --ebl-model dominguez2011
./plot_pair_production_losses.py --photopion --ebl-model saldana2021
./plot_optical_depth.py --redshifts 0.1 0.5 1 2 --level 1
./plot_gamma_gamma_pairs.py --gamma-energy 1e20
./plot_inverse_compton_absorption.py --ebl-model dominguez2011
./plot_inverse_compton_secondaries.py --parent-energy 1e18
```

## Photon-nucleon interactions

`gamma-nucleon/` is a self-contained corner that drives SOPHIA 2.0 through
[chromo](https://github.com/impy-project/chromo). It generates both photopion
tables under `data/` -- the cross sections from SOPHIA's own routine and the
mean inelasticity from its events -- and verifies them against fresh runs. It
needs chromo on top of the requirements above; see
[gamma-nucleon/README.md](gamma-nucleon/README.md).

## Handy tables

`export_table.py` writes one slice of a table. Axes named with `--at` are
pinned to their nearest node -- no interpolation, so the exported numbers are
the stored ones -- and the axes left free become the leading columns, with the
last one varying fastest, as in the binary layout. Every style carries the
source file, schema, pinned axes, and column units in its header.

```sh
# what is in this file?
./export_table.py photopion-continuous-loss.gpd --info

# aligned ASCII, ready for np.loadtxt
./export_table.py photopion-continuous-loss.gpd --at redshift=0 \
    --field proton_beta_cmb proton_beta_ebl proton_beta_total \
    -o tables/photopion-proton-losses-z0.txt

# a LaTeX tabular for a note
./export_table.py gamma-gamma-optical-depth.gpd --at observed_gamma_energy=1e12 \
    --style latex -o tables/tau-1TeV.tex

# every cell of a 3D table as one long CSV
./export_table.py photopion-secondary-production.gpd --at redshift=0 \
    --field gamma_rate_cmb --style csv -o tables/gamma-rate-z0.csv
```

The examples in `tables/` were produced with the commands above.

## Using the package directly

```python
import sys; sys.path.insert(0, "plotting")
from gnuprop_data import open_table

tau = open_table("build/gamma-gamma-optical-depth.gpd")
print(tau.describe())                              # same summary as gnuprop-table-info
tau.tau_total("dominguez2011", 1.0e20, 0.5)        # CMB + one EBL + Nitu2021 radio
tau.horizon_energy_eV([0.1, 0.5, 1.0])             # lowest energy with tau = 1

pairs = open_table("build/gamma-gamma-pair-production.gpd")
pairs.rate_total("dominguez2011", 1.0e20, 0.1, 0.0) # inclusive e- plus e+
```

| Module | Purpose |
| --- | --- |
| `binary.py` | the `.gpd` envelope: same limits, rejections, and CRC32 as `src/binary_table.cpp` |
| `schemas.py` | one validated view per physics schema, with the C++ interpolation |
| `interp.py` | bracketing and multilinear interpolation, logarithmic where the corners allow |
| `exports.py` | slicing and the four output styles |
| `textio.py` | the canonical `data/*.txt` EBL and SOPHIA files |
| `cmb.py` | the analytic Planck target field |
| `radio.py` | the analytic Nitu2021 universal radio background |
| `units.py` | constants from `constants.hpp`, plus loss-length and loss-time conversions |
| `paths.py` | where generated tables are looked for |
| `style.py` | the style sheet, `set_axes`, and `savefig` |

Interpolation follows the C++ readers: axes are bracketed in their declared
coordinate, values are interpolated in `log` when all enclosing corners are
positive and linearly otherwise, and a point outside a tabulated domain is an
error rather than a silently clamped curve.

The alternative EBL models are never added together. `beta_total` and
`rate_total` add the selected EBL to CMB. `tau_total` additionally includes
the Nitu2021 radio component.

## Tests

```sh
python3 -m unittest discover tests
```

The tests build their own binary tables in memory, so they pass without any
generated `.gpd` file; whatever tables the checkout does have are opened and
interpolated as well.
