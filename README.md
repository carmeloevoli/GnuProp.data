# GnuProp.data

GnuProp.data builds reproducible interaction and energy-loss tables for
ultra-high-energy cosmic rays, gamma rays, and neutrinos propagating through
intergalactic space. The tables are intended for shared use by SimProp,
GnuProp, BRAVE, and other propagation codes.

The first production path provides:

- a C++17 library with validated multidimensional tables;
- a compact, versioned, checksummed binary format;
- analytic CMB and tabulated EBL photon fields;
- unchanged Domínguez et al. and Saldana-Lopez et al. source tables under
  `data/original/`, with separate model-specific C++ converters to the
  canonical physical-density representation;
- SOPHIA proton and neutron cross sections and mean inelasticities, both
  measured tables regenerated from SOPHIA itself rather than fitted;
- proton and neutron photopion continuous-loss table generation;
- Kelner-Aharonian photopion gamma and flavour-summed neutrino production
  tables, including the published erratum and separate CMB/fiducial-EBL
  components;
- Chodorowski et al. proton Bethe-Heitler pair-production losses with a
  replaceable loss kernel and separate CMB/fiducial-EBL table components;
- Breit-Wheeler pair production and gamma-ray optical-depth tables for the
  CMB and both fiducial EBL models;
- a table inspection command and dependency-free tests.

## Build and test

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
```

Inspect a generated binary table with:

```sh
build/gnuprop-table-info path/to/table.gpd
```

Convert the original Saldana-Lopez et al. fiducial intensity table without
modifying the author data:

```sh
build/gnuprop-convert-saldana2021 \
  --source-dir data/original/ebl_saldana_2021 \
  --output build/ebl-saldana2021-fiducial.txt
```

Convert the Kelner-Aharonian photopion parameters into the canonical
two-channel production kernel, gamma rays and flavour-summed neutrinos:

```sh
build/gnuprop-convert-kelner2008 \
  --source-dir data/original/xsecs_kelner_2018 \
  --output data/kernels_photopion_kelner2008.txt
```

The Domínguez et al. fiducial table has its own parser and converter:

```sh
build/gnuprop-convert-dominguez2011 \
  --source-dir data/original/ebl_dominguez_2011 \
  --output build/ebl-dominguez2011-fiducial.txt
```

Only fiducial intensity tables are converted at present. Published uncertainty
and optical-depth tables are retained under `data/original/` for provenance,
but are not physics inputs.

Generate the default `10^15`--`10^23 eV` CMB plus fiducial Domínguez EBL
photopion table on the EBL model's native redshift grid:

```sh
build/gnuprop-generate-photopion \
  --data-dir data \
  --output photopion-continuous-loss.gpd
```

Generate gamma-ray optical depths versus observed energy and source redshift:

```sh
build/gnuprop-generate-optical-depth \
  --data-dir data \
  --output gamma-gamma-optical-depth.gpd
```

The output keeps `tau_cmb`, `tau_saldana2021`, and `tau_dominguez2011`
separate. Add the CMB component to one selected EBL model; the two EBL models
are alternatives and must not be added together.

Generate proton pair-production fractional loss rates versus local energy and
redshift:

```sh
build/gnuprop-generate-pair-production \
  --data-dir data \
  --output proton-pair-production-loss.gpd
```

This table likewise keeps `proton_beta_cmb`, `proton_beta_saldana2021`, and
`proton_beta_dominguez2011` separate. Each beta is a local proper-time rate in
`s^-1`.

Generate photopion gamma and neutrino production rates in the downstream
`(z,x,E_p)` layout:

```sh
build/gnuprop-generate-photopion-secondaries \
  --data-dir data \
  --output photopion-secondary-production.gpd
```

The six fields keep gamma/neutrino and CMB/Saldana-Lopez/Domínguez components
separate. They are local physical rates in `s^-1`; consumers must not apply an
additional `(1+z)^3` factor.

## Plotting and derived tables

`plotting/` holds the Python companion: a read-only parser for the binary
format, one validated view per physics schema reproducing the C++ consumer-side
interpolation, figure scripts for every generated table, and a `.gpd`-to-text
exporter for ASCII, CSV, Markdown, and LaTeX tables.

```sh
plotting/plot_pair_production_losses.py --photopion
plotting/export_table.py photopion-continuous-loss.gpd --at redshift=0 --style latex
```

It needs NumPy, and Matplotlib for the figures; the C++ build does not depend
on it. See [plotting/README.md](plotting/README.md).

See [the architecture](docs/architecture.md),
[EBL conversion and provenance](docs/ebl-conversion.md),
[photopion calculation](docs/photopion-continuous-loss.md),
[photopion secondary production](docs/photopion-secondary-production.md),
[proton pair-production losses](docs/proton-pair-production-loss.md),
[gamma-ray optical depth](docs/gamma-gamma-optical-depth.md), and
[binary format](docs/binary-format.md) for the public contracts and physics
conventions.
