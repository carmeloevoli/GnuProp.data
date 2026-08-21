# GnuProp.data

GnuProp.data builds reproducible interaction and energy-loss tables for
ultra-high-energy cosmic rays, gamma rays, and neutrinos propagating through
intergalactic space. The tables are intended for shared use by SimProp,
GnuProp, BRAVE, and other propagation codes.

The first production path provides:

- a C++17 library with validated multidimensional tables and no third-party
  runtime dependencies;
- a compact, versioned, checksummed binary format;
- analytic CMB and Nitu et al. 2021 radio-background photon fields, plus
  tabulated EBL fields;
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
- Breit-Wheeler pair production, local gamma-ray absorption rates, and
  line-of-sight optical-depth tables for the CMB, both fiducial EBL models,
  and the Nitu et al. 2021 universal radio background;
- Aharonian-Atoyan-Nagapetyan differential gamma-gamma pair-production
  kernels for inclusive electron-plus-positron injection, with the CMB, both
  fiducial EBL models, and Nitu2021 radio component kept separate;
- Klein-Nishina inverse-Compton scattering absorption rates for electrons and
  positrons on the CMB, both fiducial EBL models, and Nitu2021 radio field;
- differential inverse-Compton photon and charge-preserving scattered-lepton
  source kernels using the Jones (1968) isotropic Klein-Nishina spectrum;
- a table inspection command and dependency-free tests.

## Scope of this release

Enough processes to propagate protons, and to carry the gamma rays and
neutrinos they make, with the limits stated rather than implied:

| Particle | Covered | Not covered |
| --- | --- | --- |
| Protons and neutrons | photopion continuous losses; proton Bethe-Heitler pair production | nuclei and photodisintegration; the `Z^2/A` nuclear scaling is deliberately not applied |
| Gamma rays and pairs | local `gamma-gamma` absorption rates, line-of-sight optical depths, differential electron-plus-positron injection, and inverse-Compton removal plus gamma/electron redistribution kernels | synchrotron losses and complete electromagnetic-cascade evolution |
| Neutrinos | photopion production, flavour-summed at the source | flavour mixing over the propagation baseline; the separate electron and muon channels exist in the model but are not tabulated |

Loss rates are local proper-time rates: adiabatic losses and any `dt/dz` are
the propagation code's, not this project's. The two EBL models are alternatives
throughout and are never summed. Gamma tables additionally carry the Nitu2021
radio component and provide ready-to-use CMB+EBL+radio sums.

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

Build the official table set -- every process at its production settings, split
into one scalar file per projectile, secondary and radiation target, with a
`.txt` sidecar for each -- with:

```sh
cmake --build build --target production-tables
```

It takes several minutes and writes `output/`, which is the artifact a
collaborator receives. Names such as
`photopion-continuous-loss_proton_CMB_Dominguez2011.gpd` state both projectile
and target; gamma files such as
`gamma-gamma-absorption-rate_gamma_CMB_Dominguez2011_Nitu2021.gpd` include the
radio model explicitly. Only the scalar field is stored; regular axes are reconstructed
from minimum, maximum, node count and coordinate step in the header. See
[the official table set](docs/official-tables.md).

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
  --output gamma-gamma-optical-depth.gpd \
  --absorption-output gamma-gamma-absorption-rate.gpd
```

The master outputs keep CMB, Saldana-Lopez, Domínguez, and Nitu2021 radio
components separate.
The absorption table contains local proper-time rates `c/lambda` in `s^-1`;
the optical-depth table contains the corresponding line-of-sight integrals.

Generate inclusive electron-plus-positron injection from gamma-gamma pair
production in the high-resolution `(z,u,E_gamma)` layout, with
`u=min(x,1-x)` and `x=E_lepton/E_gamma`:

```sh
build/gnuprop-generate-gamma-gamma-pairs \
  --data-dir data \
  --output gamma-gamma-pair-production.gpd
```

The table includes both charges, so a consumer must not apply another factor
of two. It is a local proper-time source kernel in `s^-1`.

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

Generate the inverse-Compton scattering destruction rate used by GnuProp's
pair transport equation:

```sh
build/gnuprop-generate-pair-absorption \
  --data-dir data \
  --output inverse-compton-absorption-rate.gpd
```

The rate is per electron or positron and also applies unchanged to a state
holding their sum. It is a Boltzmann absorption coefficient, not a continuous
loss rate. Generate its matching differential source kernels with:

```sh
build/gnuprop-generate-inverse-compton-secondaries \
  --data-dir data \
  --output inverse-compton-secondary-production.gpd
```

The source master contains photon and charge-preserving outgoing-lepton rates
on the same logarithmic transfer-odds axis. The publisher separates them into
explicit `electron-positron_to_gamma` and
`electron-positron_to_electron-positron` transport identities.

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

Release history is in [CHANGELOG.md](CHANGELOG.md).

To use these tables from another C++17 code, see
[consuming the tables](docs/consuming-tables.md).

See [the official table set](docs/official-tables.md),
[the architecture](docs/architecture.md),
[EBL conversion and provenance](docs/ebl-conversion.md),
[photopion calculation](docs/photopion-continuous-loss.md),
[photopion secondary production](docs/photopion-secondary-production.md),
[proton pair-production losses](docs/proton-pair-production-loss.md),
[gamma-ray optical depth](docs/gamma-gamma-optical-depth.md),
[gamma-gamma pair production](docs/gamma-gamma-pair-production.md),
[inverse-Compton pair absorption](docs/inverse-compton-absorption.md),
[inverse-Compton secondary production](docs/inverse-compton-secondary-production.md), and
[binary format](docs/binary-format.md) for the public contracts and physics
conventions.
