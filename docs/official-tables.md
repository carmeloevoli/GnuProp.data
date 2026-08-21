# The official table set

`cmake --build build --target production-tables` regenerates every table at its
production settings and publishes them to `output/`. This directory, rather
than the multi-component generator masters under `build/production-masters/`,
is the artifact distributed to propagation codes.

## One scalar function per file

Every official file contains exactly one physical scalar field named `value`.
Its file name and checked metadata identify:

- the process and quantity;
- the projectile;
- the produced secondary, when the table is a production kernel;
- the target radiation field.

Examples are:

```text
photopion-continuous-loss_proton_CMB.gpd
photopion-continuous-loss_neutron_CMB_Dominguez2011.gpd
proton-pair-production-loss_proton_CMB_Saldana2021.gpd
photopion-secondary-production_proton_to_gamma_CMB.gpd
photopion-secondary-production_proton_to_all-neutrinos_CMB_Dominguez2011.gpd
gamma-gamma-optical-depth_gamma_CMB_Dominguez2011_Nitu2021.gpd
gamma-gamma-absorption-rate_gamma_CMB_Dominguez2011_Nitu2021.gpd
gamma-gamma-pair-production_gamma_to_electron-positron_CMB_Dominguez2011_Nitu2021.gpd
inverse-compton-absorption-rate_electron-positron_CMB_Dominguez2011_Nitu2021.gpd
inverse-compton-secondary-production_electron-positron_to_gamma_CMB_Dominguez2011_Nitu2021.gpd
inverse-compton-secondary-production_electron-positron_to_electron-positron_CMB_Dominguez2011_Nitu2021.gpd
```

This is the logical column layout of a rank-N file:

```text
x                         value
x  y                      value
x  y  z                   value
```

The binary payload does not repeat the coordinate columns for every cell.
Instead, its header holds each regular axis as its physical minimum, physical
maximum, node count, and step in the declared interpolation coordinate. The
step is `dx` for a linear axis and `d(ln x)` for a logarithmic one. Only the
dense scalar array is stored, with the last axis varying fastest.

This representation is smaller and permits the C++ interpolator to compute a
cell index directly from `(x-x_min)/dx`, without searching axis vectors. The
text exporter can still materialize literal `x [y z] value`
columns when needed.

## Radiation-field targets

Proton/neutron losses and photopion secondary production have five target
variants:

| suffix | contents |
| --- | --- |
| `_CMB` | the microwave background alone |
| `_Dominguez2011`, `_Saldana2021` | that fiducial EBL alone |
| `_CMB_Dominguez2011`, `_CMB_Saldana2021` | CMB plus that EBL, summed cell by cell |

The two EBL models are alternatives and are never summed with one another. A
transport code normally selects one ready-to-use `_CMB_<EblModel>` file, so no
component lookup or run-time addition is needed.

Gamma and electron/positron electromagnetic quantities additionally include
the Nitu2021 radio background:

| suffix | contents |
| --- | --- |
| `_Nitu2021` | Nitu et al. 2021 radio background alone |
| `_CMB_Nitu2021` | CMB plus the radio background |
| `_CMB_Dominguez2011_Nitu2021`, `_CMB_Saldana2021_Nitu2021` | complete CMB plus one EBL plus radio target |

Together with the five variants above, this gives nine electromagnetic
targets. A transport code normally selects a complete
`_CMB_<EblModel>_Nitu2021` rate.

The complete set has 79 files:

| quantity | identities | targets | files |
| --- | --- | ---: | ---: |
| photopion continuous loss | proton, neutron | 5 | 10 |
| proton Bethe-Heitler continuous loss | proton | 5 | 5 |
| photopion secondary production | proton to gamma, proton to all neutrinos | 5 | 10 |
| gamma-gamma optical depth | gamma | 9 | 9 |
| local gamma-gamma absorption rate | gamma | 9 | 9 |
| gamma-gamma electron-plus-positron production | gamma to electron+positron | 9 | 9 |
| inverse-Compton scattering absorption | electron or positron | 9 | 9 |
| inverse-Compton secondary production | electron/positron to gamma; electron/positron to same-charge lepton | 9 each | 18 |

## Master tables and exact sums

Generators retain multi-field master tables because all photon-field
components share an integration. Masters may also use explicit, irregular
author-model axes. They are build intermediates, not the public transport
interface.

Publication first samples all official axes regularly, then splits every
master field into a scalar file. CMB+EBL and CMB+EBL+radio sums are exact array sums, not
interpolated approximations, because every stored quantity is linear in the
target photon density. When a generator already supplies a sum, that array is
carried over unchanged.

The two photopion masters—one for each EBL model—must produce identical CMB
arrays. The publisher checks this and aborts if their grids or values differ.

## Production grids

| quantity | axes | nodes |
| --- | --- | --- |
| photopion continuous loss | nucleon energy, redshift | 161 x 79 |
| proton pair production | proton energy, redshift | 161 x 79 |
| gamma-gamma optical depth | observed gamma energy, source redshift | 141 x 79 |
| gamma-gamma absorption rate | local gamma energy, redshift | 141 x 79 |
| photopion secondary production | redshift, energy fraction, proton energy | 79 x 384 x 144 |
| gamma-gamma pair production | redshift, symmetric lepton fraction, local gamma energy | 79 x 384 x 141 |
| inverse-Compton pair absorption | local lepton energy, redshift | 141 x 79 |
| inverse-Compton secondary production | redshift, energy-transfer odds, parent-lepton energy | 79 x 384 x 141 |

Nucleon energies span `10^15`--`10^23 eV`, gamma energies
`10^9`--`10^23 eV`, and secondary parent-proton energies
`10^15`--`10^24 eV`. Redshift reaches 3.9.
The gamma-gamma pair fraction is `u=min(x,1-x)`, with
`x=E_lepton/E_gamma`, and spans `10^-14`--`0.5`; the stored rate already
includes both the electron and positron.
Inverse-Compton absorption uses the same `10^9`--`10^23 eV` local-energy range;
its rate is per lepton and applies unchanged to a summed electron-plus-positron
state.
The inverse-Compton source axis spans transferred fractions from `10^-14` to
`1-10^-14`, represented as logarithmic odds `o=y/(1-y)`. For photons,
`y=E_gamma/E_parent`; for outgoing leptons,
`y=1-E_lepton,out/E_parent`. Each source table is per incident lepton and
contains no implicit electron/positron factor two.

## Sidecars and reading

Every `.gpd` file has a `.txt` sidecar giving the logical columns, axis units,
scales, minima, maxima, steps and node counts, the value range, and complete
provenance metadata. `output/README.md` indexes the set.

All official files are consumed through
`gnuprop::data::ScalarTransportTable`. It validates the scalar schema and its
physical identity at load time and performs allocation-free 1-D, 2-D, or 3-D
queries. See [consuming the tables](consuming-tables.md).
