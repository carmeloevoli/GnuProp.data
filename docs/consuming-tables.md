# Consuming the official tables from C++

GnuProp.data is meant to be linked, not re-parsed by every propagation code.
The installed C++17 library has no third-party runtime dependencies:

```cmake
find_package(GnuPropData REQUIRED)
target_link_libraries(your_code PRIVATE GnuProp::data)
```

## One reader for every published quantity

Official files all use `scalar-transport-table-v1`: one regular grid, exactly
one field named `value`, and explicit projectile, secondary, quantity and
target-photon-field metadata.

```cpp
#include "gnuprop/data/scalar_transport_table.hpp"

const auto loss = gnuprop::data::ScalarTransportTable::read(path);
loss.require_identity("photopion_fractional_energy_loss_rate",
                      "proton", "CMB_Dominguez2011");

const double beta = loss.value(1.0e20, 0.5); // s^-1
```

`require_identity` is intended to run once while wiring the solver. It prevents
a valid but physically wrong file—for example a neutron or Saldana table—from
being silently connected to a proton/Dominguez loss term.

Production tables use their natural axis order:

```cpp
const auto production = gnuprop::data::ScalarTransportTable::read(path);
production.require_identity("photopion_secondary_production_rate",
                            "proton", "CMB_Dominguez2011", "gamma");

const double rate = production.value(redshift, energy_fraction,
                                     proton_energy_eV); // s^-1
```

Gamma-gamma pair production uses a symmetric fraction coordinate to avoid
storing the identical `x` and `1-x` branches:

```cpp
const auto pairs = gnuprop::data::ScalarTransportTable::read(path);
pairs.require_identity("gamma_gamma_pair_production_rate", "gamma",
                       "CMB_Dominguez2011_Nitu2021",
                       "electron_positron");

const double x = electron_energy_eV / gamma_energy_eV;
const double u = std::min(x, 1.0 - x);
const double rate = pairs.value(redshift, u, gamma_energy_eV); // s^-1
```

The value is already the inclusive electron-plus-positron spectrum. Do not
multiply it by two. Fractions outside `(0,1)` have zero physical rate and
should be rejected before calling the generic interpolator.

Inverse-Compton pair absorption is a two-dimensional local rate:

```cpp
const auto ic = gnuprop::data::ScalarTransportTable::read(path);
ic.require_identity("inverse_compton_absorption_rate", "electron_positron",
                    "CMB_Dominguez2011_Nitu2021");

const double gamma_ic = ic.value(lepton_energy_eV, redshift); // s^-1
```

This is a rate per lepton. It applies unchanged when the transported state is
the sum of electrons and positrons, without a factor of two. It is a scattering
removal coefficient; use the matching differential source tables as follows:

```cpp
const auto gamma_source = gnuprop::data::ScalarTransportTable::read(gamma_path);
gamma_source.require_identity(
    "inverse_compton_secondary_production_rate", "electron_positron",
    "CMB_Dominguez2011_Nitu2021", "gamma");

const double x_gamma = gamma_energy_eV / parent_energy_eV;
const double gamma_odds = x_gamma / (1.0 - x_gamma);
const double R_gamma = gamma_source.value(
    redshift, gamma_odds, parent_energy_eV); // s^-1 per d x_gamma

const auto lepton_source =
    gnuprop::data::ScalarTransportTable::read(lepton_path);
lepton_source.require_identity(
    "inverse_compton_secondary_production_rate", "electron_positron",
    "CMB_Dominguez2011_Nitu2021", "electron_positron");

const double x_out = outgoing_lepton_energy_eV / parent_energy_eV;
const double lepton_odds = (1.0 - x_out) / x_out;
const double R_lepton = lepton_source.value(
    redshift, lepton_odds, parent_energy_eV); // s^-1 per d x_out
```

The second axis stores the odds of the transferred fraction `y`. Therefore
`y=x_gamma` for the photon table, while `y=1-x_out` for the outgoing-lepton
table. Values outside the tabulated odds range are zero physical support, not
points to clamp to an endpoint.

The supported quantities are:

| `quantity_id` | projectile | optional secondary | unit |
| --- | --- | --- | --- |
| `photopion_fractional_energy_loss_rate` | proton or neutron | — | `s^-1` |
| `bethe_heitler_fractional_energy_loss_rate` | proton | — | `s^-1` |
| `photopion_secondary_production_rate` | proton | gamma or `all_neutrinos` | `s^-1` |
| `gamma_gamma_pair_production_rate` | gamma | `electron_positron` | `s^-1` |
| `gamma_gamma_absorption_rate` | gamma | — | `s^-1` |
| `inverse_compton_absorption_rate` | `electron_positron` | — | `s^-1` |
| `inverse_compton_secondary_production_rate` | `electron_positron` | gamma or `electron_positron` | `s^-1` |
| `gamma_gamma_optical_depth` | gamma | — | `1` |

## Constant-time axis lookup

Published axes are regular in their declared interpolation coordinate. Their
binary headers store physical minimum, physical maximum, node count and
coordinate step. For a linear axis the step is `dx`; for a logarithmic axis it
is `d(ln x)`.

The reader therefore computes brackets arithmetically in O(1). It performs no
string dispatch and no binary search in the query path. Positive cell values
are pre-transformed once, so a query needs only the four or eight multilinear
weights and one final exponential. At a cell touching a true zero, values are
interpolated linearly and clamped non-negative.

The fast overloads allocate nothing:

```cpp
table.value(x);
table.value(x, y);
table.value(x, y, z);
```

`axis_range(i)`, `axis_size(i)`, and `axis_coordinate_step(i)` expose the
header grid. The last axis varies fastest in storage.

## Domain and target rules

Queries outside any axis domain throw instead of clamping. A silently clamped
interaction rate is generally more dangerous than a stopped transport run.

The two EBL models are alternatives. For proton processes, prefer a
ready-to-use target such as `CMB_Dominguez2011`. For gamma absorption, the
complete target is for example `CMB_Dominguez2011_Nitu2021`, containing CMB,
one EBL, and the radio background exactly once. Do not add another component
already named in the target. The checked `target_photon_field` metadata makes
the selected combination explicit.

## Internal master readers

The older process-specific readers remain useful for generator regression tests
and multi-component master files. Masters may contain explicit irregular axes
and several fields. They are not the distributed GnuProp interface; the
standalone installed-package test publishes the masters and consumes the same
scalar files that a release ships.

For another language, the binary format is fully specified and the Python
`ScalarTransportTable` is the reference implementation. Text, CSV, Markdown,
and LaTeX exports can materialize literal `x [y z] value` rows, but repeating
coordinate columns is intentionally avoided in the compact binary artifact.
