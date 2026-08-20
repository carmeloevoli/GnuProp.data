# Consuming the tables from another code

GnuProp.data is meant to be linked or imported, not parsed. The binary format is
documented in [binary-format.md](binary-format.md), but a propagation code
should never need it: each schema has a reader, in C++ and in Python, that
validates the file and interpolates it the way the schema intends.

## Python

```sh
pip install path/to/GnuProp.data/python
```

```python
from gnuprop_data import open_table

losses = open_table("photopion-continuous-loss.gpd", method="cubic")
beta = losses.beta("proton", "total", 1.0e20, 0.0)          # s^-1

tau = open_table("gamma-gamma-optical-depth.gpd", method="cubic")
attenuation = tau.attenuation("dominguez2011", 1.0e12, 0.5)  # exp(-tau)
```

`numpy` is the only dependency, and every accessor takes arrays as well as
scalars. The package exposes the same four schemas as C++, plus `read_table`
for the raw grid and `gnuprop_data.exports` for text dumps.

### Which interpolation

`method="linear"` is the default and reproduces the C++ readers exactly, so a
Python and a C++ consumer agree to round-off. `method="cubic"` fits a local
four-point Lagrange stencil in the same coordinates. Against tables generated at
ten times the node density, on the shipped grids:

| Table | linear median | cubic median | linear 95th | cubic 95th |
| --- | --- | --- | --- | --- |
| photopion continuous loss | 0.050% | 0.0002% | 0.77% | 0.024% |
| proton pair production | 0.017% | 0.00001% | 4.34% | 0.010% |

Cubic is not a different convention, it is a better estimate of the same
function: the stencil is exact for anything cubic in the interpolation
coordinate, so it reproduces a power law in log-log to round-off, and the tables
are mostly power laws. Use it unless you need to match a C++ consumer number for
number.

Two guarantees hold in both modes. Values never go negative, and a query whose
cubic stencil would reach a non-positive node falls back to the linear rule --
a log-space cubic cannot cross a zero, and a raw-space one rings into negative
rates beside a threshold. That fallback is why the *worst-case* error at a
threshold is the same in both modes.

## C++

## Linking

```cmake
find_package(GnuPropData REQUIRED)
target_link_libraries(your_code PRIVATE GnuProp::data)
```

That is the whole integration. The library is C++17 with no third-party runtime
dependencies. `tests/consumer/` is a standalone project that does exactly this;
`ctest -R consumer_package` installs the project into a scratch prefix, runs
every generator against the installed data directory, then configures, builds,
and runs that project against the result. If it passes, an external code can
consume this release.

## Reading a table

```cpp
#include "gnuprop/physics/photopion_loss_table.hpp"

const auto losses = gnuprop::physics::PhotoPionLossTable::read(path);
const auto beta = losses.fractional_loss_rate(
    gnuprop::physics::Nucleon::proton, "total", 1.0e20, 0.0);   // s^-1
```

| Schema | Header | Reader |
| --- | --- | --- |
| `photopion-continuous-loss-v1` | `photopion_loss_table.hpp` | `PhotoPionLossTable` |
| `proton-pair-production-continuous-loss-v1` | `proton_pair_production_loss_table.hpp` | `ProtonPairProductionLossTable` |
| `gamma-gamma-optical-depth-v1` | `gamma_gamma_optical_depth_table_reader.hpp` | `GammaGammaOpticalDepthTable` |
| `photopion-secondary-production-rate-v1` | `photopion_secondary_production_table_reader.hpp` | `PhotoPionSecondaryProductionTable` |

Each reader throws on construction if the file is not the schema it expects, so
a mismatched or truncated table fails at load rather than silently returning
wrong numbers.

## Two things to get right

**Stay inside the domain.** Interpolating outside a tabulated axis throws rather
than clamping: a silently clamped rate is worse than a stopped run. Every reader
reports its domain, so test rather than catch:

```cpp
const auto [lowest, highest] = losses.nucleon_energy_range_eV();
```

**Do not add the two EBL models.** They are alternatives. Every table keeps the
CMB component separate so a consumer picks one model and adds it:

```cpp
const auto tau = depth.optical_depth("cmb", energy, redshift)
               + depth.optical_depth("dominguez2011", energy, redshift);
```

The same applies to `proton_beta_*` and to the production rates. The photopion
loss table is the exception: it already carries a `total` field, because its EBL
component is fixed at generation time.

## Why not read the numbers yourself

The interpolation is part of the physics, not a detail of the reader. Values are
interpolated in `log` when all enclosing corners are positive and linearly at
zero-rate boundaries, on a logarithmic energy axis and a linear redshift axis.
Reading the same numbers and interpolating linearly instead disagrees by:

| Table | median | worst |
| --- | --- | --- |
| photopion continuous loss | 0.15% | 154% |
| proton pair production | 0.07% | 8077% |
| gamma-gamma optical depth | 0.54% | 31% |

The medians are the trap. The large errors sit in the steep threshold regions
that set the GZK feature and the gamma-ray horizon, so a consumer that rolls its
own interpolation agrees almost everywhere and is badly wrong exactly where the
answer matters. Linking the reader is what keeps the convention attached to the
data.

If a text dump is needed anyway -- for a plot, a note, or a code that can
neither link C++ nor import Python -- `plotting/export_table.py` writes any
slice as aligned text, CSV, Markdown, or LaTeX, with the schema, units, and
pinned axes in the header. Treat it as a view of a table, not as the interface:
whoever reads it has to implement the interpolation above.
