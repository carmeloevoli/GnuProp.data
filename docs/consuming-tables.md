# Consuming the tables from another C++ code

GnuProp.data is meant to be linked, not parsed. The binary format is documented
in [binary-format.md](binary-format.md), but a C++ propagation code should never
need it: each schema has a reader that validates the file and interpolates it
the way the schema intends.

A code in another language has to do the parsing and the interpolation itself.
The format is small and fully specified, and `plotting/gnuprop_data` is a
working reference implementation of both -- roughly 200 lines for the parser and
100 for the interpolation -- so the cheapest route is to port that rather than
work from the specification. It is analysis tooling for this repository, not a
supported interface: a consumer that copies it owns the copy.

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

If a text dump is needed anyway -- for a plot, a note, or a code that cannot
link C++ -- `plotting/export_table.py` writes any slice as aligned text, CSV,
Markdown, or LaTeX, with the schema, units, and pinned axes in the header. Treat
it as a view of a table, not as the interface: whoever reads it has to implement
the interpolation above.
