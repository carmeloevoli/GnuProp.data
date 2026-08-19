# Architecture

GnuProp.data separates four responsibilities that should evolve independently:

1. **Original sources** preserve author-provided data byte-for-byte together
   with publication links, download endpoints, and checksums.
2. **Model-specific converters** validate each source convention and produce a
   common physical-density representation. Domínguez et al. and
   Saldana-Lopez et al. deliberately have separate converters; Gilmore and
   other models should follow the same pattern.
3. **Physics inputs** implement small interfaces such as `PhotonField`,
   `PhotoPionCrossSection`, and `PhotoPionInelasticity`. The analytic CMB,
   tabulated EBL, SOPHIA cross section, and SOPHIA-measured inelasticity are separate
   modules. Gamma-gamma attenuation likewise separates cosmology,
   Breit-Wheeler cross section, photon field, and line-of-sight integration.
   Proton Bethe-Heitler losses separate the Chodorowski et al. loss kernel from
   the target-photon integrator so either part can be replaced independently.
   Inclusive photopion secondary production likewise separates the
   Kelner-Aharonian fit from its photon-field convolution; the seven primitive
   particle channels are available even though the v1 table stores gamma and
   flavour-summed neutrinos.
4. **Table generation and storage** perform integrations on explicit grids and
   serialize validated `data::Table` objects. The first generator produces
   proton and neutron photopion continuous-loss rates on an energy-redshift
   grid. The gamma-ray generator produces optical depths versus observed
   energy and source redshift with CMB and alternative EBL contributions kept
   separate. Storage does not know which process produced a table.
   The proton pair-production generator similarly emits local fractional loss
   rates for CMB, Saldana-Lopez, and Domínguez components without combining
   the alternative EBL models.
   The secondary-production generator preserves the downstream `(z,x,E_p)`
   layout while storing physical `s^-1` rates without a removable redshift
   factor.

SimProp, GnuProp, BRAVE, and other consumers therefore depend on the table
schema and file version, not on converter or generator implementation details.

In short:

```text
author data -> model converter -> PhotonField -> physics generator -> table
```

## Interface conventions

Public physics interfaces use doubles with units fixed in their documentation.
Table axes and fields always carry their unit as data; dimensionless quantities
use `1`. Names are unique inside a table. Values must be finite and axes must be
strictly increasing.

The `AxisScale` describes the intended interpolation coordinate. It does not
assert that nodes are uniformly spaced.

## Adding a model

A new radiation model with a non-canonical author table first gets its own
converter; see [EBL conversion](ebl-conversion.md). Its runtime representation
implements `physics::PhotonField`. A photopion data set
implements `physics::PhotoPionCrossSection`; its mean inelasticity remains an
independent `physics::PhotoPionInelasticity`. Concrete implementations should:

- validate source data while loading it;
- state whether interpolation is linear, logarithmic, or model-specific;
- define behavior outside the tabulated domain;
- attach source, version, and generation settings as table metadata;
- include reference-value and limiting-behavior tests.

No global registry is required: generators receive model objects explicitly,
which keeps composition testable and avoids hidden runtime state.
