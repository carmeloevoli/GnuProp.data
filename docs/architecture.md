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
   analytic Nitu2021 radio background, tabulated EBL, SOPHIA cross section, and
   SOPHIA-measured inelasticity are separate modules. Gamma-gamma attenuation likewise separates cosmology,
   Breit-Wheeler cross section, photon field, and line-of-sight integration.
   Proton Bethe-Heitler losses separate the Chodorowski et al. loss kernel from
   the target-photon integrator so either part can be replaced independently.
   Inclusive photopion secondary production likewise separates the
   Kelner-Aharonian fit from its photon-field convolution; the seven primitive
   particle channels are available even though the v1 table stores gamma and
   flavour-summed neutrinos. Differential gamma-gamma pair production
   similarly separates the Aharonian-Atoyan-Nagapetyan spectrum from the
   photon-field convolution. Photon fields may expose interpolation knots so a
   stiff integrator can split its quadrature domain at model boundaries.
   Inverse-Compton pair absorption separates the replaceable total cross
   section (`KleinNishinaCrossSection`) from its isotropic photon-field
   convolution.
   Its source term independently separates the replaceable differential model
   (`InverseComptonSecondaryModel`) from the photon-field convolution. The
   default `Jones1968InverseComptonKernel` feeds both the gamma and outgoing
   charge-preserving lepton tables, preventing inconsistent collision terms.
4. **Table generation and storage** perform integrations on explicit grids and
   serialize validated `data::Table` objects. The first generator produces
   proton and neutron photopion continuous-loss rates on an energy-redshift
   grid. The gamma-ray generator produces both local absorption rates versus
   local energy/redshift and optical depths versus observed energy/source
   redshift, with CMB, alternative EBL, and Nitu2021 radio contributions kept
   separate.
   The proton pair-production generator similarly emits local fractional loss
   rates for CMB, Saldana-Lopez, and Domínguez components without combining
   the alternative EBL models.
   The secondary-production generator preserves the downstream `(z,x,E_p)`
   layout while storing physical `s^-1` rates without a removable redshift
   factor. The gamma-gamma pair generator stores the inclusive
   electron-plus-positron kernel on `(z,u,E_gamma)`, with
   `u=min(x,1-x)`, and keeps CMB, both alternative EBL models, and Nitu2021
   radio separate.
   The pair-absorption generator emits the local inverse-Compton destruction
   rate on `(E_e,z)`. The matching secondary generator emits gamma and
   scattered-lepton source rates on `(z,o,E_e)`, where `o=y/(1-y)` and `y` is
   the transferred energy fraction. Their number and energy closure is tested
   as one conservative collision operator.

Generator outputs are multi-field master tables and may preserve irregular
model grids. The publisher is the consumer boundary: it writes one scalar
quantity per projectile, secondary and radiation target. Published axes are
regular and encoded only by minimum, maximum, node count and coordinate step,
so the transport interpolator computes indices in constant time without an
axis-vector search.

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

The `AxisScale` describes the intended interpolation coordinate. Master-table
nodes need not be uniformly spaced; published scalar-table nodes must be
regular in that coordinate.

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
