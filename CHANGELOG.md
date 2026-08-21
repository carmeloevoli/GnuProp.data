# Changelog

Notable changes to GnuProp.data, newest first. Versions are the annotated tags
in this repository. Table schemas carry their own version inside each file, so a
schema change is always named here explicitly.

## Unreleased (0.1.0 -> 0.2.0)

### Added

- An official 79-file table set, built by the `production-tables` target into
  `output/`. Every artifact contains one scalar quantity and its name states
  projectile, produced secondary when present, and radiation target, for
  example `photopion-secondary-production_proton_to_gamma_CMB_Dominguez2011`.
  CMB+EBL sums are exact cell-by-cell sums; the two EBL models remain
  alternatives. Each table has a generated `.txt` sidecar and
  `output/README.md` indexes the directory. Documented in
  `docs/official-tables.md`.
- Differential gamma-gamma production of electrons and positrons using the
  angle-averaged Aharonian-Atoyan-Nagapetyan cross section derived from
  GnuProp's `PhotoPair::dsigma_dE`. The implementation rewrites the formula in
  threshold-stable invariants, keeps the exact fraction-dependent target
  threshold, and stores the inclusive `electron+positron` source rate with its
  factor-two multiplicity explicit. The symmetric coordinate
  `u=min(E_lepton/E_gamma,1-E_lepton/E_gamma)` resolves both endpoint tails in
  one 384-node axis. CMB, both EBL models, and Nitu2021 radio components yield
  nine new official scalar tables.
- Local inverse-Compton scattering absorption rates for electrons and
  positrons using a replaceable Klein-Nishina total cross section. The
  isotropic angular integral retains the exact relative-flux factor and lepton
  velocity, uses a logarithmic forward-scattering coordinate through the
  Klein-Nishina tail, and splits the target integral at EBL interpolation
  knots. The rate is explicitly per lepton, with no factor two and no
  cosmological density correction. Four master components produce nine new
  official target variants.
- Differential inverse-Compton photon and scattered-electron/positron source
  kernels based on the Jones (1968) isotropic Klein-Nishina spectrum. A regular
  logarithmic odds coordinate, `o=y/(1-y)`, resolves both small energy transfers
  and almost complete transfers. Exact target-photon energy is retained in the
  lepton redistribution mapping. Number, energy, integration-convergence,
  redshift-scaling, publisher, and standalone-consumer tests cover the two new
  secondary identities and their 18 official target variants.
- Photon fields can expose energy interpolation knots to interaction
  integrators. The gamma-gamma pair source splits its composite eight-point
  Gauss-Legendre integral at every EBL knot before enforcing the maximum
  `d ln(epsilon)`, preventing the small convergence oscillations caused by a
  panel crossing a piecewise-interpolation boundary.
- The analytic Nitu et al. 2021 universal radio-background model from the
  pinned CRPropa3-data `URB_Nitu21` polynomial, over 1 kHz--1 THz. Its comoving
  spectral density at fixed local photon energy is held constant, so the
  physical density exposed to interaction integrals scales as `(1+z)^3`.
  Gamma-gamma masters contain the separate `nitu2021` component; official
  scalar files include radio-only, CMB+radio, and complete
  `CMB_<EblModel>_Nitu2021` target variants.
- `scalar-transport-table-v1` and its installed C++ reader. Published files use
  binary format 1.1's compact regular-axis header: physical minimum, physical
  maximum, node count, and `dx` or `d(ln x)`. Only the scalar `value` payload is
  stored. The allocation-free 1-D/2-D/3-D query path computes brackets in O(1),
  performs no string dispatch or axis-vector search, and validates quantity,
  projectile, secondary, target, axes, units and non-negative values at load.
- Local gamma-gamma absorption-rate masters and scalar publications,
  `Gamma_gamma(E_local,z)=c/lambda` in `s^-1`, alongside the existing
  line-of-sight optical-depth tables. The local rate has no cosmological
  `dt/dz` factor and directly supplies a differential gamma transport equation.
- `gnuprop-publish-tables`, the command that performs the scalar split, over
  `gnuprop::data::publish_tables` in the library. A table that two masters both
  produce -- the CMB component, which does not depend on the EBL model -- must
  agree between them, or the run aborts before writing anything: masters
  generated on different grids would otherwise leave the set silently
  inconsistent. Published tables also drop the provenance of the photon fields
  they do not hold, so a CMB-only file cannot be misread as carrying an EBL.
- `--ebl`, `--redshift-max` and `--redshift-nodes` on
  `gnuprop-generate-photopion`. The photopion schema carries one EBL component,
  so the model is now a choice rather than a constant compiled into the app, and
  the file records it in new `ebl_model` metadata. The defaults are unchanged:
  Dominguez 2011 on that model's native redshift nodes.

### Changed

- `gamma-gamma-optical-depth-v2` replaces the v1 master schema because adding
  the required `tau_nitu2021` component changes its field contract. Published
  scalar tables retain `scalar-transport-table-v1`; their explicit target
  identity distinguishes EBL-only, radio-only, and summed variants.
- Documentation states what the project does instead of how it differs from the
  implementation that preceded it. The "Differences from the legacy
  implementation" section is gone from the photopion document; the two facts it
  alone recorded moved into the sections they belong to -- each nucleon enters
  the photopion rate with its own rest mass, and an EBL redshift outside a
  model's support is an error rather than a silent zero density. The same
  rewording covers the Breit-Wheeler high-energy cutoff, the pair-production
  rate floor and cache, and the EBL parser's fixed-line-count trap, which is
  kept as a description of the trap itself (`597fbf2`).
- The gamma-gamma test cosmology is now `author_cosmology`. It is the cosmology
  the author optical-depth tables were computed with, not a leftover
  (`597fbf2`).

### Added

- `method="cubic"` on every `gnuprop_data` schema reader, a local four-point
  Lagrange stencil
  in the schema's own interpolation coordinates. Against tables generated at ten
  times the node density it cuts the median error on the loss tables from 0.050%
  to 0.0002% and from 0.017% to 0.00001%, because the stencil is exact for a
  power law in log-log and the tables are mostly power laws. `"linear"` remains
  the default and still reproduces the C++ readers exactly. Queries whose
  stencil would reach a non-positive node fall back to linear, so neither mode
  can ring negative across a threshold. `gnuprop_data` stays analysis tooling
  for this repository; the supported consumer interface is the C++ readers.
- `docs/consuming-tables.md`, the entry point for an external C++17 code:
  `find_package(GnuPropData)`, one reader per schema, and the two conventions
  worth stating out loud -- interpolation throws outside the tabulated domain
  rather than clamping, and the two EBL models are alternatives that must not be
  summed.
- Domain accessors on all four schema readers, so a consumer can test against
  `nucleon_energy_range_eV()` and friends instead of catching an exception at
  the edge of a table.
- `gnuprop_verify_consumer_package`, a test that installs the project into a
  scratch prefix, runs every generator against the installed data directory, and
  then configures, builds, and runs a standalone project against it. Nothing in
  a build-tree test can see an input that was built but never installed, which
  is how `kernels_photopion_kelner2008.txt` came to be missing from
  `install(FILES)` before v0.1.0.

### Removed

- `TODO.md`. All four of its items were done, and this file now carries the
  record instead.

## v0.1.0 -- 2026-08-19

First release: enough processes to propagate protons and to carry the gamma
rays and neutrinos they make.

**Physics.** Photopion continuous losses for protons and neutrons, proton
Bethe-Heitler pair production following Chodorowski et al., gamma-gamma
absorption as a line-of-sight optical depth, and photopion production of gamma
rays and flavour-summed neutrinos following Kelner & Aharonian with the 2010
erratum. Gamma rays are absorbed but not cascaded and nuclei are not covered;
the README states the limits in full.

**No runtime input is a fit.** The SOPHIA cross sections and the mean
inelasticity are tabulated from SOPHIA itself through chromo, and the
Kelner-Aharonian production kernel through `gnuprop-convert-kelner2008`.
Replacing the four-parameter inelasticity fit, which was 8.8% out in rms and
22% out near the Delta resonance, moved the CMB and EBL photopion loss rates by
+6.7% and +17.5%. The tabulated production kernel reproduces the analytic rates
to a rate-weighted 0.005--0.017%.

**Formats.** A versioned, CRC32-checksummed binary table format and four
schemas: `photopion-continuous-loss-v1`,
`proton-pair-production-continuous-loss-v1`, `gamma-gamma-optical-depth-v1`, and
`photopion-secondary-production-rate-v1`. Canonical text inputs live in `data/`
with their checksums in `data/README.md`; author data is preserved byte for byte
under `data/original/`.

**Tooling.** Four generators, three model-specific converters, a table
inspector, and 15 tests with no third-party dependencies. `plotting/` is a
Python companion that parses the binary format, reproduces the consumer-side
interpolation exactly, exports slices as text, and regenerates both SOPHIA
tables from chromo.

**Conventions.** Loss rates are local proper-time rates, leaving adiabatic
losses and any `dt/dz` to the propagation code. The two EBL models are
alternatives throughout and are never summed; every table keeps the CMB
component separate.
