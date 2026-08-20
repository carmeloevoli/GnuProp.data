# Changelog

Notable changes to GnuProp.data, newest first. Versions are the annotated tags
in this repository. Table schemas carry their own version inside each file, so a
schema change is always named here explicitly.

## Unreleased (0.1.0 -> 0.2.0)

### Changed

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

- A Python consumer interface. `gnuprop_data` moves from `plotting/` to
  `python/` with a `pyproject.toml`, so a code like BRAVE can `pip install` it;
  numpy is the only dependency, and its tests move with it.
- `method="cubic"` on every schema reader, a local four-point Lagrange stencil
  in the schema's own interpolation coordinates. Against tables generated at ten
  times the node density it cuts the median error on the loss tables from 0.050%
  to 0.0002% and from 0.017% to 0.00001%, because the stencil is exact for a
  power law in log-log and the tables are mostly power laws. `"linear"` remains
  the default and still reproduces the C++ readers exactly. Queries whose
  stencil would reach a non-positive node fall back to linear, so neither mode
  can ring negative across a threshold.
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
