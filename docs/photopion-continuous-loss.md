# Photopion continuous losses

For an ultra-relativistic nucleon with Lorentz factor `Gamma` in an isotropic
photon field, GnuProp.data evaluates the fractional energy-loss rate

```text
beta(Gamma,z) = c / (2 Gamma^2)
                integral d eps' eps' sigma(eps') kappa(eps')
                integral_{eps'/(2 Gamma)}^infinity d eps n(eps,z)/eps^2.
```

Here `eps'` is the photon energy in the nucleon rest frame, `sigma` is the
inclusive photopion cross section, and `kappa` is the mean inelasticity. The
result is `beta = -(1/E) dE/dt` in `s^-1` of local proper time. Cosmology does
not enter this local rate; a propagation code uses its chosen `dt/dz` when
evolving in redshift.

## Models in version 1

- The CMB is an untruncated Planck spectrum with `T0 = 2.72548 K`, following
  [Fixsen (2009)](https://doi.org/10.1088/0004-637X/707/2/916), and
  `T(z) = T0 (1+z)`.
- The fiducial EBL is the 18-redshift, 50-energy table derived from
  [Domínguez et al. (2011)](https://doi.org/10.1111/j.1365-2966.2010.17631.x).
  It is generated from the archived author table by the model-specific
  converter. Its stored values are already physical densities. They are
  converted from `m^-3` to `cm^-3`, but are not multiplied by `(1+z)^3` again.
  The energy coordinate is the local proper photon energy at that redshift.
  A model-specific converter for the original Saldana-Lopez et al. (2021)
  tables is also available; see [EBL conversion](ebl-conversion.md). The
  photopion generator can use its canonical output once that EBL is selected
  as the runtime input.
- Proton and neutron inclusive cross sections come from SOPHIA; see
  [Mücke et al.](https://arxiv.org/abs/astro-ph/9903478). Both nucleons share
  `data/xsecs_photopion_sophia.txt`, tabulated against the rest-frame photon
  energy `eps'`, which is common to both. Cross sections are linearly
  interpolated in `eps'`, with zero outside the tabulated domain. The table is
  regenerated from SOPHIA's own cross-section routine through
  [chromo](https://github.com/impy-project/chromo) by
  `plotting/gamma-nucleon/generate_cross_sections.py`, so its provenance does
  not depend on a conversion script.
- Mean inelasticity uses `SophiaTabulatedPhotoPionInelasticity`, which reads
  `data/inelasticity_photopion_sophia.txt`. The table is measured directly from
  SOPHIA events rather than fitted; `kappa` is the fraction of the nucleon's
  energy lost in one interaction, in the frame where the nucleon is
  ultra-relativistic:

  ```text
  kappa = 1 - (E - p_z)_leading / (E - p_z)_nucleon
  ```

  The leading particle is the final-state baryon with baryon number `+1` and the
  largest `E - p_z`. Hyperons are decayed first: their lab decay length at these
  Lorentz factors is around `1e-9 Mpc`, so the particle that carries on is the
  daughter nucleon, not the hyperon. Interpolation is linear in `eps'`, clamped
  to the end values outside the tabulated domain, which spans the cross
  section's own domain so a clamped value only ever multiplies a vanishing cross
  section. SOPHIA is run on protons because chromo cannot generate
  photon-neutron events, and the same curve is used for both nucleons.

  The table replaces a four-parameter fit, `SophiaFitPhotoPionInelasticity`,
  which was about 8% low at its plateau and 22% low near the Delta resonance
  where a saturating power law has no freedom left.

The outer integral is transformed to `ln(eps')` and evaluated with composite
Simpson quadrature on every native cross-section interval. Cross section and
inelasticity factors are cached, making repeated energy/redshift evaluations
both deterministic and substantially cheaper than a new adaptive integration
for every table cell.

Cross section and inelasticity are independent constructor dependencies:

```cpp
SophiaPhotoPionCrossSection cross_section(cross_section_path);
SophiaTabulatedPhotoPionInelasticity inelasticity(inelasticity_path);
PhotoPionContinuousLosses losses(cross_section, inelasticity);
```

An alternative inelasticity only needs to implement `PhotoPionInelasticity`;
the SOPHIA cross section, integration algorithm, and table schema do not need
to change. Both tables are regenerated from SOPHIA through
[chromo](https://github.com/impy-project/chromo) by
`plotting/gamma-nucleon/generate_cross_sections.py` and
`plotting/gamma-nucleon/generate_inelasticity.py`.

## Table schema

`photopion-continuous-loss-v1` has axes:

- `nucleon_energy [eV]`, logarithmic interpolation coordinate;
- `redshift [1]`, linear interpolation coordinate.

The last axis varies fastest. It contains component and total rates:

```text
proton_beta_cmb       proton_beta_ebl       proton_beta_total
neutron_beta_cmb      neutron_beta_ebl      neutron_beta_total
```

All fields have unit `s^-1`. Keeping component rates makes model comparisons
possible; the total avoids downstream disagreement about how components are
combined.

`PhotoPionLossTable` validates this schema and supplies the consumer-side
interpolator. It is logarithmic in nucleon energy and linear in redshift. Field
values are interpolated logarithmically when all four enclosing rates are
positive, falling back to linear interpolation at zero-rate boundaries.

## Differences from the legacy implementation

- no artificial CMB energy cutoff;
- no duplicate EBL physical-density factor;
- proton and neutron use their respective rest masses;
- the last cross-section node is retained;
- unsupported EBL redshifts are errors rather than zero-density results;
- model loading validates rectangular grids, monotonic axes, units, and values;
- the generator has no GSL or SimProp runtime dependency.
