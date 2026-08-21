# Photopion gamma and neutrino production

GnuProp.data implements the inclusive secondary spectra of
[Kelner & Aharonian (2008)](https://doi.org/10.1103/PhysRevD.78.034013),
including the corrections in their
[2010 erratum](https://doi.org/10.1103/PhysRevD.82.099901). The fit is a
replaceable `PhotoPionSecondaryProductionModel`; photon-field convolution and
table storage do not depend on the concrete model.

## Production kernel and rate

The model returns the angle-averaged inclusive kernel

```text
Phi_i(eta,x) [cm^3 s^-1],
eta = 4 epsilon E_p / m_p^2,
x = E_secondary / E_p.
```

Both energies in `x` are local energies at the interaction redshift. For an
isotropic target field, the tabulated transport kernel is

```text
R_i(E_p,x,z) = integral d epsilon n(epsilon,z) Phi_i(eta,x).
```

It has unit `s^-1` and appears under `dE_p/E_p` in the secondary source term.
This is an inclusive differential production kernel, not a total interaction
rate or a cross section by itself.

The generator does not read the author parameter files. They are converted once
by `gnuprop-convert-kelner2008` into `data/kernels_photopion_kelner2008.txt`,
which holds `Phi` itself for two channels -- gamma rays and the flavour sum --
and `TabulatedPhotoPionSecondaryModel` reads that. The four neutrino channels
have different fit parameters *and* different kinematic limits, so they can only
be combined after evaluation; a summed parameter row does not exist.

Two conventions the tabulated form has to preserve:

- `Phi` is zero outside the tabulated `eta` range;
- below the tabulated `x` range `Phi` is constant, the plateau at `x < x'_-`,
  so the reader clamps to the first column instead of returning zero.

The `eta` grid carries every breakpoint the fit has, so each kink lands on a
node, and the reader reports those nodes as its integration breakpoints. Against
the analytic model the tabulated kernel reproduces the production rates to a
rate-weighted 0.005--0.017%, and to better than 1.1% anywhere the rate is within
two decades of its peak.

`KelnerAharonian2008PhotoPionModel`, which the converter still uses, loads the
seven primitive parameter sets:
gamma, electron, positron, electron neutrino, electron antineutrino, muon
neutrino, and muon antineutrino. The v1 table writes gamma and the sum
`nu_e+anti_nu_e+nu_mu+anti_nu_mu`, matching the two production channels used by
`PhotoPionCached`. The primitive channels remain available through the public
model interface for future table schemas.

The supplied parameter filenames contain the historical label `KA2018`, but
they encode the 2008 paper. They are retained unchanged for provenance. The
model uses `m_pi=134.9768 MeV`, matching the GnuProp/SimProp photopion
kinematics used to produce the former cache.

## Erratum and interpolation

The two published corrections are explicit:

- the electron normalization at `rho=10` is `4.78e-16 cm^3 s^-1`;
- electrons and electron antineutrinos use `x'_-=x_min/2`, while
  `x'_+=x_max`.

For `rho=eta/eta_0`, `s` and `delta` are linearly interpolated in `ln(rho)` and
`B` is logarithmically interpolated. Both endpoints are retained. Each
primitive channel is zero outside its own tabulated `rho` interval; the code
does not extrapolate a fit beyond the paper's parameter support.

The photon-field convolution uses composite eight-point Gauss-Legendre
quadrature in `ln(eta)`. Intervals are split at every native parameter node and
at analytic branch changes (`rho=2.14`, `4`, and `10`). `Phi(eta,x)` is
precomputed for the complete `x` grid, avoiding repeated fit interpolation for
every energy, redshift, and photon field.

## Table schema

`photopion-secondary-production-rate-v1` preserves the downstream cached-axis
layout:

```text
redshift [1]                    linear
secondary_energy_fraction [1]  logarithmic
proton_energy [eV]              logarithmic, varies fastest
```

It contains six local physical rates:

```text
gamma_rate_cmb
gamma_rate_saldana2021
gamma_rate_dominguez2011
neutrino_rate_cmb
neutrino_rate_saldana2021
neutrino_rate_dominguez2011
```

All fields have unit `s^-1`. A total rate is CMB plus exactly one selected EBL
model. Saldana-Lopez and Dominguez are alternatives and must not be added to
one another.

Unlike the former cache generator, the stored value is the physical rate at
`z`: no `(1+z)^3` factor is divided out during generation or restored by the
reader, and no conversion through `Gyr^-1` is required. The validated consumer
interpolates linearly in redshift and logarithmically in `x` and `E_p`; it uses
logarithmic rate interpolation when all eight corners are positive and linear
rate interpolation at zero boundaries.

Generate the default master table on the regular 79-node redshift grid with:

```sh
build/gnuprop-generate-photopion-secondaries \
  --data-dir data \
  --output photopion-secondary-production.gpd
```

The default `E_p` and `x` grids use 144 nodes from `10^15` to `10^24 eV` and
384 nodes from `10^-6` to `1`. Redshift uses 79 regular nodes from 0 to 3.9,
the common support limit of the EBL models. Regular published axes can
therefore be reconstructed from their compact headers and indexed without a
search.
