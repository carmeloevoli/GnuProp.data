# Gamma-gamma optical depth

GnuProp.data computes attenuation by
`gamma + gamma_background -> electron + positron` without a SimProp runtime
dependency. The cross section, cosmology, photon field, line-of-sight
integrator, and output schema are independent modules.

## Energy and density conventions

The table axis `observed_gamma_energy [eV]` is the gamma-ray energy measured at
`z=0`. At an intermediate line-of-sight redshift, the interaction uses

```text
E_gamma_local(z) = E_gamma_observed (1+z).
```

The target `PhotonField` receives local proper photon energy and returns the
physical spectral number density at that redshift in `cm^-3 eV^-1`. The EBL
converter has already applied the comoving-to-physical `(1+z)^3` density
factor. Neither the target energy nor its density is redshifted a second time.

These conventions follow the rest-frame threshold and optical-depth expression
in equations 12--16 of Domínguez et al. (2011), supplied in `library/`.

## Breit-Wheeler cross section

For `s >= 4 m_e^2`, with
`beta = sqrt(1 - 4 m_e^2/s)`, the implementation evaluates

```text
sigma(s) = (3 sigma_T / 16) (1-beta^2)
           [(3-beta^4) log((1+beta)/(1-beta))
            - 2 beta (2-beta^2)].
```

It is zero at and below threshold. The logarithm is rearranged to avoid loss of
precision as `beta` approaches one. Unlike the legacy example, there is no
artificial high-energy cutoff at `s/(4 m_e^2) = 10^5`.

## Interaction rate and line of sight

For an isotropic photon field, the inverse proper mean free path is

```text
lambda^-1(E,z) = 1/2 integral_-1^1 dmu (1-mu)
                 integral_0^infinity d epsilon n(epsilon,z)
                 sigma[2 E epsilon (1-mu)].
```

The optical depth from a source at `z_source` is

```text
tau(E_observed,z_source) = integral_0^z_source dz
  c |dt/dz| lambda^-1[E_observed(1+z),z],

|dt/dz| = 1 / [(1+z) H(z)].
```

The default generator uses flat Lambda-CDM Planck-2018 parameters
`H0 = 67.4 km s^-1 Mpc^-1`, `Omega_m = 0.315`, and
`Omega_Lambda = 0.685`. All parameters and conventions are stored as table
metadata. Custom `H0` and `Omega_m` values are available through the CLI.

Angular and log target-energy integrals use 8-point Gauss-Legendre quadrature.
The cumulative line-of-sight integral uses composite Simpson quadrature and is
computed incrementally across the requested source-redshift grid. The analytic
CMB integral omits only the Planck tail above `100 kT`; its occupation is below
`exp(-100)`. The maximum log-energy and redshift integration steps can be
tightened from the command line for convergence studies.

## Output schema

`gamma-gamma-optical-depth-v1` has axes:

- `observed_gamma_energy [eV]`, logarithmic interpolation coordinate;
- `source_redshift [1]`, linear interpolation coordinate.

The last axis varies fastest. The dimensionless fields are:

```text
tau_cmb  tau_saldana2021  tau_dominguez2011
```

Saldana-Lopez and Domínguez are alternative EBL models. A propagation code
forms either `tau_cmb + tau_saldana2021` or
`tau_cmb + tau_dominguez2011`; it must not add both EBL fields. The validated
`GammaGammaOpticalDepthTable` reader implements log-energy/linear-redshift
interpolation, with linear optical-depth interpolation at the exact `tau=0`
boundary.

Generate the default table with:

```sh
build/gnuprop-generate-optical-depth \
  --data-dir data \
  --output gamma-gamma-optical-depth.gpd
```

The default range is `10^9`--`10^23 eV` and `0 <= z_source <= 3.9`. The upper
redshift is the common domain of all three photon fields.

## Validation

Tests cover the threshold, a reference cross-section value, the high-energy
limit, cosmological units, zero-distance behavior, schema validation, and
component interpolation. End-to-end EBL results are also compared with the
archived fiducial optical-depth tables using their original
`H0 = 70 km s^-1 Mpc^-1`, `Omega_m = 0.3` cosmology. Near `1 TeV` and `z=1`,
the calculation agrees with both author tables to better than one percent.
