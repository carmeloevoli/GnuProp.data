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

## Nitu2021 universal radio background

The radio component implements the `URB_Nitu21` analytic parameterization in
CRPropa3-data, pinned at commit
`34b10e27375c0e9894d7c984ac15fb96e12975ef`. For
`x=log10(nu/MHz)`, the model evaluates a tenth-order polynomial for
`log10[I_nu/(W m^-2 Hz^-1 sr^-1)]`, then converts the intensity through

```text
dn/dE = 4 pi I_nu / (h c E).
```

The stated model range is 1 kHz--1 THz; the density is exactly zero outside
it. Coefficients, units, the pinned implementation link, and the publication
reference are preserved in `data/original/radio_nitu_2021/README.md`.

Following the requested no-evolution convention, the comoving spectral number
density is constant at fixed local photon energy. The physical density returned
by `PhotonField` is therefore

```text
n_physical(E,z) = (1+z)^3 n_comoving(E,0).
```

No source-population evolution is applied. This convention is recorded in
every gamma master and published radio table.

## Breit-Wheeler cross section

For `s >= 4 m_e^2`, with
`beta = sqrt(1 - 4 m_e^2/s)`, the implementation evaluates

```text
sigma(s) = (3 sigma_T / 16) (1-beta^2)
           [(3-beta^4) log((1+beta)/(1-beta))
            - 2 beta (2-beta^2)].
```

It is zero at and below threshold. The logarithm is rearranged to avoid loss of
precision as `beta` approaches one. The expression is used at every `s` above
threshold, with no artificial high-energy cutoff.

## Interaction rate and line of sight

For an isotropic photon field, the inverse proper mean free path is

```text
lambda^-1(E,z) = 1/2 integral_-1^1 dmu (1-mu)
                 integral_0^infinity d epsilon n(epsilon,z)
                 sigma[2 E epsilon (1-mu)].
```

The local destruction rate required by a differential gamma-ray transport
equation is

```text
Gamma_gamma(E_local,z) = c lambda^-1(E_local,z)  [s^-1].
```

It depends on the local gamma energy and photon field, but contains neither a
cosmological `dt/dz` nor a line-of-sight integration. It is therefore tabulated
separately from optical depth.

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

`gamma-gamma-optical-depth-v2` has axes:

- `observed_gamma_energy [eV]`, logarithmic interpolation coordinate;
- `source_redshift [1]`, linear interpolation coordinate.

The last axis varies fastest. The dimensionless fields are:

```text
tau_cmb  tau_saldana2021  tau_dominguez2011  tau_nitu2021
```

Saldana-Lopez and Domínguez are alternative EBL models. A propagation code
forms `tau_cmb +` exactly one EBL component `+ tau_nitu2021`; it must not add
both EBL fields. The validated
`GammaGammaOpticalDepthTable` reader implements log-energy/linear-redshift
interpolation, with linear optical-depth interpolation at the exact `tau=0`
boundary.

`gamma-gamma-absorption-rate-v1` is the local companion master schema. Its axes
are:

- `local_gamma_energy [eV]`, logarithmic interpolation coordinate;
- `redshift [1]`, linear interpolation coordinate.

Its four `s^-1` fields are

```text
gamma_absorption_rate_cmb
gamma_absorption_rate_saldana2021
gamma_absorption_rate_dominguez2011
gamma_absorption_rate_nitu2021
```

The official publisher turns both master schemas into one-field
`scalar-transport-table-v1` files. For example,
`gamma-gamma-absorption-rate_gamma_CMB_Dominguez2011_Nitu2021.gpd` directly
supplies the local rate for the complete combined field, while
`gamma-gamma-optical-depth_gamma_CMB_Dominguez2011_Nitu2021.gpd` supplies the
integrated validation/attenuation quantity. Radio-only and CMB+radio variants
are also published.

The differential fate of an absorbed gamma ray is supplied separately by the
[gamma-gamma pair-production kernel](gamma-gamma-pair-production.md). Its
inclusive electron-plus-positron spectrum integrates to twice this local
absorption rate.

Generate the default table with:

```sh
build/gnuprop-generate-optical-depth \
  --data-dir data \
  --output gamma-gamma-optical-depth.gpd \
  --absorption-output gamma-gamma-absorption-rate.gpd
```

The default range is `10^9`--`10^23 eV` and `0 <= z_source <= 3.9`. The upper
redshift is the common domain of all four photon fields.

## Validation

Tests cover the threshold, a reference cross-section value, the high-energy
limit, two independent Nitu2021 polynomial evaluations, its frequency cutoffs
and `(1+z)^3` scaling, `Gamma=c/lambda`, local-rate schema and units, cosmological units,
zero-distance behavior, optical-depth schema validation, and component
interpolation. End-to-end EBL results are also compared with the
archived fiducial optical-depth tables using their original
`H0 = 70 km s^-1 Mpc^-1`, `Omega_m = 0.3` cosmology. Near `1 TeV` and `z=1`,
the calculation agrees with both author tables to better than one percent.

For the Nitu2021 component, repeating a 61-energy-node calculation over
`10^17`--`10^23 eV` with the log-target-energy integration step reduced from
`0.5` to `0.1` changes both local rates and optical depths by at most
`1.2e-6` relative. The production setting is therefore well inside the table's
interpolation accuracy.
