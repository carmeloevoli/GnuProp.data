# Proton pair-production continuous losses

GnuProp.data computes the continuous energy loss of an ultra-relativistic
proton through

```text
p + gamma_background -> p + electron + positron.
```

The calculation follows equation 3.11 and the fitted isotropic loss function
in equations 3.14--3.19 of Chodorowski, Zdziarski & Sikora, ApJ 400 (1992)
181--185, [doi:10.1086/171984](https://doi.org/10.1086/171984).

## Rate and conventions

For proton Lorentz factor `Gamma`, local target-photon energy `epsilon`, and

```text
kappa = 2 Gamma epsilon / (m_e c^2),
```

the proton fractional loss rate is evaluated as

```text
beta_p(Gamma,z) = alpha r_e^2 c (m_e/m_p) (m_e c^2/Gamma)
                  integral_2^infinity d kappa
                  phi(kappa) / kappa^2
                  n[kappa m_e c^2/(2 Gamma),z].
```

Equivalently, the implementation integrates
`[phi(kappa)/kappa] n(epsilon,z)` over `d ln(epsilon)`. `PhotonField` supplies
the physical spectral density `n = dn/d epsilon` in `cm^-3 eV^-1` at the local
proper photon energy. The result is
`beta_p = -(1/E_p) dE_p/dt` in `s^-1` of local proper time. Cosmology does not
enter this local rate.

The public calculation is intentionally proton-specific. The usual nuclear
`Z^2/A` approximation is not silently applied; a future nuclear model can make
its validity and mass convention explicit.

## Replaceable loss kernel

`PairProductionLossKernel` separates the physical loss function from the
target-photon integration. The supplied
`Chodorowski1992PairProductionKernel` implements the two published fits:

- threshold `kappa = 2`, below which `phi = 0`;
- the near-threshold rational fit for `2 <= kappa < 25`;
- the modified high-energy asymptotic fit for `kappa >= 25`.

The paper quotes maximum fractional errors of approximately `1.3e-3` and
`1.5e-2` for the low- and high-energy fits, respectively. Since the two fitted
expressions have a small mismatch at `kappa = 25`, the quadrature is split
exactly there. Composite 8-point Gauss-Legendre quadrature is used in log
target-photon energy. Its maximum interval width is configurable for
convergence studies.

For the analytic CMB, the numerical interaction support ends at `100 kT`; the
omitted Planck occupation is below `exp(-100)`. Tabulated EBL integrations use
their exact energy support. Unlike the legacy implementation, there is no
arbitrary `beta < 1e-30 s^-1` cutoff and no per-process runtime cache.

## Table schema

`proton-pair-production-continuous-loss-v1` has axes:

- `proton_energy [eV]`, the local total proton energy and a logarithmic
  interpolation coordinate;
- `redshift [1]`, a linear interpolation coordinate.

The last axis varies fastest. All fields have unit `s^-1`:

```text
proton_beta_cmb
proton_beta_saldana2021
proton_beta_dominguez2011
```

The EBL models are alternatives. A consumer forms either
`proton_beta_cmb + proton_beta_saldana2021` or
`proton_beta_cmb + proton_beta_dominguez2011`; it must not add both EBL fields.
`ProtonPairProductionLossTable` validates the schema and provides
log-energy/linear-redshift interpolation. It interpolates `log(beta)` when all
four cell corners are positive and falls back to linear beta interpolation at
zero-rate boundaries.

Generate the default table with:

```sh
build/gnuprop-generate-pair-production \
  --data-dir data \
  --output proton-pair-production-loss.gpd
```

The default grid covers `10^15`--`10^23 eV` and `0 <= z <= 3.9`, the common
redshift range of both fiducial EBL models.

## Validation

Tests cover reference values in both branches of `phi`, threshold behavior,
invalid inputs, integration convergence, table layout, and consumer
interpolation. For a blackbody, the implementation satisfies the exact scaling

```text
beta_p(Gamma,z) = (1+z)^3 beta_p[Gamma(1+z),0].
```

At `10^19 eV` and `z=0`, the computed CMB rate is
`7.1413179424e-18 s^-1`; it agrees to about two percent with the independently
tabulated CMB pair-loss rate retained in the neighboring historical data set.
