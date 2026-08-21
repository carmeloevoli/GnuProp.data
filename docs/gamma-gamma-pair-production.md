# Gamma-gamma pair production

The pair-production table is the differential companion of the local
gamma-gamma absorption rate. It describes

```text
gamma + gamma_background -> electron + positron
```

as an inclusive electron-plus-positron source kernel. It does not evolve the
produced leptons. The inverse-Compton absorption and secondary-production
tables provide the matching regeneration terms when cascade evolution is
enabled.

## Differential cross section

`Aharonian1983GammaGammaPairProduction` implements the angle-averaged
differential spectrum used by `PhotoPair::dsigma_dE` in GnuProp. The model is
behind `GammaGammaPairProductionModel`, so another differential cross section
can replace it without changing the photon-field integration or table schema.

For local gamma energy `E_gamma`, local proper target-photon energy `epsilon`,
and the energy fraction of either lepton

```text
x = E_lepton / E_gamma,
y = E_gamma epsilon / m_e^2,
q = 4 y x (1-x),
delta = q - 1,
```

the single-charge spectrum is

```text
d sigma/dx = 3 sigma_T / (4 y q^2)
             [(2y-3) delta - delta^2
              + 2 (1+delta) log(1+delta)]                     (q > 1),
             0                                                (q <= 1).
```

This form is algebraically equivalent to the Aharonian, Atoyan and
Nagapetyan expression, but avoids subtracting four large terms at the moving
threshold. The implementation evaluates it in `long double` and uses
`log1p(delta)`. The exact target-photon threshold at fixed fraction is

```text
epsilon_min(E_gamma,x) = m_e^2 / [4 E_gamma x (1-x)].
```

The spectrum is exactly symmetric under `x -> 1-x`.

## Rate and multiplicity convention

For a physical spectral photon density `n(epsilon,z)` in
`cm^-3 eV^-1`, the stored kernel is

```text
R_e+e-(E_gamma,x,z)
  = 2 c integral_[epsilon_min]^infinity
        d epsilon n(epsilon,z) d sigma/dx,
```

in `s^-1`. The factor two is intentional: `d sigma/dx` describes either one
charge, while the table is the combined electron-plus-positron injection
spectrum. A transport solver uses

```text
Q_e+e-(E,z) = integral dE_gamma/E_gamma
                N_gamma(E_gamma,z) R_e+e-(E_gamma,E/E_gamma,z).
```

Consumers must not multiply the result by two again. As a normalization
identity,

```text
integral_0^1 dx R_e+e-(E_gamma,x,z)
  = 2 Gamma_gamma-gamma(E_gamma,z),
```

where `Gamma_gamma-gamma` is the local absorption rate for the same photon
field.

## Stiff target-photon integral

The integral is performed in `ln(epsilon)` with composite eight-point
Gauss-Legendre quadrature. Its lower endpoint is the exact fraction-dependent
threshold, not the looser total pair-production threshold. Tabulated photon
fields expose their interpolation knots as integration breakpoints, so no
quadrature panel crosses an EBL interpolation derivative discontinuity. Each
smooth segment is then subdivided to at most `0.25` in `ln(epsilon)` by
default, and contributions use compensated summation.

This split is important for reproducibility: simply reducing a uniform panel
width across EBL knots gives a small oscillatory error rather than monotonic
convergence.

The tests cover:

- symmetry and the exact moving threshold;
- consistency between `d sigma/dE` and `d sigma/dx`;
- normalization to an independently integrated angle-averaged Breit-Wheeler
  cross section from threshold through `E_gamma epsilon/m_e^2 = 10^8`;
- CMB, both EBL models, and Nitu2021 photon-integral convergence at low and
  high redshift when the maximum panel width changes from `0.25` to `0.05`;
- the expected analytic CMB redshift scaling;
- normalization after convolution with the full CMB spectrum;
- default-grid midpoint interpolation against fresh direct integrations for
  all four photon-field components, with a two-percent worst-case criterion.

## Table schema

The multi-component master schema is
`gamma-gamma-pair-production-rate-v1`, with axes

```text
redshift, symmetric_lepton_energy_fraction, gamma_energy
```

and separate `electron_positron_rate_{cmb,saldana2021,dominguez2011,nitu2021}`
fields. The fraction coordinate is

```text
u = min(x, 1-x),  0 < u <= 1/2.
```

Only this half-spectrum is stored because the other half is identical. The
process-specific C++ and Python master readers accept physical `x` in `(0,1)`
and apply the mapping. An official scalar file is deliberately more generic:
its second coordinate is `u`, so a GnuProp consumer using
`ScalarTransportTable` must pass `min(x,1-x)` explicitly.

The default production grid is `79 x 384 x 141`, spanning `z=0--3.9`,
`u=10^-14--0.5`, and local `E_gamma=10^9--10^23 eV`. Its nine target variants
follow the same CMB, alternative-EBL, and radio combinations as gamma-gamma
absorption.

Generate the master with:

```sh
build/gnuprop-generate-gamma-gamma-pairs \
  --data-dir data \
  --output gamma-gamma-pair-production.gpd
```

## References

- F. A. Aharonian, A. M. Atoyan and A. N. Nagapetyan,
  [Astrophysics 19 (1983) 187--194](https://doi.org/10.1007/BF01005624).
- R. Schlickeiser, S. Ibscher and M. Supsar,
  [Astrophysical Journal 758 (2012) 101](https://doi.org/10.1088/0004-637X/758/2/101),
  which gives an equivalent isotropic differential spectrum.
- R. J. Gould and G. P. Schréder,
  [Physical Review 155 (1967) 1404](https://doi.org/10.1103/PhysRev.155.1404),
  used for the independent total-cross-section normalization test.
