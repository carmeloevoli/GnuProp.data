# Inverse-Compton pair absorption

`gnuprop-generate-pair-absorption` tabulates the local scattering destruction
rate of an electron or positron in an isotropic photon background. This is the
quantity called `PairAbsorptionCached` in GnuProp:

\[
\Gamma_{\rm IC}(E,z)=c\int d\epsilon\,n(\epsilon,z)
\frac{1}{2}\int_{-1}^{1}d\mu\,(1-\beta\mu)\,
\sigma_{\rm KN}\!\left[\epsilon'\right],
\]

where

\[
\epsilon'=\frac{E}{m_e}\,\epsilon(1-\beta\mu),\qquad
\beta=\sqrt{1-\frac{m_e^2}{E^2}}.
\]

Here `E` is the local total lepton energy, `epsilon` is the local proper target
photon energy, and `n(epsilon,z)` is the physical spectral number density in
`cm^-3 eV^-1`. The factor `1-beta*mu` is the relative photon-lepton flux. No
cosmological `dt/dz` and no additional `(1+z)^3` factor belongs in the rate;
the photon-field interface already returns physical density at `z`.

## Cross section

`InverseComptonCrossSection` is a replaceable interface.
`KleinNishinaCrossSection` implements the exact total unpolarized
Klein-Nishina cross section in terms of the incident photon energy in the
lepton rest frame. It is algebraically equivalent to
`Interactions::InverseCompton::sigma_com` in GnuProp. Near the Thomson limit
the direct expression subtracts large terms, so the implementation switches
to

\[
\frac{\sigma_{\rm KN}}{\sigma_T}
=1-2x+\frac{26}{5}x^2-\frac{133}{10}x^3+O(x^4),
\qquad x=\frac{\epsilon'}{m_e}.
\]

Consequently the exact `x -> 0` value is `sigma_T`, rather than a numerical
zero at the endpoint.

## Numerical integration

The target-photon integral uses composite eight-point Gauss-Legendre
quadrature in `ln(epsilon)`. A tabulated EBL exposes every interpolation knot,
and no quadrature panel crosses one of those piecewise-power-law boundaries.

For the angular average, `w=1-beta*mu` is integrated linearly while the
rest-frame photon energy is below `m_e`, and in `ln(w)` through the
Klein-Nishina tail. Computing `1-beta` as
`gamma^-2/(1+beta)` retains the forward branch even when `beta` rounds to one.

The analytic CMB has support down to zero, while a logarithmic integral needs
a positive endpoint. The default lower endpoint is `10^-12` of its finite
upper numerical support. Since that upper support is `100 kT`, the omitted
Planck number-density fraction is approximately `2.1e-21` in the Thomson
limit.

Tests compare the default result with target-energy and angular steps refined
by factors of five to eight. CMB and Dominguez2011 rates agree within
`2e-8` from `10^9` through `10^23 eV`; the rest-energy CMB rate independently
reproduces `c sigma_T n_CMB` within `5e-9`.

## Table contract

The master schema is `inverse-compton-absorption-rate-v1`:

- axes: `(local_lepton_energy, redshift)`;
- fields: `lepton_absorption_rate_{cmb,saldana2021,dominguez2011,nitu2021}`;
- unit: `s^-1`;
- value: a local proper-time rate per lepton.

The same coefficient applies to an electron, a positron, or a transport state
holding their sum. It is not an inclusive production rate: do not multiply it
by two.

Published scalar files use projectile identity `electron_positron`, for
example
`inverse-compton-absorption-rate_electron-positron_CMB_Dominguez2011_Nitu2021.gpd`.

## Transport meaning

This table supplies the removal term

\[
-\Gamma_{\rm IC}(E,z)N_{e^\pm}(E,z)
\]

of a Boltzmann collision operator. In the Thomson regime many scatterings move
the lepton only slightly in energy. Therefore the absorption table must be
paired with the differential inverse-Compton electron-redistribution and
gamma-production kernels before it is used for a number- and energy-conserving
electromagnetic cascade. Those kernels are provided by
`gnuprop-generate-inverse-compton-secondaries` and documented in
[inverse-Compton secondary production](inverse-compton-secondary-production.md).
The absorption rate is not, by itself, a continuous energy-loss term.
