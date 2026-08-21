# Inverse-Compton secondary production

The inverse-Compton collision term needs more than the destruction rate of the
incident electron or positron. Every scattering also injects one photon and one
charge-preserving outgoing lepton. GnuProp.data computes both differential
sources from the same replaceable cross-section model so their normalization
cannot silently drift apart.

## Differential kernel

The default `Jones1968InverseComptonKernel` implements the isotropic
ultrarelativistic Klein-Nishina spectrum in the compact form commonly written

\[
 \frac{d\sigma}{dE_\gamma} =
 \frac{3\sigma_T}{4\gamma^2\epsilon}\,F(q,\Gamma),
 \qquad
 \Gamma=\frac{4\gamma\epsilon}{m_e},
 \qquad
 q=\frac{E_\gamma/E_e}{\Gamma(1-E_\gamma/E_e)},
\]

with

\[
 F=2q\ln q+(1+2q)(1-q)
 +\frac{(\Gamma q)^2(1-q)}{2(1+\Gamma q)},
 \qquad \frac{1}{4\gamma^2}\le q\le1.
\]

Here `E_e` is the local total lepton energy, `epsilon` the local proper target
photon energy, and `gamma=E_e/m_e`. Energies are in eV and the returned
differential cross section is in `cm^2 eV^-1`. The public
`InverseComptonSecondaryModel` interface allows this approximation to be
replaced without changing the convolution, tables, or consumers. The default
production grid starts at `E_e=10^9 eV`, where the ultrarelativistic
approximation is already accurate at the `10^-4` level in the tested CMB total
rate, and improves rapidly with energy.

The implementation follows Jones (1968), with the compact isotropic expression
also given by Blumenthal and Gould (1970). The code evaluates the kinematic
domain explicitly and uses extended precision for `q` and the endpoint-prone
shape function.

## Photon and lepton rates

For a physical spectral target density `n(epsilon,z)` in `cm^-3 eV^-1`, the
photon source per unit photon fraction `y=E_gamma/E_e` is

\[
 R_\gamma(E_e,y,z)=cE_e\int d\epsilon\,
 n(\epsilon,z)\frac{d\sigma(E_e,\epsilon,E_\gamma=yE_e)}{dE_\gamma}.
\]

For the redistributed lepton, the stored transfer fraction is
`y=1-E_e'/E_e`. Exact energy conservation including the incoming target photon
requires `E_gamma=epsilon+y E_e`, hence

\[
 R_e(E_e,y,z)=cE_e\int d\epsilon\,
 n(\epsilon,z)
 \left.\frac{d\sigma}{dE_\gamma}\right|_{E_\gamma=\epsilon+yE_e}.
\]

The integration limits are solved analytically from the exact `q` domain for
each table cell. The remaining target integral uses composite eight-point
Gauss-Legendre quadrature in `ln epsilon`, split at every photon-field
interpolation knot. Complete panels reuse cached photon densities; only the two
moving boundary panels are evaluated afresh. This combination is both fast and
stable for the narrow kinematic windows found near the endpoints.

## Transfer-odds coordinate

A plain logarithmic `y` grid resolves small transfers but undersamples
`y -> 1`. The table therefore stores

\[
 o=\frac{y}{1-y},\qquad y=\frac{o}{1+o}
\]

on a regular logarithmic axis. The default 384 nodes cover
`10^-14 <= y <= 1-10^-14`, resolving both endpoint tails with one scalar axis.
For a photon query use `o=x_gamma/(1-x_gamma)`. For an outgoing lepton with
`x_e=E_e'/E_e`, use `o=(1-x_e)/x_e`. The table values remain rates per unit
fraction, not per unit odds; no Jacobian is applied when interpolating a cell.

The transport sources are consequently

\[
 Q_\gamma(E)=\int\frac{dE_e}{E_e}N_e(E_e)
 R_\gamma(E_e,E/E_e,z),
\]

\[
 Q_e(E)=\int\frac{dE_e}{E_e}N_e(E_e)
 R_e(E_e,1-E/E_e,z).
\]

## Normalization and particle convention

Each incident electron or positron produces one photon and one outgoing lepton
of the same charge. There is no factor two. The same per-particle kernel can be
applied directly to an electron distribution, a positron distribution, or
their summed distribution.

The tests integrate the differential tables over the complete transfer domain
and verify

\[
 \int_0^1dy\,R_\gamma = \int_0^1dy\,R_e = \Gamma_{\rm IC},
\]

where `Gamma_IC` is independently computed with the exact total
Klein-Nishina cross section. They also verify photon-plus-lepton energy closure
in the ultrarelativistic limit, convergence after reducing the target
integration step from `0.25` to `0.1` in `ln epsilon`, and the configured
`(1+z)^3` physical-density scaling of the no-evolution Nitu2021 radio field.

## Generate and publish

```sh
build/gnuprop-generate-inverse-compton-secondaries \
  --data-dir data \
  --output inverse-compton-secondary-production.gpd
```

The master schema is `inverse-compton-secondary-production-rate-v1`, with axes
`(redshift, energy_transfer_odds, parent_lepton_energy)` and eight fields:
gamma and lepton rates for CMB, Saldana2021, Dominguez2011, and Nitu2021.
`gnuprop-publish-tables` converts it to 18 scalar files: two secondary
identities times nine valid target combinations. Use only one EBL alternative
in a target sum.
