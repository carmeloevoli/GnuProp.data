# Nitu et al. (2021) universal radio background

Reference:

- I. C. Nitu, H. T. J. Bevins, J. D. Bray, and A. M. M. Scaife,
  *An updated estimate of the cosmic radio background and implications for
  ultra-high-energy photon propagation*, Astroparticle Physics 126 (2021)
  102532, DOI: `10.1016/j.astropartphys.2020.102532`, arXiv:`2004.13596`.

The author preprint is archived locally as
[`library/Nitu+20_2004.13596v1.pdf`](../../../library/Nitu+20_2004.13596v1.pdf).

The analytic polynomial used by GnuProp.data is transcribed from
`URB_Nitu21.getDensity` in CRPropa3-data:

<https://github.com/CRPropa/CRPropa3-data/blob/34b10e27375c0e9894d7c984ac15fb96e12975ef/photonField.py>

For `x = log10(nu / MHz)`, that implementation evaluates

```text
log10[I_nu / (W m^-2 Hz^-1 sr^-1)] = sum_{k=0}^{10} p_k x^k
```

with

```text
p = [-1.9847e1, -2.9857e-1, -2.6984e-1,  9.5393e-2,
     -4.9059e-2,  4.4297e-3,  7.6038e-3, -1.9690e-3,
     -2.2573e-4,  1.1762e-4, -9.9443e-6]
```

over `1 kHz <= nu <= 1 THz`. The spectral number density follows from

```text
dn/dE = 4 pi I_nu / (h c E).
```

GnuProp.data treats this present-day spectrum as non-evolving: its comoving
spectral density at fixed local photon energy is constant. Consequently the
`PhotonField` interface returns the physical density
`n(E,z) = (1+z)^3 n(E,0)`.
