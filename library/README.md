# Reference publications

These papers are retained as local references for checking source conventions,
model-specific converters, and interaction-rate implementations. They are not
runtime inputs.

Except for the 1992 ApJ paper, which predates the arXiv, these are the author
preprints rather than the publisher versions, so they can be tracked here
alongside the code they document.

| File | Reference | SHA-256 |
| --- | --- | --- |
| `Dominguez+11_1007.1459v4.pdf` | arXiv:1007.1459v4 | `b1c28fc8dc44c10a9521cd55341b8ceea535b38805c9c025ac3f2c3485b3fd31` |
| `Saldana+21_2012.03035v2.pdf` | arXiv:2012.03035v2 | `d1bd74a9e08980c52c13b0b9c920de3b3cc8ee1fc8a9f842547dffa20327834d` |
| `Chodorowski+92_ApJ_400.pdf` | ApJ 400 (1992) 181 | `82a7292299f6702a8cd58a7a6e0079dced0e0671b7e05b562be3686c2cd8899d` |
| `Kelner+08_0803.0688v3.pdf` | arXiv:0803.0688v3 | `f8f89dd8e3cd5d2ec1c432038027117f03b1b12c0ff5524255568e3719fdbe6a` |
| `Mücke+00_9903478v1.pdf` | arXiv:astro-ph/9903478v1 | `6a74b710a8aea7428101dd796fc8c6741ef19b5b8aac09fca4f4dae191966c6d` |

`tests/verify_reference_publications.cmake` checks every entry, so a replaced
or re-downloaded file fails the test until this table is updated with it.

The Domínguez et al. convention was checked against equations 7 and 15 of
arXiv:1007.1459v4: the tabulated EBL spectrum is comoving, whereas the
interaction calculation uses proper photon number density. The Saldana-Lopez
et al. convention was checked against arXiv:2012.03035v2 and its supplementary
table header, both of which identify the supplied EBL SED as comoving.

The proton photopair loss calculation was checked against equation 3.11 and
the fitted loss function in equations 3.14--3.19 of Chodorowski, Zdziarski &
Sikora, ApJ 400 (1992) 181. The fit is represented by a replaceable physics
interface rather than being embedded in the numerical integrator.

The photopion secondary-production kernels were checked against equations
27--41 and Tables I--III of Kelner & Aharonian, Phys. Rev. D 78, 034013
(2008), and against the corrections in Phys. Rev. D 82, 099901(E) (2010).
The erratum is linked by DOI in the model documentation and is not a local
runtime input.

Mücke et al. describes SOPHIA, the event generator behind both photopion inputs
under `data/`. Unlike the other references, it is not used to check a
convention by hand: the cross sections are read straight out of SOPHIA's own
`crossection` routine and the mean inelasticity is measured from its events,
both through [chromo](https://github.com/impy-project/chromo), by the scripts in
`plotting/gamma-nucleon/`. The paper is kept here as the description of the
model those tables come from, and as the citation for it.
