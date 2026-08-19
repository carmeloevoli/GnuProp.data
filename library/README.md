# Reference publications

These papers are retained as local references for checking source conventions,
model-specific converters, and interaction-rate implementations. They are not
runtime inputs.

| File | SHA-256 |
| --- | --- |
| `Dominguez+11_1007.1459v4.pdf` | `b1c28fc8dc44c10a9521cd55341b8ceea535b38805c9c025ac3f2c3485b3fd31` |
| `Saldana+21_2012.03035v2.pdf` | `d1bd74a9e08980c52c13b0b9c920de3b3cc8ee1fc8a9f842547dffa20327834d` |
| `Chodorowski+92_ApJ_400.pdf` | `82a7292299f6702a8cd58a7a6e0079dced0e0671b7e05b562be3686c2cd8899d` |
| `Kelner+08_PRD_78.pdf` | `93d0bd1eddf62244204adb1f9b30ba24d21c05f6b09e1614243cbf7e25bf7c81` |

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
