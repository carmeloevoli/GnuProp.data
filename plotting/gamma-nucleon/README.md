# Photon-nucleon interactions: SOPHIA through chromo

Routines that drive SOPHIA 2.0 through
[chromo](https://github.com/impy-project/chromo) to produce, and then verify,
the two photopion inputs under `data/`:

| Table | Generator | How |
| --- | --- | --- |
| `xsecs_photopion_sophia.txt` | `generate_cross_sections.py` | SOPHIA's own cross-section routine, deterministic |
| `inelasticity_photopion_sophia.txt` | `generate_inelasticity.py` | measured from SOPHIA events |

Neither is fitted. The inelasticity table replaced a four-parameter curve,
`SophiaFitPhotoPionInelasticity`, which was the last piece of photopion physics
in this project that was neither archived author data nor derived from a
generator; the numbers that motivated the replacement are below.

## What is measured

The inelasticity that enters the loss integral is the fraction of the nucleon's
energy lost in one interaction, in the frame where the nucleon is
ultra-relativistic:

```text
kappa = 1 - E_leading / E_nucleon      (lab frame, Gamma -> infinity)
```

chromo runs SOPHIA in the nucleon rest frame with the photon along `+z`.
Boosting that frame until the nucleon is ultra-relativistic and head-on with
the photon multiplies every energy by `Gamma`, and the ratio becomes a ratio of
light-cone components, exactly in the limit:

```text
kappa = 1 - (E - p_z)_leading / (E - p_z)_nucleon
```

so no boost has to be applied. `./test_inelasticity_table.py --boost-check` re-derives
the same average through explicit boosts at `Gamma = 10^2, 10^4, 10^6` and
confirms the `1/Gamma^2` convergence, rather than taking the identity on trust.

`kappa_baryon` follows the leading baryon, which is what a propagation code
tracks: baryon number always continues, and a hyperon decays back to a nucleon
long before the next interaction. `kappa_nucleon` follows the leading proton or
neutron instead. The two agree below the hyperon threshold and separate above
it, so both are stored and both are plotted.

Each grid point also records the shape of the single-interaction distribution,
not only the standard error of its mean. The two are very different things:
with 200000 events the mean is known to under two parts per thousand, while the
distribution SOPHIA samples is broad, because one interaction can take almost
nothing or almost everything from the nucleon.

The spread is reported as the 16th, 50th, and 84th percentile rather than as
`mean +- sigma`. The inelasticity is bounded in `[0, 1]` and skewed, so a
symmetric band is a poor description: at `eps' = 1 TeV` it covers only 66% of
the events, and its lower edge sits at `0.15` where the 16th percentile is
`0.09`. The standard deviation is still stored, in `kappa_*_std`, for anyone
who wants it.

## Two chromo details worth knowing

1. chromo hands SOPHIA the *average* nucleon mass as the target's total energy
   while SOPHIA derives the momentum from its own mass table, so the target
   keeps a small momentum along the photon direction. The realised rest-frame
   photon energy is `0.9635` times the requested one, and the event record's
   prepended initial state does not show it. `sophia_inelasticity.py` measures
   the incoming light-cone component from the conserved final state, inverts
   the offset so a requested energy is delivered, and reads the realised energy
   back out of the events.
2. The Fortran library keeps its state in global common blocks: one generator
   per process, and the target cannot be changed after construction. chromo
   0.10.1 also fails to start SOPHIA for a neutron target at all (`error in
   function EF`). The shipped fit has no projectile dependence -- its `Nucleon`
   argument is unused -- so the proton scan is what the comparison needs.

That one-generator rule is why `--jobs` splits the *energy grid* across spawned
processes rather than the events: each worker builds its own generator with its
own seed, takes an interleaved slice of the grid so the expensive high-energy
points are shared out evenly, and the parent checks that every worker measured
the same incoming light-cone component before merging. Results therefore depend
on `--jobs`, which is recorded in the table header along with the seed. Repeating
a run with the same `--jobs`, `--seed`, and grid reproduces the table exactly.

## Use

```sh
# regenerate the two data tables
./generate_cross_sections.py                                  # seconds
./generate_inelasticity.py --points-per-decade 40 --events 100000 --jobs 12

# check the inelasticity table against fresh events
./test_inelasticity_table.py
./test_inelasticity_table.py --boost-check

# exploratory scan, both leading-particle definitions and percentiles
./measure_inelasticity.py --nodes 60 --events 200000 --jobs 12

# figure
./plot_inelasticity.py
```

`measure_inelasticity.py` writes `measurements/sophia-inelasticity-proton.txt`,
an aligned text table carrying its generator, seed, event count, percentiles,
and the definition above. `plot_inelasticity.py` reads it as an independent
cross-check of the production table, so the slow step runs once.

| File | Purpose |
| --- | --- |
| `sophia_inelasticity.py` | the generator wrapper, the light-cone inelasticity, and the measurement table format |
| `sophia_cross_section.py` | SOPHIA's cross-section routine, its threshold, and the shared grid |
| `generate_cross_sections.py` | regenerate `data/xsecs_photopion_sophia.txt` |
| `generate_inelasticity.py` | regenerate `data/inelasticity_photopion_sophia.txt` |
| `measure_inelasticity.py` | exploratory scans, with percentiles and both leading-particle definitions |
| `test_inelasticity_table.py` | table, provenance, reproducibility, and kinematics checks |
| `plot_inelasticity.py` | the table, its spread, and a consistency check |

## Why the fit was replaced

A scan at 60 energies from 0.15 GeV to 10^6 GeV with 200000 events each -- 12
million interactions, standard error on each mean under 0.2% -- put the old fit
8.8% out in rms and 22.0% out at worst, at `eps' = 0.74 GeV` where the Delta
resonance hands over to multi-pion production and a saturating power law has no
freedom left. Its plateau of `0.47` sat 7.7% above the measured `0.437`.

None of that was statistical: the same numbers came out of an earlier scan with
fifteen times fewer events. Tabulating the measurement removes the whole
discrepancy, and costs one text file.

The single-interaction distribution behind those means is wide and left-skewed.
Half its 16-84 percentile range, over its median, runs from `0.22` just above
threshold to a peak of `0.73` at `eps' = 0.44 GeV`, settling around `0.62` above
`10 GeV`, where the band spans `0.10` to `0.70`. The continuous-loss treatment
averages over that distribution by construction; the width is what a stochastic
treatment would have to sample. Above `100 GeV` the mean is `0.437` while the
median is `0.48`, because a long tail of near-elastic interactions pulls the
mean down -- and the mean is what belongs in `-(1/E) dE/dt`.

SOPHIA also has a step at `sqrt(s) = 2 GeV`, its own boundary between the
resonance treatment and multi-pion production: a finer scan resolves the mean
rising to `0.351` at `1.48 GeV`, dropping to `0.308` at `1.63 GeV`, and
recovering by `1.99 GeV`. It survives in the table, but it does not matter much:
that band carries at most 12.5% of the loss integrand, at `E = 10^21 eV`, and
even there removing the step shifts `beta` by 0.8%. Below `3e20 eV` it is
0.01% or less.

## The cross-section table

`generate_cross_sections.py` regenerates `data/xsecs_photopion_sophia.txt` by
calling SOPHIA's own cross-section routine through chromo. It generates no
events and fits nothing:

```text
crossection(eps_prime_GeV, ndir=3, nl0) -> microbarn
```

`ndir=3` is the total inelastic photohadronic cross section, the same code
chromo uses for `Sophia20.cross_section`, and `nl0` is 13 for a proton and 14
for a neutron.

**One trap.** `crossection` follows the last `initial(L0)` call rather than its
own `nl0` argument: after `initial(14)`, `crossection(0.3, 3, 13)` returns the
*neutron* value. Each nucleon is therefore tabulated in its own spawned
process. Getting this wrong looks like a plausible cross section, not an error.

The grid is reproducible from the generator alone:

* the threshold, found by bisecting for the lowest `eps'` with a non-zero cross
  section -- SOPHIA's own threshold, `0.151475304 GeV` for the proton and
  `0.149966577 GeV` for the neutron, not an analytic one;
* a first node one tenth of a step above the *lower* of the two;
* 400 points per decade, up to the last node at or below `2e6 GeV`;
* 2850 nodes, with the proton column zero on the two below its own threshold.

```sh
./generate_cross_sections.py                        # rewrite the data table
./generate_cross_sections.py --compare ../../data/xsecs_photopion_sophia.txt
```

### What this recovered

The previous `xsecs_photopion_{proton,neutron}_sophia.txt` had no recorded
provenance. Running the routine above against them showed they *were* SOPHIA's
`crossection(eps', 3, L0)` on the grid described here, agreeing to a median of
`1.5e-6` -- the whole difference being the six significant digits the files
stored. Two things came out of the comparison:

- **The neutron table was tabulated against the proton mass.** Its `s` column
  was built as `m_p^2 + 2 m_p eps'` while `SophiaPhotoPionCrossSection` read it
  back with the neutron mass, shifting the neutron cross section by 1% in `eps'`
  near threshold and 0.14% at high energy. Sharing one `eps'` grid removes the
  conversion, and with it that class of bug.
- **The legacy `phi` column was `int ds' (s' - m^2) sigma(s')`**, the
  Berezinsky-Gazizov integral, in `GeV^4 mb`. Nothing read it; it is gone.
