"""Measure the mean photopion inelasticity with SOPHIA 2.0 through chromo.

    https://github.com/impy-project/chromo

Definition
----------
The inelasticity that enters the continuous-loss integral is the fraction of
the nucleon's energy lost in one interaction, seen in the frame where the
nucleon is ultra-relativistic:

    kappa = 1 - E_leading / E_nucleon   (lab frame, Gamma -> infinity).

chromo runs SOPHIA in the nucleon rest frame with the photon along +z.  Boosting
that frame so the nucleon becomes ultra-relativistic and head-on with the photon
multiplies every energy by ``Gamma`` and turns the ratio into a ratio of
light-cone components, exactly in the limit:

    kappa = 1 - (E - p_z)_leading / (E - p_z)_nucleon.

So no boost has to be applied at all: the light-cone ratio *is* the lab-frame
inelasticity, and it is independent of ``Gamma``.  ``boost_inelasticity`` below
re-derives the same number with an explicit boost, which is what the tests use
to check the argument rather than assume it.

Two chromo details this module works around
-------------------------------------------
1. chromo hands SOPHIA the *average* nucleon mass as the target's total energy,
   while SOPHIA derives the momentum from its own mass table.  The target is
   therefore left with a small momentum along the photon direction, and the
   realised rest-frame photon energy is about 3.7% below the requested one.
   The event record's prepended initial state does not show this, so the
   incoming light-cone is measured from the conserved final state instead, and
   ``photon_energy_for`` inverts the offset so a requested energy is delivered.
2. The Fortran library is global state: only one generator may exist per
   process, and the target nucleon cannot be changed after construction.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

GeV = 1.0e9

NUCLEON_MASS_eV = {"proton": 938.27208816e6, "neutron": 939.56542052e6}

# The single-interaction inelasticity is bounded in [0, 1] and skewed, so its
# spread is reported as percentiles rather than as a symmetric mean +- sigma.
LOWER_PERCENTILE, MEDIAN_PERCENTILE, UPPER_PERCENTILE = 16.0, 50.0, 84.0

# Hyperons are stable in chromo's SOPHIA final state, so the leading baryon is a
# Lambda or a Sigma in about 8% of events at 1 TeV. Their lab decay length at the
# Lorentz factors of interest is around 1e-9 Mpc, so a propagation code sees the
# daughter nucleon, not the hyperon. Decaying them is what makes the leading
# baryon and the leading nucleon the same particle.
HYPERONS = (3122, 3222, 3112, 3212, 3322, 3312, 3334)
NEUTRAL_PION_MASS_eV = 134.9768e6

TARGET_ALIASES = {"p": "proton", "proton": "proton", "n": "neutron", "neutron": "neutron"}

__all__ = [
    "Measurement",
    "NUCLEON_MASS_eV",
    "SophiaInelasticity",
    "logarithmic_grid",
    "parallel_scan",
    "read_measurements",
    "threshold_energy_eV",
    "write_measurements",
]

_INSTANTIATED = False


class SophiaUnavailable(RuntimeError):
    """Raised when chromo, or this target inside chromo, cannot be used."""


def threshold_energy_eV(target: str = "proton") -> float:
    """Rest-frame photon energy at which single-pion production opens."""
    mass = NUCLEON_MASS_eV[TARGET_ALIASES[target]]
    pion = NEUTRAL_PION_MASS_eV
    return pion * (2.0 * mass + pion) / (2.0 * mass)


def logarithmic_grid(minimum: float, maximum: float, size: int) -> np.ndarray:
    """A logarithmic grid, endpoints included."""
    if not (minimum > 0.0 and maximum > minimum and size >= 2):
        raise ValueError("need 0 < minimum < maximum and at least two nodes")
    return np.geomspace(minimum, maximum, size)


@dataclass(frozen=True)
class Measurement:
    """Mean inelasticity at one rest-frame photon energy.

    ``kappa_baryon`` follows the leading baryon, which is what a propagation
    code tracks: baryon number always continues, and a hyperon decays back to a
    nucleon long before the next interaction.  ``kappa_nucleon`` instead follows
    the leading proton or neutron, and is reported alongside because the two
    definitions part company above the hyperon threshold.
    """

    rest_frame_photon_energy_eV: float
    requested_photon_energy_eV: float
    events: int
    kappa_baryon: float
    kappa_baryon_error: float
    kappa_baryon_std: float
    kappa_baryon_p16: float
    kappa_baryon_p50: float
    kappa_baryon_p84: float
    kappa_nucleon: float
    kappa_nucleon_error: float
    kappa_nucleon_std: float
    kappa_nucleon_p16: float
    kappa_nucleon_p50: float
    kappa_nucleon_p84: float
    nucleon_events: int
    empty_events: int

    @property
    def rest_frame_photon_energy_GeV(self) -> float:
        return self.rest_frame_photon_energy_eV / GeV

    @property
    def relative_spread(self) -> float:
        """Half the 16-84 percentile range, divided by the median."""
        return 0.5 * (self.kappa_baryon_p84 - self.kappa_baryon_p16) / (
            self.kappa_baryon_p50
        )

    def kappa(self, leading: str = "baryon") -> Tuple[float, float, float]:
        """The mean, its standard error, and the event-to-event spread."""
        if leading == "baryon":
            return self.kappa_baryon, self.kappa_baryon_error, self.kappa_baryon_std
        if leading == "nucleon":
            return (
                self.kappa_nucleon,
                self.kappa_nucleon_error,
                self.kappa_nucleon_std,
            )
        raise ValueError(f"unknown leading-particle choice '{leading}'")


def _is_baryon(pid: np.ndarray) -> np.ndarray:
    """PDG rule: four-digit codes with a non-zero first quark field."""
    code = np.abs(pid)
    return (code >= 1000) & (code < 10000) & ((code // 1000) % 10 != 0)


def _is_nucleon(pid: np.ndarray) -> np.ndarray:
    code = np.abs(pid)
    return (code == 2212) | (code == 2112)


class SophiaInelasticity:
    """One SOPHIA generator, and the measurements taken from it.

    Only one instance may exist per process, and it is bound to one target
    nucleon, because the underlying Fortran library keeps its state in global
    common blocks.  Scan protons and neutrons in separate processes.
    """

    def __init__(
        self,
        target: str = "proton",
        seed: int = 12345,
        decay_hyperons: bool = True,
    ) -> None:
        global _INSTANTIATED
        if target not in TARGET_ALIASES:
            raise ValueError(
                f"unknown target '{target}'; expected proton or neutron"
            )
        self.target = TARGET_ALIASES[target]
        self.seed = int(seed)
        self.nucleon_mass_eV = NUCLEON_MASS_eV[self.target]
        self.threshold_eV = threshold_energy_eV(self.target)

        if _INSTANTIATED:
            raise SophiaUnavailable(
                "SOPHIA keeps its state in Fortran common blocks, so only one "
                "generator can exist per process. Run the other target in a "
                "separate process."
            )

        try:
            from chromo.kinematics import FixedTarget, TotalEnergy
            from chromo.models import Sophia20
        except ImportError as error:  # pragma: no cover - environment dependent
            raise SophiaUnavailable(
                "chromo is not installed in this interpreter. See "
                "https://github.com/impy-project/chromo, or "
                "'pip install -r requirements.txt'."
            ) from error

        self._FixedTarget = FixedTarget
        self._TotalEnergy = TotalEnergy
        start = 4.0 * self.threshold_eV / GeV
        try:
            self._generator = Sophia20(
                FixedTarget(TotalEnergy(start), "gamma", self.target), seed=self.seed
            )
        except Exception as error:  # pragma: no cover - environment dependent
            raise SophiaUnavailable(
                f"chromo could not start SOPHIA for a {self.target} target: {error}"
            ) from error
        _INSTANTIATED = True

        self.decay_hyperons = bool(decay_hyperons)
        if self.decay_hyperons:
            for pdgid in HYPERONS:
                for sign in (1, -1):
                    self._generator.set_stable(sign * pdgid, False)

        self._light_cone_ratio = self._calibrate()

    # -- calibration ------------------------------------------------------

    def _set_photon_energy(self, photon_energy_eV: float) -> None:
        self._generator.kinematics = self._FixedTarget(
            self._TotalEnergy(photon_energy_eV / GeV), "gamma", self.target
        )

    def _calibrate(self) -> float:
        """Measure ``(E - p_z)_nucleon / m_N`` as SOPHIA actually set it up.

        The incoming photon contributes nothing to ``E - p_z``, so the conserved
        final-state sum is the incoming nucleon's light-cone component.
        """
        self._set_photon_energy(4.0 * self.threshold_eV)
        for event in self._generator(1):
            final = event.final_state()
            if final.pid.size == 0:
                continue
            return float((final.en - final.pz).sum()) * GeV / self.nucleon_mass_eV
        raise SophiaUnavailable(
            "SOPHIA produced no final-state particles during calibration"
        )

    @property
    def light_cone_ratio(self) -> float:
        """``(E - p_z)_nucleon / m_N``; 1 if chromo left the nucleon at rest."""
        return self._light_cone_ratio

    def photon_energy_for(self, rest_frame_photon_energy_eV: float) -> float:
        """The energy to request so the realised rest-frame energy is the wanted one."""
        return rest_frame_photon_energy_eV / self._light_cone_ratio

    def realised_energy(self, photon_energy_eV: float) -> float:
        """The rest-frame photon energy a requested energy actually delivers."""
        return photon_energy_eV * self._light_cone_ratio

    # -- measurement ------------------------------------------------------

    def measure(
        self, rest_frame_photon_energy_eV: float, events: int = 10000
    ) -> Measurement:
        """Sample ``events`` interactions and average the inelasticity."""
        if rest_frame_photon_energy_eV <= self.threshold_eV:
            raise ValueError(
                f"{rest_frame_photon_energy_eV:.6g} eV is at or below the "
                f"{self.target} photopion threshold of {self.threshold_eV:.6g} eV"
            )
        if events < 1:
            raise ValueError("at least one event is required")

        requested = self.photon_energy_for(rest_frame_photon_energy_eV)
        self._set_photon_energy(requested)

        baryon = np.full(events, np.nan)
        nucleon = np.full(events, np.nan)
        incoming_light_cone = np.full(events, np.nan)
        empty = 0
        for index, event in enumerate(self._generator(events)):
            final = event.final_state()
            if final.pid.size == 0:
                empty += 1
                continue
            light_cone = np.asarray(final.en - final.pz, dtype=float)
            incoming = light_cone.sum()
            if incoming <= 0.0:
                empty += 1
                continue
            incoming_light_cone[index] = incoming
            is_baryon = _is_baryon(final.pid) & (final.pid > 0)
            if is_baryon.any():
                baryon[index] = 1.0 - light_cone[is_baryon].max() / incoming
            is_nucleon = _is_nucleon(final.pid) & (final.pid > 0)
            if is_nucleon.any():
                nucleon[index] = 1.0 - light_cone[is_nucleon].max() / incoming

        # The realised energy is read back from the events themselves rather
        # than assumed from the calibration, so any drift shows up in the table.
        realised = requested * _mean(incoming_light_cone) * GeV / self.nucleon_mass_eV
        baryon_percentiles = _percentiles(baryon)
        nucleon_percentiles = _percentiles(nucleon)

        return Measurement(
            rest_frame_photon_energy_eV=realised,
            requested_photon_energy_eV=requested,
            events=events,
            kappa_baryon=_mean(baryon),
            kappa_baryon_error=_standard_error(baryon),
            kappa_baryon_std=_standard_deviation(baryon),
            kappa_baryon_p16=baryon_percentiles[0],
            kappa_baryon_p50=baryon_percentiles[1],
            kappa_baryon_p84=baryon_percentiles[2],
            kappa_nucleon=_mean(nucleon),
            kappa_nucleon_error=_standard_error(nucleon),
            kappa_nucleon_std=_standard_deviation(nucleon),
            kappa_nucleon_p16=nucleon_percentiles[0],
            kappa_nucleon_p50=nucleon_percentiles[1],
            kappa_nucleon_p84=nucleon_percentiles[2],
            nucleon_events=int(np.count_nonzero(np.isfinite(nucleon))),
            empty_events=empty,
        )

    def scan(
        self,
        rest_frame_photon_energies_eV: Sequence[float],
        events: int = 10000,
        progress: bool = False,
    ) -> List[Measurement]:
        """Measure a whole grid, reusing the one generator."""
        results = []
        total = len(rest_frame_photon_energies_eV)
        for index, energy in enumerate(rest_frame_photon_energies_eV, start=1):
            result = self.measure(energy, events)
            results.append(result)
            if progress:
                print(
                    f"  [{index:3d}/{total}] eps' = "
                    f"{result.rest_frame_photon_energy_GeV:11.5g} GeV   "
                    f"kappa = {result.kappa_baryon:.4f} "
                    f"+- {result.kappa_baryon_error:.4f}",
                    flush=True,
                )
        return results

    # -- cross-check ------------------------------------------------------

    def boost_comparison(
        self,
        rest_frame_photon_energy_eV: float,
        events: int,
        lorentz_factors: Sequence[float] = (1.0e2, 1.0e4, 1.0e6),
    ) -> Tuple[float, Dict[float, float]]:
        """Re-derive the same average with explicit boosts, on one event sample.

        Returns the light-cone mean and, for each ``Gamma``, the mean of
        ``1 - E_leading/E_nucleon`` in the frame where the nucleon carries
        ``Gamma`` times its mass and meets the photon head-on.  The boosted
        values must approach the light-cone one as ``Gamma`` grows; that is what
        justifies using the light-cone ratio everywhere else in this module.
        """
        for factor in lorentz_factors:
            if factor <= 1.0:
                raise ValueError("every boost needs Gamma > 1")
        # The incoming photon travels along +z with E = p_z, so subtracting it
        # from the conserved final-state total gives the incoming nucleon
        # exactly, without trusting the record's prepended initial state.
        photon = self.photon_energy_for(rest_frame_photon_energy_eV) / GeV
        self._set_photon_energy(photon * GeV)

        light_cone_values: List[float] = []
        boosted_values: Dict[float, List[float]] = {f: [] for f in lorentz_factors}
        for event in self._generator(events):
            final = event.final_state()
            if final.pid.size == 0:
                continue
            is_baryon = _is_baryon(final.pid) & (final.pid > 0)
            if not is_baryon.any():
                continue
            energy = np.asarray(final.en, dtype=float)
            momentum = np.asarray(final.pz, dtype=float)

            light_cone = energy - momentum
            light_cone_values.append(
                1.0 - light_cone[is_baryon].max() / light_cone.sum()
            )
            for factor in lorentz_factors:
                beta = math.sqrt(1.0 - 1.0 / factor**2)
                boosted = energy - beta * momentum
                incoming = (energy.sum() - photon) - beta * (momentum.sum() - photon)
                boosted_values[factor].append(
                    1.0 - boosted[is_baryon].max() / incoming
                )

        return (
            float(np.mean(light_cone_values)),
            {factor: float(np.mean(values)) for factor, values in boosted_values.items()},
        )


def _mean(values: np.ndarray) -> float:
    finite = values[np.isfinite(values)]
    return float(finite.mean()) if finite.size else float("nan")


def _scan_chunk(task):
    """Run one slice of the grid in this process. Used as a pool worker."""
    target, seed, energies, events, decay_hyperons = task
    sophia = SophiaInelasticity(target, seed=seed, decay_hyperons=decay_hyperons)
    return sophia.light_cone_ratio, sophia.scan(energies, events)


def parallel_scan(
    target: str,
    rest_frame_photon_energies_eV: Sequence[float],
    events: int = 10000,
    jobs: int = 1,
    seed: int = 12345,
    progress: bool = True,
    decay_hyperons: bool = True,
) -> Tuple[List[Measurement], float]:
    """Scan a grid, optionally across several processes.

    One generator per process is the hard constraint, so parallelism means
    splitting the energies rather than the events.  The split is interleaved
    because a high-energy event costs far more than a low-energy one, and each
    worker gets its own seed, so the numbers depend on ``jobs``; the value is
    recorded with the results.
    """
    energies = [float(value) for value in rest_frame_photon_energies_eV]
    if jobs < 1:
        raise ValueError("jobs must be at least one")
    if jobs == 1:
        sophia = SophiaInelasticity(target, seed=seed, decay_hyperons=decay_hyperons)
        return sophia.scan(energies, events, progress=progress), sophia.light_cone_ratio

    import multiprocessing

    chunks = [
        (target, seed + index, energies[index::jobs], events, decay_hyperons)
        for index in range(min(jobs, len(energies)))
    ]
    chunks = [chunk for chunk in chunks if chunk[2]]

    results: List[Measurement] = []
    ratios = []
    context = multiprocessing.get_context("spawn")
    with context.Pool(len(chunks)) as pool:
        for finished, (ratio, measurements) in enumerate(
            pool.imap_unordered(_scan_chunk, chunks), start=1
        ):
            ratios.append(ratio)
            results.extend(measurements)
            if progress:
                print(
                    f"  [{finished:2d}/{len(chunks)}] worker done, "
                    f"{len(measurements)} energies",
                    flush=True,
                )

    if max(ratios) - min(ratios) > 1.0e-12:
        raise RuntimeError(
            "workers disagree about the incoming nucleon light-cone component: "
            + ", ".join(f"{ratio:.12f}" for ratio in ratios)
        )
    results.sort(key=lambda item: item.rest_frame_photon_energy_eV)
    return results, ratios[0]


def _percentiles(values: np.ndarray) -> Tuple[float, float, float]:
    """The 16th, 50th, and 84th percentile of the sampled inelasticity."""
    finite = values[np.isfinite(values)]
    if finite.size < 1:
        return (float("nan"),) * 3
    lower, median, upper = np.percentile(
        finite, [LOWER_PERCENTILE, MEDIAN_PERCENTILE, UPPER_PERCENTILE]
    )
    return float(lower), float(median), float(upper)


def _standard_deviation(values: np.ndarray) -> float:
    """Spread of the single-interaction inelasticity, not of its mean."""
    finite = values[np.isfinite(values)]
    if finite.size < 2:
        return float("nan")
    return float(finite.std(ddof=1))


def _standard_error(values: np.ndarray) -> float:
    finite = values[np.isfinite(values)]
    if finite.size < 2:
        return float("nan")
    return float(_standard_deviation(values) / math.sqrt(finite.size))


# -- storage --------------------------------------------------------------

COLUMNS = (
    ("rest_frame_photon_energy_eV", "eV", float),
    ("kappa_baryon", "1", float),
    ("kappa_baryon_error", "1", float),
    ("kappa_baryon_std", "1", float),
    ("kappa_baryon_p16", "1", float),
    ("kappa_baryon_p50", "1", float),
    ("kappa_baryon_p84", "1", float),
    ("kappa_nucleon", "1", float),
    ("kappa_nucleon_error", "1", float),
    ("kappa_nucleon_std", "1", float),
    ("kappa_nucleon_p16", "1", float),
    ("kappa_nucleon_p50", "1", float),
    ("kappa_nucleon_p84", "1", float),
    ("events", "1", int),
    ("nucleon_events", "1", int),
)


def write_measurements(
    path, measurements: Sequence[Measurement], metadata: Optional[Dict[str, str]] = None
) -> Path:
    """Write a scan as an aligned text table with a provenance header."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    header = dict(metadata or {})
    lines = [f"# {key}: {value}" for key, value in header.items()]
    lines.append("# columns: " + ", ".join(name for name, _, _ in COLUMNS))
    for item in measurements:
        cells = []
        for name, _, kind in COLUMNS:
            value = getattr(item, name)
            cells.append(f"{value:d}" if kind is int else f"{value:.6e}")
        lines.append(" ".join(cells))
    path.write_text("\n".join(lines) + "\n")
    return path


def read_measurements(path) -> Tuple[np.ndarray, Dict[str, str]]:
    """Read a scan back as a structured array plus its header."""
    path = Path(path)
    metadata: Dict[str, str] = {}
    for line in path.read_text().splitlines():
        if not line.startswith("#"):
            break
        body = line[1:].strip()
        if ":" in body:
            key, value = body.split(":", 1)
            metadata[key.strip()] = value.strip()
    # The column layout comes from the file's own header, so a table written
    # before a column was added still reads back.
    known = {name: kind for name, _, kind in COLUMNS}
    # The energy column briefly carried its unit in brackets instead of in its
    # name; accept both so an older table still loads.
    known["rest_frame_photon_energy"] = float
    names = [
        column.strip().split(" [")[0]
        for column in metadata.get(
            "columns", ", ".join(name for name, _, _ in COLUMNS)
        ).split(",")
    ]
    unknown = [name for name in names if name not in known]
    if unknown:
        raise ValueError(f"'{path}' has unknown columns: {', '.join(unknown)}")
    table = np.loadtxt(
        path,
        comments="#",
        dtype=[
            (
                "rest_frame_photon_energy_eV"
                if name == "rest_frame_photon_energy"
                else name,
                known[name],
            )
            for name in names
        ],
        ndmin=1,
    )
    return table, metadata
