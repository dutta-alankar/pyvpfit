"""The forward model: absorption profiles over a set of fitting regions."""

from __future__ import annotations

from collections import OrderedDict
from pathlib import Path

import numpy as np

from .atomdata import AtomTable, Line
from .constants import C_KMS, LYA, LYMAN_LIMIT
from .lsf import Resolution, convolve
from .params import Values
from .profiles import KH_RANGE, VPFIT_DAMPING, kh_ratio, line_tau, lyman_continuum
from .setupfile import Setup
from .spectrum import Spectrum
from .startfile import Component, RegionSpec


class Region:
    """Pixels lo..hi (0-based, inclusive) of a spectrum, extended for convolution."""

    def __init__(self, spec: Spectrum, rspec: RegionSpec, resolution: Resolution, setup: Setup, number: int):
        self.spec, self.rspec, self.resolution, self.number = spec, rspec, resolution, number
        inside = np.flatnonzero((spec.wave >= rspec.low) & (spec.wave <= rspec.high))
        if len(inside) < 2:
            raise ValueError(f"{rspec.filename}: no data between {rspec.low} and {rspec.high} A")
        self.lo, self.hi = int(inside[0]), int(inside[-1])
        self.xlo = max(0, self.lo - setup.nchext)
        self.xhi = min(len(spec) - 1, self.hi + setup.nchext)
        ext = slice(self.xlo, self.xhi + 1)
        self.wave, self.data = spec.wave[ext], spec.flux[ext]
        self.err, self.rms, self.cont = spec.err[ext], spec.rms[ext], spec.cont[ext]
        fit = np.zeros(len(self.wave), bool)
        fit[self.lo - self.xlo : self.hi - self.xlo + 1] = True
        self.fit = fit
        self.good = fit & spec.good[ext]
        middle = 0.5 * (self.wave[1:] + self.wave[:-1])
        first = 2 * self.wave[0] - middle[0]
        last = 2 * self.wave[-1] - middle[-1]
        self.edges = np.concatenate([[first], middle, [last]])
        self.nsub = 0
        self.preset: PresetTau | None = None
        self.set_sampling(setup.nsubmin)

    @property
    def centre(self) -> float:
        return 0.5 * (self.rspec.low + self.rspec.high)

    def set_sampling(self, nsub: int) -> None:
        """Divide every pixel into ``nsub`` equal parts."""
        nsub = max(1, int(nsub))
        if nsub == self.nsub:
            return
        self.nsub = nsub
        frac = (np.arange(nsub) + 0.5) / nsub
        self.sub = (self.edges[:-1, None] + np.diff(self.edges)[:, None] * frac).ravel()
        self.sub_cont = np.interp(self.sub, self.wave, self.cont)

    def rebin(self, values: np.ndarray) -> np.ndarray:
        return values.reshape(-1, self.nsub).mean(axis=1) if self.nsub > 1 else values

    def contains(self, wave: float) -> bool:
        return self.edges[0] <= wave <= self.edges[-1]

    def covers(self, comp: Component, z: float) -> bool:
        """Does a special entry (<>, __, >>) apply to this region?"""
        if comp.region:
            return comp.region == self.number
        return self.rspec.low <= LYA * (1 + z) <= self.rspec.high


def read_distortion(name: str) -> np.ndarray:
    """Exposure settings: rows of lowest, central and highest wavelength (A), and exposure time."""
    rows = [
        [float(t) for t in raw.replace(",", " ").split()[:4]]
        for raw in Path(name).read_text().splitlines()
        if raw.strip() and raw.strip()[0] not in "!#"
    ]
    table = np.array([row for row in rows if len(row) == 4]).reshape(-1, 4)
    if not len(table):
        raise ValueError(f"{name}: no exposures (lowest, central, highest wavelength, time)")
    if (table[:, 3] < 0).any():
        raise ValueError(f"{name}: negative exposure time")
    return table


def distortion_offset(table: np.ndarray, wave: np.ndarray) -> np.ndarray:
    """Exposure-weighted mean of (wavelength - central wavelength) over the settings covering it."""
    low, centre, high, time = table.T[:, :, None]
    weight = np.where((wave >= low) & (wave <= high), time, 0.0)
    total = weight.sum(axis=0)
    offset = (weight * (wave - centre)).sum(axis=0) / np.where(total > 0, total, 1)
    return np.asarray(np.where(total > 0, offset, 0.0))


class Model:
    """Evaluates the fitted flux in every region for given component parameters."""

    def __init__(
        self,
        regions: list[Region],
        comps: list[Component],
        table: AtomTable,
        setup: Setup,
        log_n: bool = True,
        scale: float = 1.0,
        emission: bool = False,
    ):
        self.regions, self.comps, self.table, self.setup = regions, comps, table, setup
        self.log_n, self.scale, self.emission = log_n, scale, emission
        self._cache: OrderedDict = OrderedDict()
        self._patterns: dict[str, np.ndarray] = {}
        for comp in comps:
            if comp.kind == "line" and comp.ion not in table:
                raise KeyError(f"{comp.element}{comp.level} is not in the atomic data table")

    def choose_sampling(self, widths: np.ndarray) -> None:
        """Set sub-pixels so the narrowest line has ``nfwhmp`` of them per FWHM."""
        s = self.setup
        lines = [i for i, c in enumerate(self.comps) if c.kind == "line"]
        narrowest = min((widths[i] for i in lines), default=1e9)
        for region in self.regions:
            if region.resolution.nsub:
                nsub = region.resolution.nsub
            else:
                pixel = float(np.median(np.diff(region.edges) / region.wave)) * C_KMS
                fwhm = 1.6651 * max(narrowest, 1e-3)
                nsub = int(np.clip(np.ceil(s.nfwhmp * pixel / fwhm), s.nsubmin, s.nsubmax))
            if nsub != region.nsub:
                region.set_sampling(nsub)
                self._cache.clear()

    def column(self, value: float) -> float:
        return (10.0**value if self.log_n else value) / self.scale

    def _rest_wave(self, line: Line, x4: float, flag: str) -> float:
        """Shift a rest wavelength for a change in alpha (q) or in mu (m)."""
        if not x4 or not line.q or not flag:
            return line.wave
        change = x4 * self.setup.daoaunit
        if flag[0].lower() == "m":
            return line.wave * (1 + line.q * change)
        return 1e8 / (1e8 / line.wave + line.q * ((1 + change) ** 2 - 1))

    def _lines(self, region: Region, comp: Component, column: float, z: float, b: float) -> list[Line]:
        chosen = []
        for line in self.table.ion(*comp.ion):
            if line.f < 1e-10:
                continue  # the Lyman limit marker
            observed = line.wave * (1 + z)
            if region.contains(observed) or self._reaches(region, comp, line, column, z, b):
                chosen.append(line)
        return chosen

    def _reaches(self, region: Region, comp: Component, line: Line, column: float, z: float, b: float) -> bool:
        """Does a line centred outside the region still absorb inside it?

        H I damping wings are always followed; other ions only above ``fcollallzn``.
        """
        limit = 1e-6
        if comp.ion != ("H", "I"):
            if not self.setup.fcollallzn or column * line.f < 10 ** self.setup.fcollallzn[0]:
                return False
            limit = self.setup.fcollallzn[1]
        edge = region.edges[0] if line.wave * (1 + z) < region.edges[0] else region.edges[-1]
        return bool(column * line_tau(np.array([edge]), line, z, b)[0] > limit)

    def _distortion(self, region: Region) -> np.ndarray | float:
        """Distance (A) from the centre of the exposures, for a velocity shift linear in wavelength."""
        if not any(c.kind == "distort" for c in self.comps):
            return 0.0
        files = self.setup.distortion[1] if self.setup.distortion else []
        if not files:
            raise ValueError("a ~~ entry needs the setup option: distortion step file1 [file2 ...]")
        name = files[min(region.number, len(files)) - 1]
        if name not in self._patterns:
            self._patterns[name] = read_distortion(name)
        return distortion_offset(self._patterns[name], region.sub)

    def _kramers_heisenberg(self, wave: np.ndarray, z: float, b: float, voigt: np.ndarray) -> np.ndarray:
        """Replace Voigt opacity where the Kramers-Heisenberg profile applies; needs the whole series."""
        rest = wave / (1 + z)
        inside = (rest >= KH_RANGE[0]) & (rest <= KH_RANGE[1])
        if not inside.any():
            return voigt
        series = [line for line in self.table.ion("H", "I") if line.f > 1e-10]
        total = np.zeros(int(inside.sum()))
        for line in series:
            total += line_tau(wave[inside], line, z, b)
        out = voigt.copy()
        out[inside] = total * kh_ratio(rest[inside], series, self.setup.khform == "standard")
        return out

    def unit_tau(
        self,
        region: Region,
        comp: Component,
        column: float,
        z: float,
        b: float,
        x4: float,
        shift: float,
        slope: float = 0.0,
    ) -> np.ndarray | None:
        """Optical depth per unit column density of one component in one region."""
        lines = self._lines(region, comp, column, z, b)
        is_hi = comp.ion == ("H", "I")
        limit = is_hi and np.log10(max(column, 1)) >= self.setup.llscol and region.sub[0] < 913 * (1 + z)
        kh = is_hi and self.setup.khspec is not None and column > self.setup.khspec
        if not lines and not limit and not kh:
            return None
        key = (id(region), comp.ion, z, b, x4, shift, slope, comp.tx, kh, limit, len(lines))
        if key in self._cache:
            self._cache.move_to_end(key)
            return self._cache[key]
        wave = region.sub / (1 + (shift + slope * self._distortion(region)) / C_KMS)
        damping = 1.0 if self.setup.exactdamping else VPFIT_DAMPING
        tau = np.zeros_like(wave)
        for line in lines:
            rest = self._rest_wave(line, x4, comp.tx)
            moved = (
                line
                if rest == line.wave
                else Line(line.element, line.level, rest, line.f, line.gamma, line.mass, line.q)
            )
            tau += line_tau(wave, moved, z, b, damping)
        if kh:
            tau = self._kramers_heisenberg(wave, z, b, tau)
        if limit:
            tau += lyman_continuum(wave / (1 + z), self._effective_limit())
        self._cache[key] = tau
        if len(self._cache) > 40 * max(8, len(self.comps)):
            self._cache.popitem(last=False)
        return tau

    def _effective_limit(self) -> float:
        waves = [x.wave for x in self.table.ion("H", "I") if x.f > 1e-10 and x.wave < 1000]
        return min(waves, default=LYMAN_LIMIT)

    def region_flux(self, region: Region, values: Values, only: int | None = None, special: bool = True) -> np.ndarray:
        """Model flux on the pixels of a region, including its extensions.

        ``only`` restricts the calculation to one component; ``special`` switches the
        continuum and zero-level adjustments.
        """
        shift = sum(
            values.b[i] for i, c in enumerate(self.comps) if c.kind == "shift" and region.covers(c, values.z[i])
        )
        slope = sum(
            values.N[i] for i, c in enumerate(self.comps) if c.kind == "distort" and c.region in (0, region.number)
        )
        tau = np.zeros_like(region.sub) if region.preset is None else region.preset(region.sub)
        emitted = np.zeros_like(region.sub)
        for i, comp in enumerate(self.comps):
            if comp.kind != "line" or (only is not None and i != only):
                continue
            if comp.region and comp.region != region.number:
                continue
            column = self.column(values.N[i])
            unit = self.unit_tau(region, comp, column, values.z[i], values.b[i], values.x4[i], shift, slope)
            if unit is None:
                continue
            if self.emission or comp.element == "Em":
                emitted += column * unit
            else:
                tau += column * unit
        cont = region.sub_cont
        if special:
            for i, comp in enumerate(self.comps):
                if comp.kind == "cont" and region.covers(comp, values.z[i]):
                    offset = region.sub / (LYA * (1 + values.z[i])) - 1
                    cont = cont * (values.N[i] + values.b[i] * offset)
        flux = region.rebin(convolve(region.sub, cont * (np.exp(-tau) + emitted), region.resolution))
        if special:
            for i, comp in enumerate(self.comps):
                if comp.kind == "zero" and region.covers(comp, values.z[i]):
                    level = values.N[i] + values.b[i] * (region.wave / (LYA * (1 + values.z[i])) - 1)
                    flux = level * region.cont + (1 - level) * flux
        return flux

    def flux(self, values: Values) -> list[np.ndarray]:
        return [self.region_flux(region, values) for region in self.regions]

    def ticks(self, region: Region, values: Values) -> list[tuple[float, int, int]]:
        """Observed line positions as (wavelength, component number, line number)."""
        marks = []
        for i, comp in enumerate(self.comps):
            if comp.kind != "line":
                continue
            for j, line in enumerate(self.table.ion(*comp.ion), 1):
                observed = line.wave * (1 + values.z[i])
                if line.f > 1e-10 and region.contains(observed):
                    marks.append((observed, i + 1, j))
        return marks


class PresetTau:
    """Optical depth of fixed components (the ``inc`` and ``cum`` options)."""

    def __init__(self, comps: list[Component], table: AtomTable):
        self.comps = [c for c in comps if c.kind == "line" and c.ion in table]
        self.table = table

    def __call__(self, wave: np.ndarray) -> np.ndarray:
        tau = np.zeros_like(wave)
        for comp in self.comps:
            for line in self.table.ion(*comp.ion):
                observed = line.wave * (1 + comp.z)
                if line.f > 1e-10 and wave[0] <= observed <= wave[-1]:
                    tau += 10**comp.N * line_tau(wave, line, comp.z, comp.b)
        return tau


def attach_preset(region: Region, preset: PresetTau | None) -> None:
    region.preset = preset
