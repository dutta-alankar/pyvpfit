"""Fit control: component rejection, automatic line addition, and first guesses."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np
from scipy.integrate import trapezoid
from scipy.ndimage import gaussian_filter1d

from .atomdata import AtomTable
from .constants import C_KMS, LYA, TAU0
from .fitter import FitResult, Fitter, _stop_file, resolution_pixels
from .model import Model, PresetTau, Region, attach_preset
from .params import ParameterMap
from .setupfile import Setup
from .startfile import Component


@dataclass
class FitOptions:
    """Choices made on the option line at start-up."""

    log_n: bool = True
    scale: float = 1.0
    emission: bool = False
    add: bool = False
    prob: float = 0.01
    ks: float = 1e-8
    max_reduced: float | None = None
    added_ion: tuple[str, str] | None = None
    zup: float | None = None
    ecol: tuple[float, float] | None = None
    fixb: float | None = None
    preset: list[Component] = field(default_factory=list)


def _silent(*_args) -> None:
    return None


def _to_log(value: float, options: FitOptions) -> float:
    return value if options.log_n else float(np.log10(max(value, 1.0)))


def _from_log(value: float, options: FitOptions) -> float:
    return value if options.log_n else 10.0**value


class AutoFitter:
    """Runs a complete fit of one set of regions."""

    def __init__(
        self,
        regions: list[Region],
        comps: list[Component],
        table: AtomTable,
        setup: Setup,
        options: FitOptions | None = None,
        say: Callable[[str], None] = _silent,
        report: Callable | None = None,
    ):
        self.regions, self.comps, self.table, self.setup = regions, list(comps), table, setup
        self.options = options or FitOptions()
        self.say, self.report = say, report
        self.attempt = 1
        self.dropped = 0
        preset = PresetTau(self.options.preset, table) if self.options.preset else None
        for region in regions:
            attach_preset(region, preset)

    # ---- single minimisation with rejection ----------------------------------------

    def _fitter(self, comps: list[Component]) -> Fitter:
        o = self.options
        model = Model(self.regions, comps, self.table, self.setup, o.log_n, o.scale, o.emission)
        return Fitter(model, ParameterMap(comps, self.table, self.setup, o.log_n))

    def _report(self, iteration: int, chi2: float, dof: int, comps: list[Component]) -> None:
        if self.report:
            self.report(iteration, self.attempt, chi2, dof, comps)

    def evaluate(self) -> FitResult:
        return self._fitter(self.comps).evaluate()

    def fit_once(self, comps: list[Component]) -> FitResult:
        """Fit, dropping components that become insignificant, until none do."""
        while True:
            result = self._fitter(comps).run(self._report)
            rejected = self._rejects(result.components)
            if not rejected or len(rejected) == len(comps):
                result.dropped = self.dropped
                return result
            for i in rejected:
                c = result.components[i]
                self.say(f" Dropping system {i + 1}: {c.element}{c.level} N={c.N:.3f} z={c.z:.7f} b={c.b:.3f}")
            before = len(comps)
            comps = drop_components(result.components, rejected, self.setup, self.table)
            self.dropped += before - len(comps)

    def _rejects(self, comps: list[Component]) -> list[int]:
        s = self.setup
        bad = []
        for i, c in enumerate(comps):
            if c.kind != "line" or (c.tN and c.tb and c.tz and all(f[0].isupper() for f in (c.tN, c.tb, c.tz))):
                continue
            logn = _to_log(c.N, self.options)
            if (c.b < s.bltdrop and logn < s.clogltdrop) or c.b > s.bgtdrop or logn < s.cvaldrop:
                bad.append(i)
        return bad

    # ---- automatic addition ---------------------------------------------------------

    def acceptable(self, result: FitResult) -> bool:
        o = self.options
        if o.max_reduced is not None:
            return result.reduced <= o.max_reduced
        return result.prob >= o.prob and result.ks_prob >= o.ks

    def run(self) -> FitResult:
        """The full procedure: guess if needed, fit, add components, then prune."""
        if not any(c.kind == "line" for c in self.comps):
            self.comps = guess_components(self.regions[-1], self.table, self.setup, self.options) + self.comps
            self.say(f" {len(self.comps)} features found")
            if not self.comps:
                raise ValueError("no features found in the fitting regions")
        best = self.fit_once(self.comps)
        if self.options.add:
            best = self._add_loop(best)
        if self.options.ecol:
            best = self._prune(best)
        return best

    def _measure(self, result: FitResult) -> float:
        return result.aicc if self.setup.akaike else result.reduced

    def _add_loop(self, best: FitResult) -> FitResult:
        weak_run = 0
        failures = 0
        while self.attempt < self.setup.maxadrem and (self.setup.akaike or not self.acceptable(best)):
            if _stop_file("stopit"):
                self.say(" stopit: no more components will be added")
                break
            comps, label = self._extended(best, weak_run, failures)
            if comps is None:
                break
            self.attempt += 1
            self.say(f" Adding {label}")
            trial = self.fit_once(comps)
            if self._measure(trial) >= self._measure(best) or trial.chi2 >= best.chi2:
                failures += 1
                if failures > 1:
                    self.say(" Fit not improved by adding components: previous fit kept")
                    break
                continue
            failures = 0
            added = trial.components[-1]
            limits = self.setup.adcontf
            weak = bool(
                limits
                and len(limits) >= 4
                and added.kind == "line"
                and added.b < limits[2]
                and _to_log(added.N, self.options) < limits[3]
            )
            weak_run = weak_run + 1 if weak else 0
            best = trial
        best.dropped = self.dropped
        return best

    def _extended(self, result: FitResult, weak_run: int, skip: int):
        """The component list with one more entry, and a description of it."""
        order = sorted(
            range(len(self.regions)),
            key=lambda i: (result.regions[i].prob_high, -result.regions[i].chi2 / max(1, result.regions[i].npix)),
        )
        index = order[0]
        region, stats = self.regions[index], result.regions[index]
        comps = [c.copy() for c in result.components]
        values = result.values
        flag = self.setup.setspecchar + "Z"
        zref = region.centre / LYA - 1
        zero, cont = self.setup.adzerof, self.setup.adcontf
        has = {c.kind for i, c in enumerate(comps) if region.covers(c, values.z[i])}
        if zero and "zero" not in has and result.reduced < zero[0]:
            low = np.count_nonzero(stats.fit[region.fit] < zero[1] * region.cont[region.fit])
            if low >= zero[2]:
                entry = Component("__", "", 0.0, zref, 0.0, tz=flag, tb=self.setup.setspecchar + "B", region=index + 1)
                return comps + [entry], f"zero level adjustment to region {index + 1}"
        if cont and "cont" not in has and (result.reduced < cont[0] or (len(cont) > 1 and weak_run >= cont[1])):
            entry = Component("<>", "", 1.0, zref, 0.0, tz=flag, region=index + 1)
            return comps + [entry], f"continuum adjustment to region {index + 1}"
        for index in order:
            extended = self._add_line(result, index, comps, skip)
            if extended is not None:
                return extended
        return None, ""

    def _add_line(self, result: FitResult, index: int, comps: list[Component], skip: int):
        region, stats, o = self.regions[index], result.regions[index], self.options
        residual = np.where(region.good, (stats.fit - region.data) / np.where(region.good, region.rms, 1), 0.0)
        width = max(resolution_pixels(region), 0.7)
        # matched-filter significance of extra absorption (+) or excess fitted absorption (-)
        norm = np.sqrt(
            gaussian_filter1d(np.eye(1, 201, 100).ravel(), width).dot(
                gaussian_filter1d(np.eye(1, 201, 100).ravel(), width)
            )
        )
        significance = np.where(region.fit, gaussian_filter1d(residual, width) / norm, 0.0)
        for _ in range(skip):
            k = int(np.argmax(np.abs(significance)))
            significance[max(0, k - int(2 * width)) : k + int(2 * width) + 1] = 0.0
        up, down = int(np.argmax(significance)), int(np.argmin(significance))
        marks = result.model.ticks(region, result.values)
        # split a line only where the fit is too deep by at least absigp sigma
        too_deep = -significance[down]
        if marks and too_deep > max(self.setup.adsplit * max(significance[up], 1.0), self.setup.absigp):
            return self._split(result, region, comps, marks, region.wave[down])
        if significance[up] <= 0:
            return None
        wave = float(region.wave[up])
        element, level, rest, f = self._added_ion(wave, marks, result.components)
        depth = np.clip((stats.fit[up] - region.data[up]) / max(region.cont[up], 1e-30), 0.02, 0.9)
        tau = -np.log(1 - depth)
        fwhm = max(float(region.resolution.fwhm_velocity(wave)) if not region.resolution.is_pixel else 10.0, 3.0)
        low, high = self.setup.b_limits(element, level)
        b = o.fixb or float(np.clip(1.2 * fwhm, low * 1.5, high * 0.7))
        logn = float(np.log10(tau * b * max(1.0, (fwhm / 1.665 / b)) / (TAU0 * f * rest)))
        new = Component(element, level, _from_log(logn, o), wave / rest - 1, b)
        if o.fixb:
            new.tb = self.setup.setspecchar + "B"
        return comps + self._linked(new, len(comps)), f"{element}{level} at z={new.z:.6f} to region {index + 1}"

    def _added_ion(self, wave: float, marks, comps: list[Component]) -> tuple[str, str, float, float]:
        o = self.options
        lya = self.table.nearest("H", "I", LYA) if ("H", "I") in self.table else self.table.lines[0]
        if o.zup is not None and wave / lya.wave - 1 < o.zup:
            return "H", "I", lya.wave, lya.f
        if o.added_ion:
            line = self.table.nearest(*o.added_ion, LYA)
        elif marks:
            _, i, j = min(marks, key=lambda m: abs(m[0] - wave))
            ion = comps[i - 1].ion
            line = lya if ion == ("H", "I") else self.table.ion(*ion)[j - 1]
        else:
            element, level, guess = self.setup.guessline
            line = self.table.nearest(element, level, guess)
        return line.element, line.level, line.wave, line.f

    def _split(self, result: FitResult, region: Region, comps: list[Component], marks, wave: float):
        """Replace the line nearest ``wave`` by two, for fits that are too deep."""
        _, i, _ = min(marks, key=lambda m: abs(m[0] - wave))
        old = comps[i - 1]
        offset = 0.5 * old.b / C_KMS * (1 + old.z)
        logn = _to_log(old.N, self.options) - 0.301
        low = self.setup.b_limits(*old.ion)[0]
        first = old.copy(N=_from_log(logn, self.options), z=old.z - offset, b=max(0.7 * old.b, low))
        second = Component(old.element, old.level, first.N, old.z + offset, first.b)
        comps = comps[: i - 1] + [first] + comps[i:] + [second]
        return comps, f"component by splitting {old.element}{old.level} at z={old.z:.6f}"

    def _linked(self, new: Component, count: int) -> list[Component]:
        """Add the cross-linked partner of a new line, if one is configured."""
        for ion1, n1, ion2, n2 in self.setup.xlinks:
            if new.ion not in (ion1, ion2):
                continue
            other, offset = (ion2, n2 - n1) if new.ion == ion1 else (ion1, n1 - n2)
            code = chr(97 + (count // 26) % 26) + chr(97 + count % 26)
            new.tz, new.tb = code, code
            logn = _to_log(new.N, self.options) + offset
            partner = Component(*other, _from_log(logn, self.options), new.z, new.b, tz=code.upper(), tb=code.upper())
            if self.setup.turbulent:
                new.temp = partner.temp = 1.0
            else:
                partner.b = new.b * np.sqrt(self.table.mass(new.element) / self.table.mass(other[0]))
            return [new, partner]
        return [new]

    def _prune(self, best: FitResult) -> FitResult:
        """The ``ecol`` option: try removing weak, poorly determined lines."""
        assert self.options.ecol is not None
        limit, error = self.options.ecol
        good = self.acceptable(best)
        kept: set[tuple[str, str, float]] = set()
        while True:
            weak = []
            for i, c in enumerate(best.components):
                logn = _to_log(c.N, self.options)
                elog = c.eN if self.options.log_n else c.eN / max(c.N, 1.0) / np.log(10)
                if c.kind == "line" and logn < limit and elog > error and (*c.ion, round(c.z, 6)) not in kept:
                    weak.append((elog, i))
            if not weak or len(best.components) < 2:
                return best
            worst = max(weak)[1]
            self.attempt += 1
            c = best.components[worst]
            self.say(f" Trying without {c.element}{c.level} at z={c.z:.6f}")
            dropped = self.dropped
            trial = self.fit_once(drop_components(best.components, [worst], self.setup, self.table))
            if self.acceptable(trial) or (not good and trial.reduced <= best.reduced):
                self.dropped += 1
                trial.dropped = self.dropped
                best = trial
            else:
                self.dropped = dropped
                kept.add((*c.ion, round(c.z, 6)))


def drop_components(comps: list[Component], rejected: list[int], setup: Setup, table: AtomTable) -> list[Component]:
    """Remove components and repair the tie flags of those that remain."""
    gone = set(rejected)
    linked = setup.dropmode == 2 or setup.nofix
    if linked:
        for i in rejected:
            flag = comps[i].tz
            if flag and (setup.dropmode == 2 or flag[0].islower()):
                gone |= {j for j, c in enumerate(comps) if c.tz.lower() == flag.lower() and c.kind == "line"}
    if len(gone) == len(comps):
        gone = set(rejected)
    kept = [c.copy() for i, c in enumerate(comps) if i not in gone]
    originally = {a: {getattr(c, a) for c in comps} for a in ("tz", "tb", "tN", "tx")}
    for attr in ("tz", "tb", "tN", "tx"):
        lost = {f for f in originally[attr] if f and f[0].islower()}
        for flag in lost:
            members = [c for c in kept if getattr(c, attr).lower() == flag]
            refs = [c for c in members if getattr(c, attr) == flag]
            if attr == "tN" and flag[0] > setup.lastchtied:
                if len(members) == 1:
                    setattr(members[0], attr, "")
                continue
            if len(members) == 1:
                setattr(members[0], attr, "")
            elif members and not refs:
                setattr(members[0], attr, flag)
            if attr == "tb" and flag[0] > setup.lastchtied and len(members) > 1:
                masses = {table.mass(c.element) for c in members if c.tb == flag}
                other = [c for c in members if c.tb != flag and table.mass(c.element) not in masses]
                if len(masses) == 1 and other:
                    other[0].tb = flag
    return kept


def guess_components(region: Region, table: AtomTable, setup: Setup, options: FitOptions) -> list[Component]:
    """Crude first guesses: one line per distinct minimum of the smoothed data."""
    element, level, near = setup.guessline
    line = table.nearest(element, level, near)
    width = max(resolution_pixels(region), 0.7)
    good = region.good
    ratio = np.where(good, region.data / np.where(region.cont > 0, region.cont, 1), np.nan)
    ratio = np.interp(np.arange(len(ratio)), np.flatnonzero(good), ratio[good])
    noise = np.where(good, region.rms / np.where(region.cont > 0, region.cont, 1), 1e3)
    smooth = gaussian_filter1d(ratio, width)
    sigma = noise / np.sqrt(2 * np.sqrt(np.pi) * width)
    tau = -np.log(np.clip(smooth, np.maximum(sigma, 1e-3), 1.0))
    velocity = C_KMS * np.log(region.wave / region.wave[0])
    comps = []
    significant = (1 - smooth > 4 * sigma) & region.fit
    inner = np.flatnonzero((tau[1:-1] >= tau[:-2]) & (tau[1:-1] > tau[2:]) & significant[1:-1]) + 1
    peaks: list[int] = []
    for k in inner.tolist():
        if peaks:
            valley = smooth[peaks[-1] : k + 1].max()
            if valley - max(smooth[k], smooth[peaks[-1]]) < 3 * sigma[k]:
                if smooth[k] < smooth[peaks[-1]]:
                    peaks[-1] = k
                continue
        peaks.append(k)
    low, high = setup.b_limits(element, level)
    fwhm = 0.0 if region.resolution.is_pixel else float(region.resolution.fwhm_velocity(region.centre))
    bounds = [0] + [a + int(np.argmin(tau[a : b + 1])) for a, b in zip(peaks, peaks[1:])] + [len(tau) - 1]
    for k, left, right in zip(peaks, bounds, bounds[1:]):
        part = slice(left, right + 1)
        area = float(trapezoid(tau[part], velocity[part]))
        b = np.sqrt(max((area / (tau[k] * np.sqrt(np.pi))) ** 2 - 2 * (fwhm / 1.665) ** 2, 4.0))
        b = float(np.clip(b, max(low, 1.0), 0.8 * high))
        logn = float(np.log10(max(area, 1e-6) / (np.sqrt(np.pi) * TAU0 * line.f * line.wave)))
        if logn >= setup.colglo:
            comps.append(Component(element, level, _from_log(logn, options), float(region.wave[k]) / line.wave - 1, b))
    return comps
