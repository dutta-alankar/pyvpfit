"""Absorption-line finding and column density upper limits, as used by RDGEN."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter1d, label

from .atomdata import AtomTable, Line, ion_name
from .constants import C_KMS, THERMAL
from .lsf import Resolution, convolve
from .profiles import line_tau
from .spectrum import Spectrum
from .stats import chi2_prob


@dataclass
class Feature:
    """An absorption feature; wavelengths and equivalent widths in Angstroms."""

    mean: float
    error: float
    peak: float
    ew: float
    ew_error: float
    nsig: float
    low: float
    high: float
    fwhm: float
    dispersion: float
    skew: float
    chi2: float
    prob: float


def pixel_widths(wave: np.ndarray) -> np.ndarray:
    return np.gradient(wave)


def equivalent_width(spec: Spectrum, low: float, high: float) -> tuple[float, float, float]:
    """Flux-weighted centre, equivalent width and its error between two wavelengths."""
    first, last = (int(np.abs(spec.wave - w).argmin()) for w in (low, high))
    cut = spec.good.copy()
    cut[:first] = cut[last + 1 :] = False
    depth = 1 - spec.flux[cut] / spec.cont[cut]
    width = pixel_widths(spec.wave)[cut]
    ew = float((depth * width).sum())
    error = float(np.sqrt(((spec.err[cut] / spec.cont[cut] * width) ** 2).sum()))
    centre = float((spec.wave[cut] * depth * width).sum() / ew) if ew else 0.5 * (low + high)
    return centre, ew, error


def find_lines(
    spec: Spectrum, threshold: float = 5.0, resolution: float = 3.0, low: float | None = None, high: float | None = None
) -> list[Feature]:
    """Features whose equivalent width exceeds ``threshold`` sigma.

    Detection smooths the depth over ``resolution`` channels; each feature then extends
    to where the smoothed depth returns to the noise.
    """
    sigma = max(resolution / 2.355, 0.5)
    cont = np.where(spec.cont > 0, spec.cont, 1)
    good = spec.good
    noise = np.where(good, spec.err / cont, 0)
    depth = np.where(good, 1 - spec.flux / cont, 0)
    smooth = gaussian_filter1d(depth, sigma)
    smooth_noise = np.sqrt(gaussian_filter1d(noise**2, sigma) / (2 * np.sqrt(np.pi) * sigma)) + 1e-30
    ratio = smooth / smooth_noise
    groups, count = label(ratio > 1.0)
    width = pixel_widths(spec.wave)
    features = []
    for k in range(1, count + 1):
        index = np.flatnonzero(groups == k)
        part = slice(index[0], index[-1] + 1)
        if ratio[part].max() < 3 or index[0] <= 1 or index[-1] >= len(spec) - 2:
            continue
        wave = spec.wave[part]
        if (low and wave[0] < low) or (high and wave[-1] > high):
            continue
        centre, ew, error = equivalent_width(spec, wave[0], wave[-1])
        if ew < threshold * error:
            continue
        d, w = depth[part], width[part]
        var = float((d * w * (wave - centre) ** 2).sum() / ew)
        root = np.sqrt(max(var, 1e-12))
        skew = float((d * w * (wave - centre) ** 3).sum() / ew / root**3)
        mean_error = float(np.sqrt(((noise[part] * w * (wave - centre)) ** 2).sum()) / ew)
        k_peak = int(np.argmax(smooth[part]))
        above = np.flatnonzero(smooth[part] > 0.5 * smooth[part][k_peak])
        chi2 = float(((d[noise[part] > 0] / noise[part][noise[part] > 0]) ** 2).sum()) / len(d)
        features.append(
            Feature(
                centre,
                mean_error,
                float(wave[k_peak]),
                ew,
                error,
                ew / error,
                float(wave[0]),
                float(wave[-1]),
                float(w[above[0] : above[-1] + 1].sum()),
                float(w.mean()),
                skew,
                chi2,
                chi2_prob(chi2 * len(d), len(d)),
            )
        )
    return features


def absorption_profile(
    wave: np.ndarray,
    comps,
    table: AtomTable,
    resolution: Resolution | None,
    nsub: int = 11,
    cont: np.ndarray | None = None,
) -> np.ndarray:
    """Continuum times absorption (or plus emission) of a list of components."""
    from .model import Model, Region
    from .params import ParameterMap
    from .setupfile import Setup
    from .startfile import RegionSpec

    n = len(wave)
    ones = np.ones(n)
    setup = Setup(nsubmin=nsub, nsubmax=nsub, nchext=0, khspec=None, exactdamping=True)
    spec = Spectrum(wave, ones, ones, None, ones if cont is None else cont)
    region = Region(spec, RegionSpec("", 1, float(wave[0]), float(wave[-1])), resolution or Resolution(), setup, 1)
    region.set_sampling(nsub)
    comps = [c.copy(tN="", tz="", tb="", tx="") for c in comps]
    values = ParameterMap(comps, table, setup)
    return Model([region], comps, table, setup).region_flux(region, values.expand(values.start()))


@dataclass
class LimitOptions:
    prob: float = 0.16
    fwhm: float = 6.7
    bmin: float = 0.05
    cmin: bool = True
    xn: float = 1.0
    xb: float = 2.0
    min_total: int = 5
    min_single: int = 3
    start: float = 11.0
    steps: tuple[float, float, float] = (0.02, 0.05, 0.1)
    nsub: int = 9


@dataclass
class Limit:
    b: float
    logn: float
    chi2: float
    npix: int


class UpperLimit:
    """Largest column density of an ion compatible with the data at a given redshift.

    For each Doppler parameter the column is raised in steps. Pixels within ``xb`` b of a
    line centre where the convolved profile lies below the data plus ``xn`` sigma give a
    chi-squared; the limit is the highest column with probability above ``prob``.
    """

    def __init__(self, spec: Spectrum, lines: list[Line], z: float, options: LimitOptions):
        self.o, self.z, self.lines = options, z, []
        self.chunks: list[tuple[Line, np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = []
        for line in lines:
            centre = line.wave * (1 + z)
            cut = np.abs(spec.wave / centre - 1) * C_KMS < 60 + 6 * options.fwhm + 200
            if not cut.any() or not spec.wave[0] <= centre <= spec.wave[-1]:
                continue
            self.lines.append(line)
            err = np.where(spec.good, spec.err / spec.cont, -1.0)[cut]
            self.chunks.append(
                (line, spec.wave[cut], (spec.flux / spec.cont)[cut], err, C_KMS * (spec.wave[cut] / centre - 1))
            )
        self.used: list[int] = []

    def evaluate(self, logn: float, b: float) -> tuple[float, int]:
        """Chi-squared per pixel, and the number of pixels used."""
        chi2, count = 0.0, 0
        self.used = []
        resolution = Resolution(vfwhm=self.o.fwhm)
        for _, wave, data, err, velocity in self.chunks:
            n = self.o.nsub
            step = np.gradient(wave)
            sub = (wave[:, None] + step[:, None] * ((np.arange(n) + 0.5) / n - 0.5)).ravel()
            tau = np.sum([line_tau(sub, x, self.z, b) for x in self.lines], axis=0)
            fit = convolve(sub, np.exp(-(10**logn) * tau), resolution).reshape(-1, n).mean(axis=1)
            half = max(self.o.xb * b, 0.5 * self.o.fwhm)
            use = (np.abs(velocity) <= half) & (err > 0) & (fit < data + self.o.xn * err)
            value = np.minimum(data, 1.0) if self.o.cmin else data
            chi2 += float((((value - fit) / np.where(err > 0, err, 1))[use] ** 2).sum())
            count += int(use.sum())
            self.used.append(int(use.sum()))
        return (chi2 / count if count else 0.0), count

    def search(self, b: float) -> Limit:
        """Raise the column density until the profile is too strong for the data."""
        need = self.o.min_single if len(self.chunks) == 1 else self.o.min_total
        logn, best = self.o.start, Limit(b, self.o.start, 0.0, 0)
        while logn < 23:
            chi2, count = self.evaluate(logn, b)
            if count >= need:
                if chi2_prob(chi2 * count, count) >= self.o.prob:
                    best = Limit(b, logn, chi2, count)
                elif best.npix or chi2 > 3:
                    break
            else:
                best = Limit(b, logn, chi2, 0) if best.npix == 0 else best
            logn += self.o.steps[0 if logn < 13.4 else 1 if logn < 14.5 else 2]
        return best

    def run(self, b_values: np.ndarray) -> list[Limit]:
        return [self.search(float(max(b, self.o.bmin))) for b in b_values]


def b_range(b: float, error: float, mass_ref: float, mass: float, count: int = 5) -> np.ndarray:
    """Doppler parameters between the fully turbulent and fully thermal extremes."""
    scale = np.sqrt(mass_ref / mass)
    extremes = [max(x, 0.01) * s for x in (b - error, b + error) for s in (1.0, scale)]
    low, high = min(extremes), max(extremes)
    return np.array([low]) if high / low < 1.0001 else np.geomspace(low, high, count)


def thermal_b(bturb: float, temp: float, mass: float) -> float:
    return float(np.sqrt(bturb**2 + THERMAL * temp / mass))


def feature_table(features: list[Feature]) -> str:
    """Printed list of features."""
    lines = [
        "       line   mean   error peak(vac)    ew(A)    error    nsig      dispn   FWZI    FWHM   chi2/n   pbty"
        "    lo      hi     skew"
    ]
    for i, f in enumerate(features, 1):
        lines.append(
            f" abs{i:5d}{f.mean:10.3f}{f.error:7.3f}{f.peak:9.2f}{f.ew:10.4f}{f.ew_error:9.4f}{f.nsig:11.3E}"
            f"{f.dispersion:8.3f}{f.high - f.low:8.3f}{f.fwhm:8.3f}{f.chi2:8.1f}{f.prob:7.3f}"
            f"{f.low:9.2f}{f.high:8.2f}{f.skew:7.2f}"
        )
    return "\n".join(lines + [f"{len(features):12d}  lines found"])


def limit_line(line: Line, z: float, limit: Limit) -> str:
    name = ion_name(line.element, line.level)
    return f"  {name:<6}{z:10.6f}SZ 0.000000{limit.b:8.2f}SB   0.00          <{limit.logn:.3f}"
