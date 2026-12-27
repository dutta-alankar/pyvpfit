"""Instrument profiles: specification, interpolation and convolution."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.signal import fftconvolve

from .atomdata import is_number, to_float
from .constants import C_KMS, FWHM_SIGMA


@dataclass
class Resolution:
    """An instrument profile.

    The default is a Gaussian whose FWHM is ``vfwhm`` (km/s) plus ``wfwhm`` (Angstrom).
    ``table`` holds (wavelength, FWHM km/s) pairs, ``poly`` the coefficients of
    FWHM(A) = a1 + a2*lambda + ..., and ``kernels`` pixel profiles by wavelength.
    """

    vfwhm: float = 0.0
    wfwhm: float = 0.0
    table: np.ndarray | None = None
    poly: list[float] | None = None
    kernels: list[tuple[float, np.ndarray]] = field(default_factory=list)
    nsub: int | None = None

    @property
    def specified(self) -> bool:
        return bool(self.vfwhm or self.wfwhm or self.table is not None or self.poly or self.kernels)

    @property
    def is_pixel(self) -> bool:
        return bool(self.kernels)

    def fwhm_velocity(self, wave):
        """Gaussian FWHM in km/s at a wavelength."""
        if self.table is not None:
            return np.interp(wave, self.table[:, 0], self.table[:, 1])
        if self.poly:
            return np.polynomial.polynomial.polyval(wave, self.poly) / wave * C_KMS
        return self.vfwhm + self.wfwhm / wave * C_KMS

    def kernel(self, wave: float) -> np.ndarray:
        """Pixel profile at ``wave``, interpolated between tabulated wavelengths."""
        waves = np.array([w for w, _ in self.kernels])
        stack = np.array([k for _, k in self.kernels])
        order = np.argsort(waves)
        waves, stack = waves[order], stack[order]
        wave = float(np.clip(wave, waves[0], waves[-1]))
        i = min(max(int(np.searchsorted(waves, wave)), 1), len(waves) - 1) if len(waves) > 1 else 0
        if i == 0:
            kernel = stack[0]
        else:
            t = (wave - waves[i - 1]) / (waves[i] - waves[i - 1])
            kernel = (1 - t) * stack[i - 1] + t * stack[i]
        return kernel / kernel.sum()

    @classmethod
    def from_options(cls, options: dict[str, str], vscale: float = 1.0) -> Resolution | None:
        """Resolution given on a region line (``vfwhm=``, ``vsig=``, ``pfinst=``...)."""
        for key, value in options.items():
            name = key.lower()
            if name == "vfwhm":
                return cls(vfwhm=to_float(value) * vscale)
            if name == "vsig":
                return cls(vfwhm=to_float(value) * FWHM_SIGMA)
            if name == "wfwhm":
                return cls(wfwhm=to_float(value))
            if name == "wsig":
                return cls(wfwhm=to_float(value) * FWHM_SIGMA)
            if name == "pfinst":
                return cls.from_file(_locate(value), pixel=True)
            if name == "wdlsf":
                return cls.from_lsf_table(_locate(value))
        return None

    @classmethod
    def from_file(cls, path: str | Path, row: int = 1, pixel: bool = False) -> Resolution:
        """Read a resolution table, FWHM polynomial or pixel profile."""
        lines = [t.replace(",", " ").split() for t in Path(path).read_text().splitlines()]
        lines = [t for t in lines if t and t[0][0] not in "!#"]
        if not lines:
            raise ValueError(f"{path} is empty")
        head = lines[0][0].lower()
        if head == "row":
            blocks: dict[int, list[float]] = {}
            for tokens in lines:
                if tokens[0].lower() == "row":
                    number = int(tokens[1])
                    blocks[number] = []
                else:
                    blocks[number].append(to_float(tokens[0]))
            return cls(poly=blocks[row])
        if head[0] in "rt" and not is_number(head):
            table = np.array([[to_float(t) for t in tokens[:2]] for tokens in lines[1:]])
            if head[0] == "r":
                table[:, 1] = C_KMS / table[:, 1]
            return cls(table=table)
        nsub = None
        weights = []
        for tokens in lines:
            if tokens[0].lower() == "nsub":
                nsub = int(tokens[1])
            else:
                weights.append([to_float(t) for t in tokens[:2]])
        if not pixel and all(len(w) == 1 for w in weights):
            return cls(poly=[w[0] for w in weights])
        data = np.array(weights)
        if len(data) % 2 == 0:
            raise ValueError(f"{path}: a pixel profile needs an odd number of points")
        if nsub is None:
            step = float(np.median(np.diff(data[:, 0])))
            nsub = max(1, int(round(1 / step)))
        return cls(kernels=[(0.0, data[:, 1])], nsub=nsub)

    @classmethod
    def from_lsf_table(cls, path: str | Path) -> Resolution:
        """Read a table of line spread functions given at several wavelengths."""
        waves: list[float] = []
        rows = []
        nsub = 1
        for raw in Path(path).read_text().splitlines():
            tokens = raw.replace(",", " ").split()
            if not tokens:
                continue
            if tokens[0] in ("!", "#", "%"):
                if not waves and all(is_number(t) for t in tokens[1:]):
                    waves = [to_float(t) for t in tokens[1:]]
            elif tokens[0].lower() == "nsub":
                nsub = int(tokens[1])
            else:
                rows.append([to_float(t) for t in tokens[1:]])
        data = np.array(rows)
        if not waves:
            name = Path(path).name.lower()
            start = 1150.0 if "g130m" in name else 1450.0 if "g160m" in name else None
            if start is None:
                raise ValueError(f"{path}: the first line must list the LSF wavelengths")
            waves = [start + 50.0 * i for i in range(data.shape[1])]
        if len(data) % 2 == 0:
            data = data[:-1] if data[-1].sum() < data[0].sum() else data[1:]
        return cls(kernels=[(w, data[:, i]) for i, w in enumerate(waves)], nsub=nsub)


def _locate(name: str) -> Path:
    for candidate in (Path(name), Path("database") / name):
        if candidate.is_file():
            return candidate
    raise FileNotFoundError(f"instrument profile {name!r} not found")


def _convolve(flux: np.ndarray, kernel: np.ndarray) -> np.ndarray:
    half = len(kernel) // 2
    padded = np.pad(flux, half, mode="edge")
    if len(kernel) > 200:
        return fftconvolve(padded, kernel, mode="valid")
    return np.convolve(padded, kernel, mode="valid")


def gaussian_kernel(sigma: float) -> np.ndarray:
    half = max(1, int(np.ceil(5 * sigma)))
    x = np.arange(-half, half + 1)
    kernel = np.exp(-0.5 * (x / sigma) ** 2)
    return kernel / kernel.sum()


def convolve(wave: np.ndarray, flux: np.ndarray, resolution: Resolution) -> np.ndarray:
    """Convolve ``flux`` with the instrument profile.

    Where the Gaussian width in pixels varies along the array, the array is split
    into pieces over which it changes by at most one per cent.
    """
    if not resolution.specified or len(flux) < 3:
        return flux
    if resolution.is_pixel:
        return _convolve(flux, resolution.kernel(0.5 * (wave[0] + wave[-1])))
    step = C_KMS * np.gradient(wave) / wave
    sigma = resolution.fwhm_velocity(wave) / FWHM_SIGMA / step
    low, high = float(sigma.min()), float(sigma.max())
    if high < 0.05:
        return flux
    if high <= 1.01 * low:
        return _convolve(flux, gaussian_kernel(float(sigma[len(sigma) // 2])))
    out = np.empty_like(flux)
    bins = np.floor(np.log(np.maximum(sigma, 1e-3)) / 0.01).astype(int)
    edges = np.concatenate([[0], np.flatnonzero(np.diff(bins)) + 1, [len(flux)]])
    for start, stop in zip(edges[:-1], edges[1:]):
        kernel = gaussian_kernel(float(sigma[start:stop].mean()))
        half = len(kernel) // 2
        lo, hi = max(0, start - half), min(len(flux), stop + half)
        out[start:stop] = _convolve(flux[lo:hi], kernel)[start - lo : stop - lo]
    return out
