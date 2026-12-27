"""Spectra: FITS, UVES_popler and ASCII input, wavelength scales and error arrays."""

from __future__ import annotations

import os
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits

from .atomdata import to_float
from .constants import C_KMS
from .iraf import read_imh
from .lsf import Resolution


def air_to_vacuum(air: np.ndarray) -> np.ndarray:
    """Convert air wavelengths in Angstrom to vacuum (inverse Edlen relation)."""
    s2 = (1e4 / np.asarray(air, float)) ** 2
    n = 1 + 8.336624212083e-5 + 2.408926869968e-2 / (130.1065924522 - s2) + 1.599740894897e-4 / (38.92568793293 - s2)
    return np.where(np.asarray(air) >= 2000.0, air * n, air)


@dataclass
class Spectrum:
    """A one-dimensional spectrum on a vacuum wavelength scale.

    ``err`` is the 1-sigma error; ``rms`` is the expected pixel-to-pixel fluctuation,
    used for chi-squared. Bad pixels have a non-positive value in either.
    """

    wave: np.ndarray
    flux: np.ndarray
    err: np.ndarray
    rms: Any = None
    cont: Any = None
    filename: str = ""
    order: int = 1
    resolution: Resolution = field(default_factory=Resolution)
    has_rms: bool = False
    header: fits.Header | None = None

    def __post_init__(self) -> None:
        self.wave = np.asarray(self.wave, float)
        self.flux = np.asarray(self.flux, float)
        self.err = np.asarray(self.err, float)
        if self.rms is None:
            self.rms = self.err.copy()
        else:
            self.rms = np.asarray(self.rms, float)
        self.cont = np.ones_like(self.flux) if self.cont is None else np.asarray(self.cont, float)

    def __len__(self) -> int:
        return len(self.flux)

    @property
    def good(self) -> np.ndarray:
        return (self.err > 0) & (self.rms > 0) & np.isfinite(self.flux) & np.isfinite(self.rms)

    def copy(self) -> Spectrum:
        return Spectrum(
            self.wave.copy(),
            self.flux.copy(),
            self.err.copy(),
            self.rms.copy(),
            self.cont.copy(),
            self.filename,
            self.order,
            self.resolution,
            self.has_rms,
            self.header,
        )

    def scale_rms(self, factor: np.ndarray | float) -> None:
        """Set the expected fluctuations to ``err / factor``, keeping bad pixels flagged."""
        self.rms = np.where(self.err > 0, self.err / factor, self.err)
        self.has_rms = True


def find_file(name: str) -> Path | None:
    """Locate a spectrum, trying ``.fits`` first when the name has no match."""
    for candidate in (name, name + ".fits", name + ".fit", name + ".fits.gz", name + ".imh"):
        if Path(candidate).is_file():
            return Path(candidate)
    return None


def load_spectrum(name: str, order: int = 1, sigscale: float | None = None) -> Spectrum:
    """Read a spectrum, with its errors, continuum, wavelengths and resolution."""
    path = find_file(str(name))
    if path is None:
        raise FileNotFoundError(f"spectrum file {name!r} not found")
    if path.suffix == ".imh":
        spec = _from_image(path, *read_imh(path), order)
        spec.filename, spec.order = str(name), order
        if sigscale and not spec.has_rms:
            spec.scale_rms(sigscale)
        return spec
    with open(path, "rb") as stream:
        magic = stream.read(6)
    is_fits = magic.startswith(b"SIMPLE") or magic[:2] == b"\x1f\x8b"
    spec = _read_fits(path, order) if is_fits else _read_ascii(path)
    spec.filename, spec.order = str(name), order
    if sigscale and not spec.has_rms:
        spec.scale_rms(sigscale)
    return spec


def _read_ascii(path: Path) -> Spectrum:
    rows: list[list[float]] = []
    resolution = Resolution()
    scale_file = None
    for raw in path.read_text(errors="replace").splitlines():
        line = raw.replace(",", " ").strip()
        if not line or line[0] in "!#":
            continue
        tokens = line.split()
        key = tokens[0].upper()
        if key == "RESVEL":
            resolution = Resolution(vfwhm=to_float(tokens[1]))
        elif key == "RESFILE":
            resolution = Resolution.from_file(_companion(path, tokens[1]))
        elif key == "SCLFILE":
            scale_file = tokens[1]
        elif key[0] in "+-.0123456789":
            rows.append([to_float(t) for t in tokens[:5]])
    if not rows:
        raise ValueError(f"no data in {path}")
    ncol = min(len(row) for row in rows)
    if ncol < 2:
        raise ValueError(f"{path}: need at least wavelength and flux columns")
    data = np.array([row[:ncol] for row in rows])
    err = data[:, 2] if ncol > 2 else _default_errors(data[:, 1])
    spec = Spectrum(
        data[:, 0],
        data[:, 1],
        err,
        data[:, 4] if ncol > 4 else None,
        data[:, 3] if ncol > 3 else None,
        resolution=resolution,
        has_rms=ncol > 4,
    )
    if scale_file and not spec.has_rms:
        _apply_scale_file(spec, path, scale_file)
    return spec


def _default_errors(flux: np.ndarray) -> np.ndarray:
    return np.maximum(np.abs(flux), 0.2 * abs(float(np.nanmean(flux))))


def _companion(path: Path, name: str) -> Path:
    """Find an auxiliary file beside the data, in ``database/``, or as given."""
    for candidate in (path.parent / "database" / name, path.parent / name, Path(name)):
        if candidate.is_file():
            return candidate
    raise FileNotFoundError(f"{name} (referred to by {path}) not found")


def _apply_scale_file(spec: Spectrum, path: Path, name: str) -> None:
    table = []
    for raw in _companion(path, name).read_text().splitlines():
        tokens = raw.replace(",", " ").split()
        if len(tokens) >= 2 and tokens[0][0] not in "!#":
            table.append((to_float(tokens[0]), to_float(tokens[1])))
    waves, scales = np.array(sorted(table)).T
    spec.scale_rms(np.interp(spec.wave, waves, scales))


def _row(data: np.ndarray, order: int) -> np.ndarray:
    data = np.asarray(data, float)
    if data.ndim == 1:
        return data
    data = data.reshape(-1, data.shape[-1])
    if not 1 <= order <= len(data):
        raise ValueError(f"spectrum number {order} is outside 1-{len(data)}")
    return data[order - 1]


def _stem(path: Path) -> str:
    return re.sub(r"\.(fits?(\.gz)?|imh)$", "", str(path))


def _aux(path: Path, header: fits.Header, key: str, suffixes: tuple[str, ...], order: int):
    """Data of an associated file named by a header key or by the default suffixes."""
    candidates = []
    if header.get(key):
        name = str(header[key]).strip()
        candidates += [path.parent / name, Path(name), path.parent / (name + ".fits"), path.parent / (name + ".imh")]
    candidates += [Path(f"{_stem(path)}.{suffix}{end}") for suffix in suffixes for end in (".fits", ".imh")]
    for candidate in candidates:
        if candidate.is_file():
            raw = read_imh(candidate)[0] if candidate.suffix == ".imh" else fits.getdata(candidate)
            data = _row(raw, order)
            if candidate.name.endswith((".var.fits", ".var.imh")):
                data = np.sign(data) * np.sqrt(np.abs(data))
            return data
    return None


def _read_fits(path: Path, order: int) -> Spectrum:
    with fits.open(path) as hdus:
        if hdus[0].data is None:
            return _read_table(hdus, path)
        header = hdus[0].header
        data = np.asarray(hdus[0].data, float)
    return _from_image(path, data, header, order)


def _from_image(path: Path, data: np.ndarray, header: fits.Header, order: int) -> Spectrum:
    resolution = _header_resolution(path, header, order)
    labels = {
        str(header.get(k, "")).strip().lower(): i for i in range(9) for k in (f"ARRAY{i + 1}", f"UP_ARR{i + 1:02d}")
    }
    if data.ndim == 2 and any(label.startswith("normalized flux") for label in labels):

        def pick(prefix: str) -> np.ndarray | None:
            return next((data[i] for name, i in labels.items() if name.startswith(prefix)), None)

        flux, err = pick("normalized flux"), pick("normalized err")
        rms = next((data[i] for name, i in labels.items() if name.startswith("norm") and "fluct" in name), None)
        if flux is None or err is None:
            raise ValueError(f"{path}: normalized flux or error row missing")
        wave = _wavelengths(path, header, len(flux), 1)
        return Spectrum(wave, flux, err, rms, None, resolution=resolution, has_rms=rms is not None, header=header)
    flux = _row(data, order)
    err = _aux(path, header, "SIGFILE", ("var", "sig", "err"), order)
    if err is None:
        err = _default_errors(flux)
    rms = _aux(path, header, "RMSFILE", ("rms",), order)
    cont = None
    if str(header.get("CONTFILE", "")).strip().lower() != "unity":
        cont = _aux(path, header, "CONTFILE", ("cont",), order)
    wave = _wavelengths(path, header, len(flux), order)
    spec = Spectrum(wave, flux, err, rms, cont, resolution=resolution, has_rms=rms is not None, header=header)
    if header.get("SCLFILE") and rms is None:
        _apply_scale_file(spec, path, str(header["SCLFILE"]).strip())
    return spec


def _read_table(hdus: fits.HDUList, path: Path) -> Spectrum:
    """Binary-table spectra: an addition to the formats the original program reads."""
    table = next((h for h in hdus if isinstance(h, fits.BinTableHDU)), None)
    if table is None:
        raise ValueError(f"no spectrum found in {path}")
    names = {n.lower(): n for n in table.columns.names}

    def column(*options: str) -> np.ndarray | None:
        name = next((names[o] for o in options if o in names), None)
        return None if name is None else np.asarray(table.data[name], float).ravel()

    wave, flux = column("wavelength", "wave", "lambda", "loglam"), column("flux", "data")
    if wave is None or flux is None:
        raise ValueError(f"{path}: the table needs WAVELENGTH and FLUX columns")
    if "loglam" in names and "wavelength" not in names and "wave" not in names:
        wave = 10**wave
    err = column("error", "err", "sigma", "sig")
    rms = column("rms")
    resolution = _header_resolution(path, table.header, 1)
    return Spectrum(
        wave,
        flux,
        _default_errors(flux) if err is None else err,
        rms,
        column("continuum", "cont"),
        resolution=resolution,
        has_rms=rms is not None,
        header=table.header,
    )


def _header_resolution(path: Path, header: fits.Header, order: int) -> Resolution:
    if header.get("RESFILE"):
        return Resolution.from_file(_companion(path, str(header["RESFILE"]).strip()), row=order)
    if header.get("RESVEL"):
        return Resolution(vfwhm=float(header["RESVEL"]))
    return Resolution()


def _wavelengths(path: Path, header: fits.Header, n: int, order: int) -> np.ndarray:
    wave = _aux(path, header, "WAVFILE", ("wav",), order)
    pixel = np.arange(1, n + 1, dtype=float)
    if wave is None:
        if "GLWBASE" in header:
            wave = 10 ** (header["GLWBASE"] + header["GLWINCR"] * (pixel - 1))
        elif "WAT2_001" in header and "multispec" in str(header.get("CTYPE1", "")).lower():
            wave = _multispec(header, pixel, order)
        elif "CRVAL1" in header:
            step = header.get("CD1_1") or header.get("CDELT1")
            if not step:
                raise ValueError(f"{path}: no wavelength increment in the header")
            wave = header["CRVAL1"] + step * (pixel - header.get("CRPIX1", 1.0))
            is_log = int(header.get("DC-FLAG", 0)) == 1 or "LOG" in str(header.get("CTYPE1", "")).upper()
            wave = 10**wave if is_log else wave
            if str(header.get("CUNIT1", "")).strip().lower() == "nm":
                wave = wave * 10.0
        elif "UP_WLSRT" in header and "UP_WLEND" in header:
            wave = np.geomspace(header["UP_WLSRT"], header["UP_WLEND"], n)
        else:
            raise ValueError(f"{path}: no wavelength information found")
    if "AIR" in header:
        wave = air_to_vacuum(wave)
    if "VHELIO" in header:
        wave = wave * (1 + float(header["VHELIO"]) / C_KMS)
    return np.asarray(wave, float)


def _multispec(header: fits.Header, pixel: np.ndarray, order: int) -> np.ndarray:
    """IRAF multispec wavelengths: linear, log-linear, Chebyshev and Legendre."""
    keys = sorted(k for k in header if re.fullmatch(r"WAT2_\d+", k))
    text = "".join(str(header[k]).ljust(68) for k in keys)
    match = re.search(rf'spec{order}\s*=\s*"([^"]*)"', text)
    if not match:
        raise ValueError(f"no multispec wavelength entry for spectrum {order}")
    values = [float(t) for t in match.group(1).split()]
    dtype, start, step, zcor = int(values[2]), values[3], values[4], values[6]
    if dtype == 0:
        wave = start + step * (pixel - 1)
    elif dtype == 1:
        wave = 10 ** (start + step * (pixel - 1))
    else:
        func, nterm = int(values[11]), int(values[12])
        if func not in (1, 2):
            raise ValueError("only Chebyshev and Legendre multispec functions are supported")
        low, high = values[13:15]
        x = (2 * pixel - (high + low)) / (high - low)
        module = np.polynomial.chebyshev.chebval if func == 1 else np.polynomial.legendre.legval
        wave = values[10] + module(x, values[15 : 15 + nterm])
    return wave / (1 + zcor)


def write_ascii(
    spec: Spectrum,
    path: str | os.PathLike,
    all_columns: bool = False,
    low: float | None = None,
    high: float | None = None,
) -> None:
    """Write wavelength, data, error, continuum and (optionally) fluctuations."""
    columns = [spec.wave, spec.flux, spec.err, spec.cont] + ([spec.rms] if all_columns else [])
    keep = np.ones(len(spec), bool)
    if low is not None and high is not None:
        keep = (spec.wave >= low) & (spec.wave <= high)
    np.savetxt(path, np.column_stack(columns)[keep], fmt="%.10g")


def _wave_header(header: fits.Header, wave: np.ndarray) -> bool:
    """Store a linear or log-linear scale in the header; return False if neither fits."""
    n = len(wave)
    pixel = np.arange(n)
    for flag, scale in ((0, wave), (1, np.log10(wave))):
        step = (scale[-1] - scale[0]) / max(n - 1, 1)
        if np.max(np.abs(scale[0] + step * pixel - scale)) < 1e-3 * abs(step):
            header["CRPIX1"], header["CRVAL1"] = 1, scale[0]
            header["CD1_1"], header["CDELT1"], header["DC-FLAG"] = step, step, flag
            return True
    return False


def write_fits(spec: Spectrum, path: str | os.PathLike, what: str = "data", single: bool = False) -> Path:
    """Write one array (``data``, ``error``, ``rms``, ``cont``, ``wave``) or a ``popler`` file."""
    path = Path(path)
    if not path.name.endswith(".fits"):
        path = path.with_name(path.name + ".fits")
    if path.exists():
        raise FileExistsError(f"{path} already exists")
    header = fits.Header()
    if what == "popler":
        data = np.vstack([spec.flux / spec.cont, spec.err / spec.cont, spec.rms / spec.cont])
        labels = ("Normalized flux", "Normalized error", "Norm expected fluctuation")
        for i, label in enumerate(labels, 1):
            header[f"ARRAY{i}"] = label
            header[f"UP_ARR{i:02d}"] = label
        header["CONTFILE"] = "unity"
    else:
        data = {"data": spec.flux, "error": spec.err, "rms": spec.rms, "cont": spec.cont, "wave": spec.wave}[what]
    if what != "wave" and not _wave_header(header, spec.wave):
        wavefile = path.with_name(_stem(Path(path.name)) + ".wav.fits")
        header["WAVFILE"] = wavefile.name
        fits.PrimaryHDU(spec.wave).writeto(wavefile, overwrite=False)
    if spec.resolution.vfwhm:
        header["RESVEL"] = spec.resolution.vfwhm
    fits.PrimaryHDU(data.astype(np.float32 if single else np.float64), header).writeto(path)
    return path
