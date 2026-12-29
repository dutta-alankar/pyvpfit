"""The ``pyrdgen`` program: spectrum handling, display and set-up for pyvpfit."""

from __future__ import annotations

import os
import shlex
import sys
import time
from collections.abc import Callable, Sequence
from pathlib import Path

import numpy as np

from . import __version__, absorption
from .atomdata import AtomTable, Line, ion_name, is_number, pop_ion, to_float
from .cli import EndOfInput, ask
from .constants import C_KMS
from .cursor import Cursor, read_line_list, stack_velocity
from .lsf import Resolution, convolve
from .plotting import PlotState, Plotter
from .setupfile import Setup
from .spectrum import Spectrum, load_spectrum, write_ascii, write_fits
from .startfile import Component, parse_component13, read_components, read_start

BAD = -1e15

COMMANDS = {
    "ab": "find absorption lines (p1: output file, default fort.9)",
    "ad": "linearize and add the current spectrum to the running sum (weight 1/err^2)",
    "at": "change atomic data file (p2 'short': stop at the supplementary section)",
    "bb": "black-body spectrum of given magnitude (bands U to K), in mJy or flam",
    "bd": "flag channels p1 to p2 as bad, and interpolate the data across them",
    "bl": "Doppler parameter limits (p1 p2)",
    "ct": "text to append to region lines",
    "cy": "copy arrays (from, to); also cp",
    "da": "data to ASCII file (default fort.16)",
    "db": "replace bad data by the last good value",
    "dc": "divide data by continuum, or by p1 (default 0.002) where it is lower",
    "de": "data = exp(-continuum)",
    "dm": "data arithmetic",
    "dx": "multiply data, error, continuum by p1",
    "d+": "add a constant to data and continuum",
    "ec": "set error to a constant",
    "el": "error = max(sqrt(data), p1*continuum)",
    "em": "multiply error by p1+p2*wavelength and rms by p3+p4*wavelength (p5 p6: range)",
    "ew": "equivalent width between wavelengths p1 and p2",
    "fq": "list data files (p1: extension)",
    "gm": "list metal lines of the systems in a file, and write plot commands to tempmet.junk",
    "gp": "generate Voigt profiles in continuum",
    "hd": "correct data for dust using a Balmer or Paschen ratio",
    "he": "list commands (he all for every one)",
    "ie": "interpolate the error array over zero or bad values",
    "le": "set data length",
    "mc": "multiply data by continuum",
    "me": "modify error arrays (raise errors near zero flux)",
    "mf": "running median of data to continuum (p1: pixels, p2: quantile [0.5])",
    "mu": "run a command template on each file in a list",
    "no": "add noise",
    "pc": "close the plot (p1 p2: nx ny)",
    "pf": "add a line list for velocity plots (0: enter lines)",
    "pg": "plot with cursor control",
    "pl": "plot (same as sp)",
    "pp": "plot presets: f file, s file, z redshift",
    "pw": "print wavelengths",
    "qu": "quit (also ex, lo)",
    "rc": "recall stored data",
    "rd": "read a spectrum (p2: order)",
    "re": "reset resolution (p1: file, or a value in km/s)",
    "rs": "re-read the setup file",
    "rx": "multiply rms by p1",
    "se": "set error and rms",
    "sm": "boxcar smooth the data (p1 pixels, rounded up to odd)",
    "st": "store data",
    "sw": "swap with stored data",
    "sz": "stack data at the redshifts in a file",
    "te": "flag data with error above p1 as bad",
    "tf": "mean transmitted flux in the regions of a file (p2 p3: range), and tick marks",
    "tm": "mean of 1-data/continuum between p1 and p2",
    "tp": "stacked velocity plot (p1: list, p2: redshift)",
    "uc": "column density upper limit",
    "ul": "pixels per line used by the last upper limit",
    "un": "unit continuum",
    "vw": "velocities to wavelengths",
    "wa": "reset wavelength coefficients",
    "wl": "new linear wavelength array (base, increment, length, log)",
    "wr": "write FITS (p2: UV, er, rm, co, wa)",
    "wt": "write ASCII (p2: a for rms as well)",
    "ww": "write wavelengths to FITS",
    "wx": "multiply wavelengths by p1",
    "zr": "to rest wavelengths (p1: redshift, p2: n save, b use saved)",
    "zt": "search for lines at a common redshift; data become mean depth against redshift",
    "<": "take commands from a file",
}
ALIASES = {"rea": "rd", "plo": "pg", "cur": "pg", "voi": "gp", "gen": "gp", "abs": "ab", "fit": "fq", "exp": "qu"}
SHORT = ("rd", "pg", "gp", "un", "qu", "pf", "wr", "wt")

CY_HELP = """  Enter two letter code in order (from)(to)
  data=d or w, error=e, rms=r, continuum=c, summed=s, summed error=t, wavelength=l
  e.g. cw continuum to data (error set to zero); wc data to continuum
  ws, sw also copy errors: add n (wsn, swn) not to; sw+ sw- add or subtract
  ew error to data; we data to error; er error to rms; re rms to error
  res swap rms and error; fe continuum to error and unit continuum; ec error to continuum"""
DM_HELP = " Options are\n d=d-c d=d+c d=d*c d=c-d d=e/c d=r/c d=d-e d=d*w d=d/w c=c*n c=c+n (w wavelength, n a number)"
GP_HELP = """ Control characters:
 c - continuum adjustments only    d - all but continuum adjustments    e - emission lines
 i - ignore special entries        l - Ly-a only     m - metals only     n - no metals
 s - single ion (prompts)          z - redshift range applies to everything"""
ME_TEXT = """ Modify error & expected fluctuations:
 multiply by f=[a+B*(1.0-data/con)**s]**(1.0/t), B=b+c*log10(lambda)+d*log10(lambda)**2
 Enter s,t,a,b,c,d [4 4 1 15 0 0]; q for no change
 append z to give b as the zero level factor; any other letter otherwise;
 then a wavelength range if wanted"""

#: Case B intrinsic ratios to H-beta, with rest wavelengths in microns
CASE_B = {"Ha": (0.6563, 2.86), "Pa": (1.8751, 0.332)}
#: Photometric bands: effective wavelength (A) and zero-magnitude f_lambda (erg/s/cm2/A)
#: Photometric bands: central wavelength (microns) and flux density of magnitude zero (Jy)
BANDS = {
    "U": (0.36, 1810.0),
    "B": (0.44, 4260.0),
    "V": (0.55, 3640.0),
    "R": (0.64, 3080.0),
    "I": (0.79, 2550.0),
    "J": (1.20, 1640.0),
    "H": (1.64, 1030.0),
    "K": (2.20, 650.0),
}


def running_quantile(values: np.ndarray, half: int, fraction: float) -> np.ndarray:
    """Quantile in a window of ``half`` pixels either side, shrinking to 5 and 3 pixels at the ends."""
    n = len(values)
    out = np.empty(n)
    half = min(half, (n - 1) // 2)

    def rank(size: int) -> int:
        return min(max(int(fraction * size + 0.5) - 1, 0), size - 1) if fraction != 0.5 else size // 2

    if half < 1:
        return values.copy()
    windows = np.lib.stride_tricks.sliding_window_view(values, 2 * half + 1)
    out[half : n - half] = np.partition(windows, rank(2 * half + 1), axis=1)[:, rank(2 * half + 1)]
    for i in [*range(half), *range(n - half, n)]:
        edge = min(i, n - 1 - i)
        reach = max(edge, 1) if edge != 1 else min(half, 2)
        middle = i if edge > 1 else (reach if i < n / 2 else n - 1 - reach)
        out[i] = np.sort(values[max(0, middle - reach) : middle + reach + 1])[rank(2 * reach + 1)]
    return out


def extinction_curve(microns: np.ndarray) -> np.ndarray:
    """A(lambda)/A(V) from Cardelli, Clayton & Mathis (1989) for R_V = 3.1."""
    x = 1 / np.asarray(microns, float)
    rv = 3.1
    a, b = np.zeros_like(x), np.zeros_like(x)
    ir = x < 1.1
    a[ir], b[ir] = 0.574 * x[ir] ** 1.61, -0.527 * x[ir] ** 1.61
    op = (x >= 1.1) & (x < 3.3)
    y = x[op] - 1.82
    a[op] = np.polyval([0.32999, -0.77530, 0.01979, 0.72085, -0.02427, -0.50447, 0.17699, 1.0], y)
    b[op] = np.polyval([-2.09002, 5.30260, -0.62251, -5.38434, 1.07233, 2.28305, 1.41338, 0.0], y)
    uv = x >= 3.3
    v = np.minimum(x[uv], 10.0)
    fa = np.where(v > 5.9, -0.04473 * (v - 5.9) ** 2 - 0.009779 * (v - 5.9) ** 3, 0)
    fb = np.where(v > 5.9, 0.2130 * (v - 5.9) ** 2 + 0.1207 * (v - 5.9) ** 3, 0)
    a[uv] = 1.752 - 0.316 * v - 0.104 / ((v - 4.67) ** 2 + 0.341) + fa
    b[uv] = -3.090 + 1.825 * v + 1.206 / ((v - 4.62) ** 2 + 0.263) + fb
    return a + b / rv


class Rdgen:
    """Interpreter for RDGEN commands. ``execute`` runs one command line."""

    def __init__(
        self,
        table: AtomTable | None = None,
        setup: Setup | None = None,
        prompt: Callable[[str], str] = ask,
        out: Callable[[str], None] = print,
    ):
        self.table = table or AtomTable.load()
        self.setup = setup or Setup.load()
        self.prompt, self.out = prompt, out
        self.spec: Spectrum | None = None
        self.stored: Spectrum | None = None
        self.summed: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None
        self.saved_wave: np.ndarray | None = None
        self.lists: list[tuple[str, list[Line]]] = []
        self.comps: list[Component] = []
        self.limit: absorption.UpperLimit | None = None
        self.limit_best: absorption.Limit | None = None
        self.region_text = ""
        self.record: str | None = None
        self.zref: float | None = None
        self.state = PlotState()
        self.plotter = Plotter()
        self.running = True
        self.b_limits = (0.0, np.inf)
        self.state.presets(self.setup.plot_commands, os.environ.get("VPFPLOTS"))

    @property
    def data(self) -> Spectrum:
        if self.spec is None:
            raise ValueError("no data: use rd to read a spectrum")
        return self.spec

    def execute(self, raw: str) -> None:
        """Run one command line, reporting problems without stopping."""
        try:
            tokens = shlex.split(raw)
        except ValueError:
            tokens = raw.split()
        if not tokens or tokens[0][0] in "!#":
            return
        word = tokens[0].lower()
        key = ALIASES.get(word[:3], word[:2])
        key = {"cp": "cy", "sp": "pl", "ex": "qu", "lo": "qu"}.get(key, key)
        if word.startswith("?"):
            key = "he"
        if word.startswith("<"):
            key, tokens = "<", ["<"] + ([word[1:]] if len(word) > 1 else []) + tokens[1:]
        method = getattr(self, "do_" + {"<": "redirect", "d+": "dplus"}.get(key, key), None)
        if method is None:
            self.out(f"{raw.strip()}  Not recognized")
            return
        try:
            method([t for a in tokens[1:] for t in a.split(",") if t] if key not in ("ct", "pf", "mu") else tokens[1:])
        except EndOfInput:
            raise
        except (ValueError, KeyError, OSError, IndexError) as err:
            self.out(f" {key}: {err}")

    # ---- general --------------------------------------------------------------------

    def do_he(self, args) -> None:
        names = sorted(COMMANDS) if args and args[0].startswith("a") else SHORT
        self.out(
            "\n".join(f" {k}  {COMMANDS[k]}" for k in names)
            + ("" if len(names) > 9 else '\n "he all" prints a full list')
        )

    def do_qu(self, _args) -> None:
        self.running = False

    def do_redirect(self, args) -> None:
        for raw in Path(args[0]).read_text().splitlines():
            if self.running:
                self.execute(raw)

    def do_fq(self, args) -> None:
        files = sorted(Path().glob(f"*.{args[0] if args else 'fits'}"))
        self.out("\n".join(f" {f}" for f in files) or " no files")

    def do_mu(self, args) -> None:
        """Run a command file for each name in a list, replacing ``*`` by the name."""
        names = args[0] if args else self.prompt("File name list?")
        template = args[1] if len(args) > 1 else self.prompt("Command template file?")
        commands = Path(template).read_text().splitlines()
        for name in Path(names).read_text().split():
            for raw in commands:
                self.execute(raw.replace("*", name))

    def do_at(self, args) -> None:
        if not args:
            args = self.prompt("  Atomic data filename").split()
        self.table = AtomTable.load(args[0], short=len(args) > 1 and args[1].startswith("sh"))
        self.out(f" Using data from : {self.table.source}")

    def do_rs(self, args) -> None:
        self.setup = Setup.load(args[0] if args else None)

    def do_bl(self, args) -> None:
        self.b_limits = (to_float(args[0]), to_float(args[1])) if len(args) > 1 else (0.1, 1e4)
        self.out(f" Limits set to {self.b_limits[0]:g}<b<{self.b_limits[1]:g}")

    def do_ct(self, args) -> None:
        self.region_text = " ".join(args)

    # ---- input and output -----------------------------------------------------------

    def do_rd(self, args) -> None:
        name = args or self.prompt(" Filename for data, order number?").replace(",", " ").split()
        spec = load_spectrum(name[0], int(to_float(name[1])) if len(name) > 1 else 1)
        if self.spec is not None:
            self.state.low = self.state.high = None
        self.spec = spec
        if spec.resolution.vfwhm:
            self.out(f" Resolution {spec.resolution.vfwhm:10.4f}  km/s")
        self.out(f"{len(spec):12d}  data values")

    def do_wr(self, args) -> None:
        name = args[0] if args else self.prompt(" Filename?")
        what = args[1][:2].lower() if len(args) > 1 else "da"
        kind = {"uv": "popler", "er": "error", "si": "error", "rm": "rms", "fl": "rms", "co": "cont", "wa": "wave"}
        path = write_fits(self.data, name, kind.get(what, "data"), single=what == "re")
        self.out(f" Wrote {path}")

    def do_ww(self, args) -> None:
        self.do_wr([args[0] if args else self.prompt(" Filename?"), "wave"])

    def do_wt(self, args, default: str | None = None) -> None:
        name = args[0] if args else default or self.prompt(" Filename?")
        limits = [to_float(a) for a in args[1:] if is_number(a)] + [None, None]
        write_ascii(self.data, name, any(a[0].lower() == "a" for a in args[1:]), limits[0], limits[1])
        self.out(f" Wrote {name}")

    def do_da(self, args) -> None:
        self.do_wt(args, "fort.16")

    def do_re(self, args) -> None:
        if args and is_number(args[0]):
            self.data.resolution = Resolution(vfwhm=to_float(args[0]))
        else:
            self.data.resolution = Resolution.from_file(args[0]) if args else Resolution()

    # ---- moving data ----------------------------------------------------------------

    def do_cy(self, args) -> None:
        if not args:
            self.out("  Copy data array\n" + CY_HELP)
        code = (args[0] if args else self.prompt("")).lower()
        if code.startswith("he"):
            self.out(CY_HELP)
            code = self.prompt("").lower()
        s = self.data
        code = "".join("w" if c == "d" and i < 2 else c for i, c in enumerate(code))
        if code == "res":
            s.err, s.rms = s.rms, s.err
            return
        if code == "fe":
            s.err, s.cont = s.cont.copy(), np.ones_like(s.flux)
            return
        source, target, extra = code[0], code[1:2], code[2:3]
        if "s" in (source, target) or "t" in (source, target):
            self._copy_sum(source, target, extra)
            return
        arrays = {"w": s.flux, "e": s.err, "r": s.rms, "c": s.cont, "l": s.wave}
        names = {"w": "flux", "e": "err", "r": "rms", "c": "cont", "l": "wave"}
        if source not in arrays or target not in names:
            raise ValueError("bad character")
        setattr(s, names[target], arrays[source].copy())
        if source == "c" and target == "w":
            s.err = np.zeros_like(s.err)
            self.out("  Continuum to workspace\n  error set to zero")

    def _copy_sum(self, source: str, target: str, extra: str) -> None:
        s = self.data
        if target == "s" and source == "w":
            old = self.summed[2] if self.summed and extra == "n" else s.err.copy()
            self.summed = (s.wave.copy(), s.flux.copy(), old)
            return
        if self.summed is None:
            raise ValueError("nothing in the summed array")
        wave, total, error = self.summed
        if source == "s" and target == "w":
            if extra in ("+", "-"):
                s.flux = s.flux + (1 if extra == "+" else -1) * np.interp(s.wave, wave, total)
            elif extra == "n" and len(total) == len(s):
                s.flux = total.copy()
            else:
                resolution, name = s.resolution, s.filename
                self.spec = Spectrum(wave.copy(), total.copy(), error.copy(), filename=name, resolution=resolution)
        elif source == "t" and target in "we":
            setattr(s, "flux" if target == "w" else "err", error.copy())
        else:
            raise ValueError("bad character")

    def do_st(self, _args) -> None:
        self.stored = self.data.copy()

    def do_rc(self, _args) -> None:
        if self.stored is None:
            raise ValueError("nothing stored")
        self.spec = self.stored.copy()

    def do_sw(self, _args) -> None:
        self.stored, self.spec = self.data, self.stored or self.data.copy()

    def do_ad(self, _args) -> None:
        """Add to the sum on a linear wavelength grid with inverse variance weights."""
        s = self.data
        if self.summed is None:
            reply = [
                to_float(t) for t in self.prompt(" base, increment, length? [data range]").replace(",", " ").split()
            ]
            if len(reply) < 3:
                step = float(np.median(np.diff(s.wave)))
                reply = [float(s.wave[0]), step, int((s.wave[-1] - s.wave[0]) / step) + 1]
            grid = reply[0] + reply[1] * np.arange(int(reply[2]))
            self.summed = (grid, np.zeros_like(grid), np.zeros_like(grid))
        grid, total, error = self.summed
        flux, sigma = resample(s, grid)
        old = np.divide(1.0, error**2, out=np.zeros_like(error), where=error > 0)
        new = np.divide(1.0, sigma**2, out=np.zeros_like(sigma), where=sigma > 0)
        weight = old + new
        safe = np.where(weight > 0, weight, 1)
        self.summed = (grid, (old * total + new * flux) / safe, np.where(weight > 0, 1 / np.sqrt(safe), BAD))

    # ---- arithmetic -----------------------------------------------------------------

    def _scale(self, factor, arrays=("flux", "err", "rms", "cont")) -> None:
        s = self.data
        for name in arrays:
            value = getattr(s, name)
            setattr(
                s, name, np.where(value <= BAD / 2, value, value * factor) if name in ("err", "rms") else value * factor
            )

    def do_dx(self, args) -> None:
        self._scale(to_float(args[0]))

    def do_dplus(self, args) -> None:
        self.data.flux = self.data.flux + to_float(args[0])
        self.data.cont = self.data.cont + to_float(args[0])

    def do_un(self, _args) -> None:
        self.data.cont = np.ones_like(self.data.flux)

    def do_dc(self, args) -> None:
        """Divide by the continuum, or by the threshold (default 0.002) where the continuum is lower."""
        s, low = self.data, to_float(args[0]) if args else 0.0
        low = low if low > 0 else 0.002
        divisor = np.maximum(s.cont, low)
        ok = s.cont > low
        s.flux = s.flux / divisor
        for name in ("err", "rms"):
            value = getattr(s, name)
            setattr(s, name, np.where(ok, np.where(value > 0, value / divisor, value), BAD))
        s.cont = np.ones_like(s.flux)

    def do_mc(self, _args) -> None:
        """Multiply the data by the continuum; as in RDGEN the errors stay as they are."""
        self.data.flux = self.data.flux * self.data.cont

    def do_de(self, _args) -> None:
        self.data.flux = np.exp(-self.data.cont)
        self.out(" data array = exp(-continuum)")

    def do_dm(self, args) -> None:
        if not args:
            self.out(DM_HELP)
        text = ("".join(args) or self.prompt("")).lower().replace(" ", "")
        if not text:
            return
        s = self.data
        safe = np.where(s.cont != 0, s.cont, 1)
        options: dict[str, Callable] = {
            "d=d-c": lambda: s.flux - s.cont,
            "d=d+c": lambda: s.flux + s.cont,
            "d=c-d": lambda: s.cont - s.flux,
            "d=e/c": lambda: s.err / safe,
            "d=r/c": lambda: s.rms / safe,
            "d=d-e": lambda: s.flux - s.err,
            "d=d*w": lambda: s.flux * s.wave,
            "d=d/w": lambda: s.flux / s.wave,
        }
        if text == "d=d*c":
            self._scale(s.cont.copy(), ("flux", "err", "rms"))
        elif text in options:
            s.flux = options[text]()
        elif text[:4] in ("c=c*", "c=c+") and is_number(text[4:]):
            number = to_float(text[4:])
            s.cont = s.cont * number if text[3] == "*" else s.cont + number
        else:
            raise ValueError(f"unknown operation {text}")

    def do_sm(self, args) -> None:
        """Boxcar smoothing of the data; as in RDGEN the error arrays are not changed."""
        width = (int(to_float(args[0])) if args else 3) // 2 * 2 + 1  # even widths are rounded up
        s = self.data
        good = s.good.astype(float)

        def total(values: np.ndarray) -> np.ndarray:
            return np.convolve(values, np.ones(width))[width // 2 : width // 2 + len(values)]

        s.flux = total(s.flux * good) / np.maximum(total(good), 1e-30)
        self.out(f" Boxcar smoothing: {width:11d}  pixels")

    def do_mf(self, args) -> None:
        """Running median over p1 pixels, plus the running p2 quantile (0.5) of what it leaves."""
        s = self.data
        if not args:
            self.out(" Median length (pixels) [NO DEFAULT], fraction [0.5]")
            return
        half = max(int(to_float(args[0])) // 2, 1)
        fraction = to_float(args[1]) if len(args) > 1 else 0.5
        fraction = fraction if 0 < fraction < 1 else 0.5
        first = running_quantile(s.flux, half, 0.5)
        s.cont = first + running_quantile(s.flux - first, half, fraction)

    def do_db(self, _args) -> None:
        """Replace flagged data by the last good value before them."""
        s = self.data
        good = np.flatnonzero(s.good)
        if len(good):
            previous = np.searchsorted(good, np.arange(len(s)), side="right") - 1
            s.flux = np.where(s.good, s.flux, s.flux[good[np.maximum(previous, 0)]])

    def do_le(self, args) -> None:
        n, s = int(to_float(args[0])), self.data
        for name in ("wave", "flux", "err", "rms", "cont"):
            setattr(s, name, getattr(s, name)[:n].copy())
        self.out(f" Data array length {len(s):7d}")

    # ---- errors ---------------------------------------------------------------------

    def do_ec(self, args) -> None:
        self.data.err = np.full_like(self.data.err, to_float(args[0]))

    def do_se(self, args) -> None:
        if not args:
            self.out(
                " se p1: set error, rms to p1\n se p1 p2 w1 w2 w: error p1, rms p2 over wavelengths w1 to w2\n"
                " se p1 p2 n1 n2 p: the same over pixels n1 to n2\n se sqrt p1 p2: error=sqrt(p1*max(0,data)+p2**2)"
            )
            return
        s = self.data
        if args[0].lower().startswith("sq"):
            s.err = np.sqrt(to_float(args[1]) * np.maximum(0, s.flux) + to_float(args[2]) ** 2)
            s.rms = s.err.copy()
            return
        nums = [to_float(a) for a in args if is_number(a)]
        cut: np.ndarray = np.ones(len(s), bool)
        if len(nums) >= 4:
            if args[-1][0].lower() in "pc":
                cut[:] = False
                cut[int(nums[2]) - 1 : int(nums[3])] = True
            else:
                cut = (s.wave >= nums[2]) & (s.wave <= nums[3])
        s.err = np.where(cut, nums[0], s.err)
        s.rms = np.where(cut, nums[1] if len(nums) > 1 else nums[0], s.rms)

    def do_el(self, args) -> None:
        s, level = self.data, to_float(args[0])
        s.err = np.maximum(np.sqrt(np.maximum(s.flux, 0)), level * s.cont)
        self.out(f" Error level replaced by max(sqrt(data), {level:.2f}*continuum)")

    def do_em(self, args) -> None:
        if not args:
            self.out(
                " Usage: em p1 p2 & optionally p3 p4 p5 p6\n sig=sig*(p1+p2*lambda); rms=rms*(p3+p4*lambda)"
                " [p3=p1,p4=p2 if both zero]\n over wavelength range p5 to p6 [all if omitted]"
            )
            return
        p = [to_float(a) for a in args] + [0.0] * 6
        if not p[2] and not p[3]:
            p[2:4] = p[:2]
        s = self.data
        self.out(f" Error multiplied by {p[0]:.3f} + {p[1]:.8f}*wavelength")
        if not self.prompt(" Is that what you want?").lower().startswith("y"):
            self.out(" Errors unchanged")
            return
        cut = s.good & ((s.wave >= p[4]) & (s.wave <= p[5]) if p[5] > p[4] else True)
        s.err = np.where(cut, s.err * (p[0] + p[1] * s.wave), s.err)
        s.rms = np.where(cut, s.rms * (p[2] + p[3] * s.wave), s.rms)

    def do_rx(self, args) -> None:
        self._scale(to_float(args[0]), ("rms",))
        self.data.has_rms = True

    def do_me(self, _args) -> None:
        self.out(ME_TEXT)
        reply = self.prompt("").replace(",", " ").split()
        if reply and reply[0].lower().startswith("q"):
            return
        letter = next((i for i, t in enumerate(reply) if not is_number(t)), len(reply))
        coeffs = [4.0, 4.0, 1.0, 15.0, 0.0, 0.0]
        for i, token in enumerate(reply[: min(letter, 6)]):
            coeffs[i] = to_float(token)
        s_pow, t_pow, a, b, c, d = coeffs
        rest = [to_float(t) for t in reply[letter + 1 :]]
        if letter < len(reply) and reply[letter].lower() == "z" and not c and not d:
            b = b**t_pow - a
        s = self.data
        log = np.log10(s.wave)
        depth = np.clip(1 - s.flux / np.where(s.cont != 0, s.cont, 1), 0, 1)
        factor = (a + (b + c * log + d * log**2) * depth**s_pow) ** (1 / t_pow)
        if len(rest) > 1:
            factor = np.where((s.wave >= rest[0]) & (s.wave <= rest[1]), factor, 1)
        self.out(
            f" Continuum error factor is {a ** (1 / t_pow):5.2f} and zero level factor {(a + b) ** (1 / t_pow):5.2f}"
        )
        if self.prompt(" OK? [y]").lower().startswith(("n", "q")):
            return
        self._scale(factor, ("err", "rms"))

    def do_te(self, args) -> None:
        if not args or to_float(args[0]) <= 0:
            self.out(" TE: data points with error greater than the value given are flagged as bad")
            return
        self.data.err = np.where(self.data.err > to_float(args[0]), BAD, self.data.err)

    def do_bd(self, args) -> None:
        """Flag pixels p1 to p2 as bad, and interpolate the data across them."""
        s, pixels = self.data, np.arange(len(self.data))
        first = int(to_float(args[0]))
        last = int(to_float(args[1])) if len(args) > 1 else first
        mask = (pixels >= first - 1) & (pixels <= last - 1)
        if mask.any() and not mask.all():
            s.flux = np.where(mask, np.interp(pixels, pixels[~mask], s.flux[~mask]), s.flux)
        s.err, s.rms = np.where(mask, BAD, s.err), np.where(mask, BAD, s.rms)

    def do_ie(self, _args) -> None:
        """Interpolate the error array (not the fluctuations) across bad values."""
        s = self.data
        ok = s.err > 0
        if ok.any():
            s.err = np.where(ok, s.err, np.interp(s.wave, s.wave[ok], s.err[ok]))

    # ---- wavelengths ----------------------------------------------------------------

    def do_pw(self, args) -> None:
        count = int(to_float(args[0])) if args else 10
        self.out(
            " array  wavelengths\n" + "\n".join(f"{i:12d}{w:22.10f}" for i, w in enumerate(self.data.wave[:count], 1))
        )

    def do_wa(self, args) -> None:
        c = [
            to_float(t)
            for t in (args or self.prompt(" New wavelength coefficients? (1 line)").replace(",", " ").split())
        ]
        if c:
            self.data.wave = np.polynomial.polynomial.polyval(np.arange(1, len(self.data) + 1), c)

    def do_wl(self, args) -> None:
        """Set linear (or log-linear) wavelengths; a longer array is padded with flagged zeros."""
        c = (
            args
            or self.prompt(" base, increment, length[,log]? (one line) <CR> for no action").replace(",", " ").split()
        )
        if len(c) < 2:
            return
        old = self.data
        n = max(int(to_float(c[2])), 200) if len(c) > 2 and is_number(c[2]) else len(old)
        wave = to_float(c[0]) + to_float(c[1]) * np.arange(1, n + 1)
        wave = 10**wave if not is_number(c[-1]) else wave
        m = min(n, len(old))
        flux, err, rms, cont = (
            np.concatenate([getattr(old, name)[:m], np.zeros(n - m)]) for name in ("flux", "err", "rms", "cont")
        )
        self.spec = Spectrum(wave, flux, err, rms, cont, filename=old.filename, resolution=old.resolution)

    def do_wx(self, args) -> None:
        factor = to_float(args[0])
        self.data.wave = self.data.wave * factor
        self.out(f" Workspace wavelengths multiplied by {factor:.12f}")

    def do_vw(self, args) -> None:
        """Turn a velocity scale (km/s) into wavelengths, with the relativistic Doppler formula."""
        reply = args or self.prompt(" Enter reference wavelength, velocity offset if any").replace(",", " ").split()
        reference = to_float(reply[0])
        beta = (self.data.wave + (to_float(reply[1]) if len(reply) > 1 else 0.0)) / C_KMS
        if np.abs(beta).max() >= 1:
            raise ValueError("the present scale is not a velocity in km/s")
        self.data.wave = reference * np.sqrt((1 + beta) / (1 - beta))

    def do_zr(self, args) -> None:
        if not args:
            self.out(" zr p1:redshift p2:n,b\n p2=n saves the present scale, p2=b starts from the saved one")
            return
        mode = args[1][0].lower() if len(args) > 1 else ""
        if mode == "n":
            self.saved_wave = self.data.wave.copy()
        base = self.saved_wave if mode == "b" and self.saved_wave is not None else self.data.wave
        self.data.wave = base / (1 + to_float(args[0]))

    # ---- measurements ---------------------------------------------------------------

    def do_ab(self, args) -> None:
        nums = [to_float(t) for t in self.prompt(" Significance limit (sigma) [5.0]").replace(",", " ").split()]
        width = [to_float(t) for t in self.prompt(" Resolution (channels) [3]").replace(",", " ").split()]
        lims = [to_float(t) for t in self.prompt(" Wavelength range - low, high [all]").replace(",", " ").split()]
        found = absorption.find_lines(
            self.data, nums[0] if nums else 5.0, width[0] if width else 3.0, *(lims if len(lims) > 1 else (None, None))
        )
        self.out(absorption.feature_table(found))
        name = args[0] if args else "fort.9"
        with open(name, "a") as out:
            for i, f in enumerate(found, 1):
                out.write(
                    f" absn {i:11d} {f.mean:.10f} {f.error:.6E} {f.ew:.10f} {f.ew_error:.6E} {f.low:.4f} {f.high:.4f}\n"
                )

    def do_ew(self, args) -> None:
        low, high = to_float(args[0]), to_float(args[1])
        centre, ew, error = absorption.equivalent_width(self.data, low, high)
        self.out(f"{centre:12.4f}{ew:14.8f}{error:14.8f}")

    def do_tm(self, args) -> None:
        if len(args) < 2:
            self.out(" Wavelength range not specified")
            return
        s = self.data
        first, last = (int(np.abs(s.wave - to_float(a)).argmin()) for a in args[:2])
        cut = s.good & (np.arange(len(s)) >= first) & (np.arange(len(s)) <= last)
        count = int(cut.sum())
        if not count:
            raise ValueError("no acceptable data in the range")
        depth = float((1 - s.flux[cut] / s.cont[cut]).mean())
        error = float(np.sqrt(((s.err[cut] / s.cont[cut]) ** 2).sum())) / count
        self.out(
            f"{first + 1:12d}{last + 1:12d}   ({len(s):12d} )\n Straight average of acceptable data points:\n"
            f" <1-data/cont>= {depth:.10f} ,  err= {error:.10f}\n"
            f"    mean error/pix= {float((s.err[cut] / s.cont[cut]).mean()):.10f}  npts= {count}\n"
            f" effective optical depth {-np.log(max(1 - depth, 1e-30)):.6f}"
        )

    def do_uc(self, args) -> None:
        o = absorption.LimitOptions(fwhm=self.data.resolution.vfwhm or 6.7)
        if args and is_number(args[0]):
            o.nsub = int(to_float(args[0]))
        elif not args:
            o.nsub = 1
        self.out(" Unit continuum assumed\n pchslim,vres(km/s),bmin,ctype,xn,xb,nminf,nmdef")
        reply = self.prompt(
            f"[{o.prob:7.3f}{o.fwhm:7.2f}{o.bmin:7.2f} cmin{o.xn:5.1f}{o.xb:5.1f}{o.min_total:3d}{o.min_single:3d}]"
        )
        fields = ("prob", "fwhm", "bmin", "cmin", "xn", "xb", "min_total", "min_single")
        for name, token in zip(fields, reply.replace(",", " ").split()):
            old = getattr(o, name)
            setattr(o, name, token != "nocmin" if name == "cmin" else type(old)(to_float(token)))
        reply_n = self.prompt(" Col density start value (steps <13.4, <14.5, >14.5) [ 11.00 0.020 0.050 0.100]")
        nums = [to_float(t) for t in reply_n.replace(",", " ").split()]
        o.start = nums[0] if nums else o.start
        o.steps = tuple(nums[1:4]) if len(nums) > 3 else o.steps  # type: ignore[assignment]
        request = self.prompt(
            " Ion,bval,(err),redshift,newion,(lambda,lambda... or filename,column)\n"
            " Ion,bturb,temp(as x..xEx),redshift,newion.. also OK"
        )
        element, _, rest = pop_ion(request.replace(",", " ").split())
        count = next((i for i, t in enumerate(rest) if not is_number(t)), len(rest))
        values, rest = rest[:count], rest[count:]
        new_element, new_level, extra = pop_ion(rest)
        z = to_float(values[-1])
        mass_ref, mass = self.table.mass(element), self.table.mass(new_element)
        if len(values) > 2 and "e" in values[1].lower():
            widths = np.array([absorption.thermal_b(to_float(values[0]), to_float(values[1]), mass)])
        else:
            error = to_float(values[1]) if len(values) > 2 else 0.0
            widths = absorption.b_range(to_float(values[0]), error, mass_ref, mass)
        if extra and not is_number(extra[0]):
            column = int(to_float(extra[1])) if len(extra) > 1 else 1
            waves = [to_float(r.split()[column - 1]) for r in Path(extra[0]).read_text().splitlines() if r.strip()]
        else:
            waves = [to_float(t) for t in extra]
        known = [x for x in self.table.ion(new_element, new_level) if x.f > 1e-10]
        lines = list(dict.fromkeys(self.table.nearest(new_element, new_level, w) for w in waves)) or known[:2]
        self.out(" Using " + " ".join(f"{x.wave:.4f}" for x in lines))
        self.limit = absorption.UpperLimit(self.data, lines, z, o)
        if not self.limit.chunks:
            self.out(f" {new_element}{new_level} {z}  no lines in range")
            return
        results = self.limit.run(widths)
        self.out("   #      b     log(N)  chi2/n   n")
        for i, r in enumerate(results, 1):
            self.out(f"{i:4d}{r.b:10.3f}{r.logn:7.2f}{r.chi2:8.3f}{r.npix:5d}")
        self.limit_best = max(results, key=lambda r: r.logn)
        self.out(absorption.limit_line(lines[0], z, self.limit_best))

    def do_ul(self, args) -> None:
        if self.limit is None or self.limit_best is None or args[:1] == ["?"]:
            self.out(" ul lists the pixels used per line by the last upper limit (uc); ul filename writes to a file")
            return
        self.limit.evaluate(self.limit_best.logn, self.limit_best.b)
        text = "\n".join(f" {x.wave:12.4f}{n:6d}" for x, n in zip(self.limit.lines, self.limit.used) if n)
        if args:
            Path(args[0]).write_text(text + "\n")
        else:
            self.out(text)

    # ---- artificial spectra ---------------------------------------------------------

    def _read_ions(self, text: str) -> tuple[list[Component], str]:
        """Prompt for components, or a file of them with selection limits."""
        while True:
            reply = self.prompt(text)
            if reply.startswith("?"):
                self.out(GP_HELP)
                continue
            break
        tokens = reply.replace(",", " ").split()
        if not tokens:
            return [], ""
        if not Path(tokens[0]).is_file():
            comps = []
            while reply:
                comps.append(parse_component13(self._order(reply)))
                reply = self.prompt("")
            return comps, ""
        kind = next((t.lower() for t in tokens[1:] if not is_number(t)), "")
        nums = [to_float(t) if is_number(t) else 0.0 for t in tokens[1:]] + [0.0] * 8
        comps = read_components(tokens[0], "13" if nums[0] == 13 else "26", self.setup.novars)
        self.out(f" File opened: {tokens[0]}\n{len(comps):12d}  ions")
        single = pop_ion(self.prompt(" ion?").split())[:2] if "s" in kind else None

        def keep(c: Component) -> bool:
            if c.kind != "line":
                return not ("i" in kind or "l" in kind or ("d" in kind and c.kind == "cont"))
            hydrogen = c.ion == ("H", "I")
            if "c" in kind or (single and c.ion != single):
                return False
            if (hydrogen and "m" in kind) or (not hydrogen and ("n" in kind or "l" in kind)):
                return False
            inside = [(c.N, 1), (c.z, 3), (c.b, 5)] if hydrogen else [(c.z, 3)] if "z" in kind else []
            return all((not nums[k] or v > nums[k]) and (not nums[k + 1] or v < nums[k + 1]) for v, k in inside)

        return [c for c in comps if keep(c)], kind

    @staticmethod
    def _order(reply: str) -> str:
        """Interactive entry is ion, column, b, z; components are ion, column, z, b."""
        element, level, rest = pop_ion(reply.replace(",", " ").split())
        rest += ["0"] * (3 - len(rest))
        return f"{element} {level} {rest[0]} {rest[2]} {rest[1]}"

    def _resolution(self, force: bool) -> Resolution | None:
        if (self.data.resolution.is_pixel or self.data.resolution.table is not None) and not force:
            return self.data.resolution
        reply = self.prompt("FWHM (km/s & A) were    0.0  0.000 <CR> to accept, or enter values")
        nums = [to_float(t) for t in reply.replace(",", " ").split()] + [0.0, 0.0]
        found = Resolution(vfwhm=nums[0], wfwhm=nums[1])
        return found if found.specified else None

    def do_gp(self, args) -> None:
        comps, kind = self._read_ions(
            " ion,col,bval,zed?    ..  or ...\n <filename> (fmt,clo,chi,zlo,zhi,blo,bhi,binc,type)\n"
            "               [26,everything,everywhere]"
        )
        nsub = next((int(to_float(a)) for a in args if is_number(a)), 11 if "s" in args else 1)
        s = self.data
        if "l" in kind:
            lya = AtomTable([self.table.nearest("H", "I", 1215.67)])
        table = lya if "l" in kind else self.table
        comps = [c for c in comps if self.b_limits[0] <= c.b <= self.b_limits[1] or c.kind != "line"]
        self.comps = [c for c in comps if c.kind == "line"]
        for c in comps:
            c.region = 1 if c.region else 0
        # special entries refer to the whole spectrum here
        for c in comps:
            if c.kind != "line":
                c.region = 1
        resolution = self._resolution(any(a.lower().startswith("no") for a in args))
        if "e" in kind:
            tau = absorption.absorption_profile(s.wave, comps, table, None, nsub)
            emitted = -np.log(np.maximum(tau, 1e-300))
            s.cont = s.cont + (convolve(s.wave, emitted, resolution) if resolution else emitted)
        else:
            s.cont = absorption.absorption_profile(s.wave, comps, table, resolution, nsub, s.cont)

    def do_gm(self, args) -> None:
        """List the metal lines within the data; write ``tempmet.junk`` with plot commands per system."""
        name = args[0] if args else self.prompt(" Accumulated redshift file?")
        if not name:
            return
        self.comps = [c for c in read_components(name) if c.kind == "line" and c.ion != ("H", "I")]
        low, high = self.data.wave[0], self.data.wave[-1]
        rows = sorted(
            ((x.wave * (1 + c.z), c, x) for c in self.comps for x in self.table.ion(*c.ion) if x.f > 1e-10),
            key=lambda row: row[0],
        )
        for wave, c, x in rows:
            if low <= wave <= high:
                self.out(f"{wave:12.4f}  {ion_name(*c.ion):<6}{x.wave:12.4f}{c.z:12.6f}{c.N:9.3f}{c.b:8.2f}")
        Path("tempmet.junk").write_text("".join(f"pp z {c.z:10.6f}\npg\n" for c in self.comps))
        self.out(' written to tempmet.junk: "< tempmet.junk" steps through the systems')

    def do_no(self, args) -> None:
        reply = self.prompt(" random number seed")
        seed = int(to_float(reply)) if reply else int(time.time()) % 1000003
        self.out(f" {seed}")
        nums = [
            to_float(t)
            for t in self.prompt(
                " s/n relative to peak continuum? <CR> = infinity\n (OR c1,c2 gives sigma=sqrt(cont*c1**2 + c2**2))"
            )
            .replace(",", " ")
            .split()
        ]
        rng, s = np.random.default_rng(seed), self.data
        on_data = bool(args) and args[0].lower().startswith("d")
        if on_data and (not nums or nums[0] == 0):
            s.flux = s.cont + np.where(s.err > 0, s.err, 0) * rng.standard_normal(len(s))
            return
        base = s.flux if on_data else s.cont
        if len(nums) > 1:
            sigma = np.sqrt(np.maximum(s.cont, 0) * nums[0] ** 2 + nums[1] ** 2)
        else:
            sigma = np.full(len(s), s.cont.max() / nums[0] if nums and nums[0] > 0 else 0.0)
        s.flux = base + sigma * rng.standard_normal(len(s))
        s.err = np.where(s.err > 0, np.hypot(s.err, sigma), s.err) if on_data else sigma
        s.rms = s.err.copy()

    def do_bb(self, _args) -> None:
        """Black body spectrum scaled to a magnitude, in mJy or erg/s/cm2/A."""
        reply = self.prompt(" Magnitude: band, value? (q or Q quit)").replace(",", " ").split()
        if not reply or reply[0].lower() == "q":
            return
        band = "K" if is_number(reply[0]) else reply[0].upper()
        magnitude = next((to_float(t) for t in reply if is_number(t)), 0.0)
        if band not in BANDS:
            raise ValueError(f"unknown band {band}; use one of {' '.join(BANDS)}")
        temp = to_float(self.prompt(" Temperature (K) ?"))
        form = self.prompt(" Form for calculated spectrum [mJy], or flam").strip().lower()

        def planck(microns):
            microns = np.asarray(microns, float)
            return microns**-3 / np.expm1(np.minimum(14387.769 / (microns * temp), 700))

        centre, zero = BANDS[band]
        flux = 1e3 * zero * 10 ** (-0.4 * magnitude) * planck(self.data.wave / 1e4) / planck(centre)
        if form.startswith("fl"):
            flux = flux * 1e-26 * C_KMS * 1e13 / self.data.wave**2
        self.data.flux = flux

    def do_hd(self, _args) -> None:
        """Correct for dust using the Balmer (or Paschen) decrement."""
        self.out(" Case B recombination, 10^4 K")
        reply = self.prompt(" Ha/Hb, Pa/Hb observed? (0 if not measured) [2.86]").replace(",", " ").split()
        values = [to_float(t) for t in reply if is_number(t)]
        name = "Pa" if len(values) > 1 and not values[0] else "Ha"
        if reply and not is_number(reply[0]):
            name = reply[0][:2].capitalize()
        value = next((v for v in values if v > 0), 2.86)
        micron, intrinsic = CASE_B[name]
        curve = extinction_curve(np.array([0.4861, micron]))
        av = 2.5 * np.log10(value / intrinsic) / float(curve[0] - curve[1])
        self.out(f" A(V) = {av:.4f}  E(B-V) = {av / 3.1:.4f}")
        factor = 10 ** (0.4 * av * extinction_curve(self.data.wave / 1e4))
        self._scale(factor, ("flux", "err", "rms"))

    # ---- stacking and searches ------------------------------------------------------

    def do_sz(self, args) -> None:
        """Mean and scatter of the normalized data in the rest frame of listed systems."""
        while True:
            reply = (
                args
                or self.prompt(
                    " <filename> (fmt,elm,ion,clo,chi,zlo,zhi,blo,bhi)\n quit to exit without action"
                ).split()
            )
            if not reply or reply[0].startswith("qu"):
                return
            if Path(reply[0]).is_file():
                break
            if args:
                raise FileNotFoundError(reply[0])
        rest = reply[1:]
        style = rest.pop(0) if rest and is_number(rest[0]) else "26"
        ion = None
        if rest and not is_number(rest[0]):
            element, level, rest = pop_ion(rest)
            ion = (element, level)
        lims = [to_float(t) for t in rest] + [0.0] * 6
        comps = [
            c
            for c in read_components(reply[0], style)
            if c.kind == "line"
            and (ion is None or c.ion == ion)
            and all(
                (not lims[k] or v >= lims[k]) and (not lims[k + 1] or v <= lims[k + 1])
                for v, k in ((c.N, 0), (c.z, 2), (c.b, 4))
            )
        ]
        if not comps:
            raise ValueError("no systems selected")
        s = self.data
        lo, hi = min(s.wave[0] / (1 + c.z) for c in comps), max(s.wave[-1] / (1 + c.z) for c in comps)
        step = float(np.median(np.diff(np.log(s.wave))))
        grid = np.exp(np.arange(np.log(lo), np.log(hi), step))
        norm = s.copy()
        norm.flux, norm.err = s.flux / s.cont, np.where(s.good, s.err / s.cont, BAD)
        total, weight = np.zeros_like(grid), np.zeros_like(grid)
        for c in comps:
            norm.wave = s.wave / (1 + c.z)
            flux, sigma = resample(norm, grid)
            w = np.divide(1.0, sigma**2, out=np.zeros_like(sigma), where=sigma > 0)
            total += w * flux
            weight += w
        ok = weight > 0
        safe = np.where(ok, weight, 1)
        self.spec = Spectrum(
            grid,
            np.where(ok, total / safe, 0),
            np.where(ok, 1 / np.sqrt(safe), BAD),
            filename=s.filename,
            resolution=s.resolution,
        )
        self.out(f"{len(comps):6d}  systems stacked")

    def do_zt(self, _args) -> None:
        """Redshifts at which every line of a list is detected, ranked by significance."""
        zed = [
            to_float(t)
            for t in self.prompt("Redshift start, increment, end? [ 0.100, 0.000008,5.103]").replace(",", " ").split()
        ]
        z0, dz, z1 = zed if len(zed) > 2 else (0.1, 8e-6, 5.103)
        limits = [
            to_float(t) for t in self.prompt(" Wavelength range in data (from, to)? [all]").replace(",", " ").split()
        ]
        bins = [to_float(t) for t in self.prompt(" bin width (px), S/N thres? [5, 4]").replace(",", " ").split()]
        width, threshold = (bins + [5, 4][len(bins) :])[:2]
        lines = read_line_list(self.prompt(" Line list file?"), self.table)
        s = self.data
        low, high = limits[:2] if len(limits) > 1 else (s.wave[0], s.wave[-1])
        depth = np.where(s.good, 1 - s.flux / s.cont, 0)
        var = np.where(s.good, (s.err / s.cont) ** 2, 1.0)
        box = np.ones(int(width))
        signal = np.convolve(depth, box, "same") / np.sqrt(np.convolve(var, box, "same"))
        found: list[tuple[float, float]] = []
        for start in np.arange(z0, z1, dz * 200000):
            z = np.arange(start, min(start + dz * 200000, z1), dz)
            least = np.full(len(z), np.inf)
            for line in lines:
                wave = line.wave * (1 + z)
                here = np.interp(wave, s.wave, signal)
                least = np.minimum(least, np.where((wave >= low) & (wave <= high), here, -np.inf))
            peaks = np.flatnonzero((least > threshold) & (least >= np.roll(least, 1)) & (least > np.roll(least, -1)))
            found += [(float(least[k]), float(z[k])) for k in peaks]
        for value, redshift in sorted(found, reverse=True)[:50]:
            self.out(f" z ={redshift:11.6f}   least significant line {value:8.2f} sigma")
        self.out(f"{len(found):6d}  candidate redshifts")
        z = z0 + dz * np.arange(int((z1 - z0) / dz * (1 - 1e-9)))
        if len(z) <= 2_000_000:
            smooth = np.convolve(depth, box / len(box), "same")
            total, seen, share = np.zeros((3, len(z)))
            above = np.convolve(depth > threshold * np.sqrt(var), box / len(box), "same")
            for line in lines:
                wave = line.wave * (1 + z)
                right = np.clip(np.searchsorted(s.wave, wave), 1, len(s) - 1)
                near = right - (wave - s.wave[right - 1] < s.wave[right] - wave)
                inside = (wave >= low) & (wave <= high)
                total += np.where(inside, smooth[near], 0)
                share += np.where(inside, above[near], 0)
                seen += inside
            count = np.maximum(seen, 1)
            self.spec = Spectrum(z, total / count, np.maximum(share / count, 1e-10), filename=s.filename)
            self.out(" data array replaced: redshift, mean depth, fraction of pixels above the threshold")

    # ---- plots ----------------------------------------------------------------------

    def _ticks(self) -> list[tuple[float, str]]:
        return [
            (x.wave * (1 + c.z), ion_name(*c.ion)) for c in self.comps for x in self.table.ion(*c.ion) if x.f > 1e-10
        ]

    def do_pl(self, _args) -> None:
        state, s = self.state, self.data
        state.ymin = state.ymax = None
        state.cancelled = False
        while raw := self.prompt(" plot parameter? (type he for options list)"):
            state.command(raw, s, self.table, self.out)
        if state.cancelled:
            return
        if state.ascii:
            state.write_ascii(s, ticks=self._ticks())
            self.out(" written to fort.17")
            return
        state.draw(self.plotter.axes_for(state), s, self._ticks())
        self.plotter.show(state, self.out)

    def do_pc(self, args) -> None:
        self.plotter.close()
        if len(args) > 1:
            self.state.layout = (int(to_float(args[0])), int(to_float(args[1])))

    def do_pp(self, args) -> None:
        if len(args) < 2:
            self.out(' format is "pp (f, s or z) parameter": f line parameter file, s guess output file, z redshift')
        elif args[0][0].lower() == "f":
            self.comps = [c for c in read_components(args[1]) if c.kind == "line"]
        elif args[0][0].lower() == "s":
            self.record = args[1]
        else:
            self.zref = to_float(args[1])

    def do_pf(self, args) -> None:
        name = args[0] if args else self.prompt(" Line list filename?")
        if name == "0":
            lines = []
            while reply := self.prompt(" ion, wavelength <CR> to end"):
                element, level, rest = pop_ion(reply.replace(",", " ").split())
                lines.append(self.table.nearest(element, level, to_float(rest[0]) if rest else None))
        else:
            path = Path(name)
            if not path.is_file():
                path = Path(__file__).parent / "data" / (name if name.endswith(".pg") else name + ".pg")
            lines = read_line_list(path, self.table)
        self.lists.append(("interactive" if name == "0" else name, lines))

    def do_pg(self, _args) -> None:
        if not self.lists:
            for name in ("hiion", "loion", "lowz", "lyman"):
                self.do_pf([name])
        Cursor(
            self.data,
            self.table,
            self.state,
            self.plotter,
            self.lists,
            self.comps,
            self.out,
            self.prompt,
            self.region_text,
            self.record,
            zref=self.zref,
            marks="Z" if self.zref else "",
        ).run()

    def do_tp(self, args) -> None:
        """Stacked velocity plot of a line list at a redshift."""
        import matplotlib.pyplot as plt

        name = args[0] if args else self.prompt(" Line list file?")
        z = to_float(args[1] if len(args) > 1 else self.prompt(" Redshift?"))
        self.do_pf([name])
        lines = self.lists.pop()[1]
        limits = (to_float(args[2]), to_float(args[3])) if len(args) > 3 else (-300.0, 300.0)
        self.plotter.close()
        self.plotter.fig, axes = plt.subplots(len(lines), 1, sharex=True, squeeze=False, figsize=(6, 1 + len(lines)))
        old, self.state.velocity = self.state.velocity, limits
        stack_velocity(axes[::-1, 0], self.data, lines, z, self.state)
        self.state.velocity = old
        self.plotter.show(self.state, self.out)

    def do_tf(self, args) -> None:
        """Mean transmitted flux over the regions of a fit file, and mark its lines."""
        reply = args or self.prompt("Regions input file,wavelength limits?").replace(",", " ").split()
        limits = [to_float(t) for t in reply[1:] if is_number(t)]
        low, high = (*limits, 0.0, 1e20)[:2] if not limits else (limits[0], limits[1] if len(limits) > 1 else 1e20)
        sets = read_start(reply[0], self.setup.novars)
        self.comps = [c for f in sets for c in f.components if c.kind == "line"]
        s = self.data
        inside = np.zeros(len(s), bool)
        for region in (r for f in sets for r in f.regions):
            inside |= (s.wave >= region.low) & (s.wave <= region.high)
        inside &= s.good & (s.wave >= low) & (s.wave <= high) & (s.cont > 0)
        count = int(inside.sum())
        self.out(f"{len(self.comps):6d}  ions marked")
        if count:
            total = float((s.flux[inside] / s.cont[inside]).sum())
            self.out(f" sum e^-t= {total:14.6E} for {count:11.1f} bins")
            self.out(f" Ave e^-t= {total / count:11.6f} taueff= {-np.log(max(total / count, 1e-30)):11.6f}")


def resample(spec: Spectrum, grid: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Rebin flux and error onto a new wavelength grid, conserving mean flux."""

    def edges(x):
        mid = 0.5 * (x[1:] + x[:-1])
        return np.concatenate([[2 * x[0] - mid[0]], mid, [2 * x[-1] - mid[-1]]])

    old, new = edges(spec.wave), edges(grid)
    width = np.diff(old)
    good = spec.good

    def integral(values):
        return np.interp(new, old, np.concatenate([[0.0], np.cumsum(values * width)]))

    share = np.diff(integral(good.astype(float))) / np.diff(new)
    ok = share > 0.5
    safe = np.where(ok, share, 1)
    flux = np.diff(integral(np.where(good, spec.flux, 0))) / np.diff(new) / safe
    # variance of a mean of independent pixels: weight each by its pixel width
    variance = np.diff(integral(np.where(good, spec.err, 0) ** 2 * width)) / np.diff(new) ** 2 / safe**2
    return np.where(ok, flux, 0), np.where(ok, np.sqrt(np.maximum(variance, 0)), BAD)


def main(argv: Sequence[str] | None = None) -> int:
    """Entry point of the ``pyrdgen`` command."""
    args = list(sys.argv[1:] if argv is None else argv)
    if any(a in ("-h", "--help") for a in args):
        print("usage: pyrdgen [spectrum]\n\nType he for commands. Commands may be piped in.")
        return 0
    if "--version" in args:
        print(__version__)
        return 0
    print(f"\n pyrdgen {__version__}\n")
    try:
        program = Rdgen()
    except (OSError, ValueError) as err:
        print(f"pyrdgen: {err}", file=sys.stderr)
        return 1
    try:
        startup = os.environ.get("RDSTART")
        if startup and Path(startup).is_file():
            program.do_redirect([startup])
        program.do_he([])
        if args:
            program.execute(shlex.join(["rd", *args]))
        while program.running:
            program.execute(program.prompt(""))
    except EndOfInput:
        pass
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
