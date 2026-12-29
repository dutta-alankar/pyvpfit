"""Cursor mode: single-key commands on a live plot, as in RDGEN's ``pg``."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .atomdata import AtomTable, Line, ion_name, pop_ion, to_float
from .constants import C_KMS, LYA, TAU0
from .plotting import PlotState, Plotter, file_only
from .spectrum import Spectrum
from .startfile import Component

HELP = """ Left mouse button or "e" (twice): expand plot;  centre button or "r": replot
 Right button, "q" or "Q": exit                    "a" whole array;  "d" demagnify by 2
 " " print position    "." range up    "," range down    "y" y limits from cursor
 "v" velocity plot about cursor   "u" same, renormalized   "V" velocity, previous redshift
 "w" wavelength scale   "=" next plot to a file   "K" velocity caption on/off
 "b" region boundary (twice)   "l" print line parameters   "h" the same for Ly-a
     ("B", "L", "H" in fort.13 format)   "*" print a *   "<CR>" print a blank line
 "M" mark lines   "N" no marks   "T" ticks on   "t" velocity ticks on/off
 "Z" mark lines at the reference redshift   "[" identify pair with table   "{" highest Ly-a redshift
 "@" show/hide reference wavelengths   "!" unknown line   "~" save image
 "m" mean, rms, mean error (twice)   "f" fraction of pixels above cursor (twice)
 "-" flag as bad (twice)   "U" flag as bad where error exceeds cursor (twice)
 "x" interpolate data (twice)   "i" interpolate error (twice)   "I" interpolate continuum (twice)
 "j" set nearest data value   "k" set nearest error   "J" or "z" set nearest continuum value
 "E" replace error by its mean (twice)   "R" replace continuum by data mean (twice)
 "P" fit a power law continuum (twice)
 "C" show continuum   "G" show data, continuum and error   "S" data only
 "0", "7" cursor style   "}" show regions on/off   "p" command line prompt"""

#: Commands that need two cursor positions, with the prompt for the second
TWO_POINT = {"e", "b", "B", "m", "f", "-", "U", "x", "i", "I", "E", "R", "P", "["}


@dataclass
class Cursor:
    """State of a cursor session. ``key`` handles one event, so it can be scripted."""

    spec: Spectrum
    table: AtomTable
    state: PlotState = field(default_factory=PlotState)
    plotter: Plotter | None = None
    lists: list[tuple[str, list[Line]]] = field(default_factory=list)
    comps: list[Component] = field(default_factory=list)
    out: Callable[[str], None] = print
    choose: Callable[[str], str] | None = None
    region_text: str = ""
    record: str | None = None
    line: Line | None = None
    zref: float | None = None
    marks: str = ""
    hardcopies: int = 100
    keep_regions: bool = True
    regions: list[tuple[float, float]] = field(default_factory=list)
    done: bool = False
    _first: tuple[str, float, float] | None = None
    _stack: list[Line] = field(default_factory=list)
    _to_file: bool = False
    _axes: dict = field(default_factory=dict)
    _caption: bool = True

    # ---- helpers --------------------------------------------------------------------

    def _emit(self, text: str) -> None:
        self.out(text)
        if self.record:
            with open(self.record, "a") as stream:
                stream.write(text + "\n")

    def _wave(self, x: float, line: Line | None = None) -> float:
        """Observed wavelength at plot position ``x``."""
        if self.state.velocity is None:
            return x
        rest = line.wave if line else LYA
        return rest * (1 + (self.zref or 0.0)) * (1 + x / C_KMS)

    def _nearest(self, wave: float) -> int:
        return int(np.abs(self.spec.wave - wave).argmin())

    def _between(self, a: float, b: float) -> np.ndarray:
        return (self.spec.wave >= min(a, b)) & (self.spec.wave <= max(a, b))

    # ---- events ---------------------------------------------------------------------

    def key(self, key: str, x: float, y: float, line: Line | None = None) -> None:
        """Handle one key press at data position (x, y); ``line`` is the velocity panel."""
        key = {"A": "e", "D": "r", "X": "q", "Q": "q", "enter": "\r", "z": "J"}.get(key, key)
        wave = self._wave(x, line)
        if self._first is not None:
            first, wave0, y0 = self._first
            self._first = None
            if first in TWO_POINT and key in (first, "e", " "):
                self._range(first, wave0, wave, y0, y, line)
                return
        if key in TWO_POINT:
            self._first = (key, wave, y)
            if key == "e":
                self.out(f"  Channel {self._nearest(wave) + 1}\n right edge..")
            return
        self._single(key, wave, x, y, line)

    def _single(self, key: str, wave: float, x: float, y: float, line: Line | None) -> None:
        s, state = self.spec, self.state
        low, high = state.low or s.wave[0], state.high or s.wave[-1]
        k = self._nearest(wave)
        if key == "q":
            self.done = True
        elif key == "?":
            self.out(HELP)
        elif key == " ":
            self.out(f" wavelength {wave:12.4f}  flux {s.flux[k]:12.5g}  cursor {y:12.5g}")
        elif key == "a":
            state.low = state.high = state.velocity = None
            self._stack = []
            self.draw()
        elif key == "r":
            self.draw()
        elif key in (".", ","):
            if state.velocity:
                self._velocity(wave, line, state.velocity)
            else:
                move = 0.8 * (high - low) * (1 if key == "." else -1)
                state.low, state.high = low + move, high + move
                self.draw()
        elif key == "d":
            half = high - low
            state.low, state.high = 0.5 * (low + high) - half, 0.5 * (low + high) + half
            self.draw()
        elif key == "y":
            state.ymax = y
            self.draw()
        elif key in ("v", "u"):
            self._velocity(wave, line, state.velocity or (-300.0, 300.0))
        elif key == "V" and self.zref is not None and self._stack:
            state.velocity = state.velocity or (-300.0, 300.0)
            self.draw()
        elif key == "w":
            state.velocity = None
            self.line = line or self.line
            if line and self.zref is not None:
                centre = line.wave * (1 + self.zref)
                state.low, state.high = centre * (1 - 300 / C_KMS), centre * (1 + 300 / C_KMS)
            self.draw()
        elif key == "=":
            self._to_file = True
        elif key == "~":
            self._to_file = True
            self.draw()
        elif key == "K":
            self._caption = not self._caption
        elif key in ("l", "L", "h", "H"):
            self._print_line(key, wave, y, line)
        elif key == "!":
            self._emit(f" ??     {wave / LYA - 1:.6f}   0.000000   10.00    0.00  13.000    0.000")
        elif key in ("*", "\r"):
            self._emit("   *" if key == "*" else "")
        elif key in ("M", "T", "Z", "N", "t", "@"):
            self.marks = {"M": "M", "T": "M", "Z": "Z", "N": ""}.get(key, "" if self.marks else "M")
        elif key == "{":
            self.out(f" Highest Ly-a redshift {s.wave[-1] / LYA - 1:.5f}")
        elif key == "j":
            s.flux[k] = y
        elif key == "k":
            s.err[k] = y
        elif key == "J":
            s.cont[k] = y
        elif key == "C":
            state.show |= {"data", "cont"}
        elif key == "G":
            state.show |= {"data", "cont", "error"}
        elif key == "S":
            state.show = {"data"}
        elif key == "}":
            self.keep_regions = not self.keep_regions
        elif key == "p" or len(key) == 1 and key not in "07":
            self._commands()

    def _commands(self) -> None:
        if self.choose is None:
            return
        while True:
            raw = self.choose(" plot parameter? (type he for options list)")
            if not raw:
                break
            self.state.command(raw, self.spec, self.table, self.out)
        self.draw()

    def _range(self, key: str, a: float, b: float, ya: float, yb: float, line: Line | None) -> None:
        """Commands acting between two wavelengths."""
        s, cut = self.spec, self._between(a, b)
        good = cut & s.good
        low, high = min(a, b), max(a, b)
        if key == "e":
            if high > low:
                self.state.low, self.state.high = low, high
                if self.state.velocity:
                    self.line, self.state.velocity = line or self.line, None
            self.draw()
        elif key in "bB":
            self.regions.append((low, high))
            head = "%% " if key == "b" else ""
            self._emit(f"{head}{s.filename:<16}{s.order:3d}{low:12.4f}{high:12.4f} {self.region_text}".rstrip())
        elif key == "[":
            ratio = high / low
            for ion in self.table.ions():
                lines = [x for x in self.table.ion(*ion) if x.f > 1e-3]
                for i, one in enumerate(lines):
                    for two in lines[i + 1 :]:
                        w1, w2 = sorted((one.wave, two.wave))
                        if abs(w2 / w1 / ratio - 1) < 1e-4:
                            self.out(f" {ion_name(*ion)} {w1:.3f} {w2:.3f}  z={low / w1 - 1:.5f}")
        elif not good.any():
            self.out(" no good data in range")
        elif key == "m":
            chi = np.std(s.flux[good]) / np.mean(s.rms[good])
            self.out(
                f" wavelength {0.5 * (a + b):.3f}  rms/error {chi:.4f}  mean {s.flux[good].mean():.6g}"
                f"  rms {np.std(s.flux[good]):.6g}  mean error {s.err[good].mean():.6g}"
            )
        elif key == "f":
            self.out(f" fraction of pixels above {yb:.4g}: {np.mean(s.flux[good] > yb):.4f}")
        elif key == "-":
            s.err[cut] = s.rms[cut] = -1e15
        elif key == "U":
            bad = cut & (s.err > yb)
            s.err[bad] = s.rms[bad] = -1e15
        elif key == "E":
            s.err[good] = s.rms[good] = s.err[good].mean()
        elif key == "R":
            s.cont[cut] = s.flux[good].mean()
        elif key == "P":
            use = good & (s.flux > 0)
            slope, level = np.polyfit(np.log(s.wave[use]), np.log(s.flux[use]), 1)
            s.cont[:] = np.exp(level) * s.wave**slope
            self.out(f" power law index {slope:.4f}")
        else:
            target = {"x": s.flux, "i": s.err, "I": s.cont}[key]
            i, j = np.flatnonzero(cut)[[0, -1]]
            ends = (ya, yb) if key == "I" else (target[i], target[j])
            target[i : j + 1] = np.interp(s.wave[i : j + 1], [s.wave[i], s.wave[j]], ends)

    def _print_line(self, key: str, wave: float, y: float, line: Line | None) -> None:
        """Rough parameters for an absorption line at the cursor."""
        chosen = self.table.nearest("H", "I", LYA) if key in "hH" else (line or self.line)
        chosen = chosen or self.table.nearest("H", "I", LYA)
        logn, b = estimate_line(self.spec, chosen, wave)
        name = ion_name(chosen.element, chosen.level)
        z = wave / chosen.wave - 1
        if key in "lh":
            self._emit(f" {name:<6}{z:11.6f}   0.000000{b:9.2f}     0.00{logn:8.3f}    0.000")
        else:
            self._emit(f"   {name:<6}{logn:9.3f}{z:12.6f}{b:9.2f}")

    def _velocity(self, wave: float, line: Line | None, limits: tuple[float, float]) -> None:
        if not self._stack:
            if not self.lists or self.choose is None:
                self.out(" no line lists: use pf to add one")
                return
            menu = "\n".join(f"  {i}   {name}" for i, (name, _) in enumerate(self.lists, 1))
            reply = self.choose(f" File ID?\n{menu}")
            index = int(reply) - 1 if reply.isdigit() and 0 < int(reply) <= len(self.lists) else 0
            stack = self.lists[index][1]
            menu = "\n".join(f"  {i}   {ion_name(x.element, x.level)} {x.wave:.2f}" for i, x in enumerate(stack, 1))
            reply = self.choose(f" Line ID?\n{menu}")
            line = stack[int(reply) - 1 if reply.isdigit() and 0 < int(reply) <= len(stack) else 0]
            self._stack = stack
        line = line or self.line or self._stack[0]
        self.line, self.zref = line, wave / line.wave - 1
        self.state.velocity = limits
        self.draw()

    # ---- drawing --------------------------------------------------------------------

    def ticks(self) -> list[tuple[float, str]]:
        if self.marks == "Z" and self.zref is not None:
            return [(x.wave * (1 + self.zref), ion_name(x.element, x.level)) for x in self.table.lines if x.f > 1e-3]
        if self.marks:
            return [
                (x.wave * (1 + c.z), ion_name(c.element, c.level))
                for c in self.comps
                if c.kind == "line"
                for x in self.table.ion(*c.ion)
                if x.f > 1e-10
            ]
        return []

    def draw(self) -> None:
        if self.plotter is None:
            return
        import matplotlib.pyplot as plt

        plotter, state = self.plotter, self.state
        if plotter.fig is None:
            plotter.fig = plt.figure(figsize=(9, 5.5))
        fig = plotter.fig
        fig.clear()
        self._axes = {}
        if state.velocity and self._stack:
            axes = fig.subplots(len(self._stack), 1, sharex=True, squeeze=False)[::-1, 0]
            stack_velocity(axes, self.spec, self._stack, self.zref or 0.0, state)
            self._axes = dict(zip(axes, self._stack))
            if self._caption:
                fig.suptitle(f"z = {self.zref:.6f}", fontsize=10, color=state.colour(1))
        else:
            ax = fig.add_subplot()
            self._axes = {ax: None}
            state.draw(ax, self.spec, self.ticks())
            for low, high in self.regions if self.keep_regions else []:
                ax.axvspan(low, high, color="gold", alpha=0.2)
        if self._to_file:
            self._to_file = False
            self.hardcopies += 1
            name = f"pgp{self.hardcopies}.ps"
            fig.savefig(name)
            self.out(f" plot written to {name}")
        fig.canvas.draw_idle()

    def run(self) -> None:
        """Interact with a matplotlib window until the user quits."""
        import matplotlib.pyplot as plt

        if file_only():
            self.out(" cursor mode needs a plot window: matplotlib is using a backend without one")
            return
        self.plotter = self.plotter or Plotter()
        for name in [k for k in plt.rcParams if k.startswith("keymap.")]:
            plt.rcParams[name] = []
        self.done = False
        self.draw()
        fig = self.plotter.fig
        assert fig is not None

        def act(key: str, event) -> None:
            if event.inaxes is not None:
                self.key(key, event.xdata, event.ydata, self._axes.get(event.inaxes))
            elif key in ("q", "?", "a", "r"):
                self.key(key, 0.0, 0.0)
            if self.done:
                fig.canvas.stop_event_loop()

        ids = [
            fig.canvas.mpl_connect("key_press_event", lambda e: act(e.key or "", e)),
            fig.canvas.mpl_connect("button_press_event", lambda e: act({1: "e", 2: "r", 3: "q"}.get(e.button, " "), e)),
            fig.canvas.mpl_connect("close_event", lambda _e: fig.canvas.stop_event_loop()),
        ]
        self.out(' Cursor ("e" to mark edges, "q" when OK)')
        plt.show(block=False)
        fig.canvas.start_event_loop(0)
        for i in ids:
            fig.canvas.mpl_disconnect(i)


def stack_velocity(axes, spec: Spectrum, lines: list[Line], z: float, state: PlotState) -> None:
    """Draw one panel per line on a common velocity scale, first line lowest."""
    low, high = state.velocity or (-300.0, 300.0)
    for ax, line in zip(axes, lines):
        state.paint(ax)
        velocity = C_KMS * (spec.wave / (line.wave * (1 + z)) - 1)
        cut = (velocity >= low) & (velocity <= high)
        for name, values in (("error", spec.err), ("data", spec.flux), ("cont", spec.cont)):
            if name in state.show and cut.any():
                state._line(ax, name, velocity[cut], np.where(spec.good, values, np.nan)[cut])
        ax.set_xlim(low, high)
        ax.set_ylim(-0.1, 1.3 * float(np.nanmax(spec.cont[cut])) if cut.any() else 1.3)
        ax.axvline(0, color="grey", lw=0.5, ls=":")
        name = f"{ion_name(line.element, line.level)} {line.wave:.1f}"
        ax.text(0.01, 0.08, name, transform=ax.transAxes, fontsize=8, color=state.colour(1))
        ax.tick_params(labelsize=7)
    axes[0].set_xlabel("Velocity (km/s)")


def estimate_line(spec: Spectrum, line: Line, wave: float) -> tuple[float, float]:
    """Column density (log) and Doppler parameter from depth and half width near ``wave``."""
    k = int(np.abs(spec.wave - wave).argmin())
    ratio = np.clip(spec.flux / np.where(spec.cont > 0, spec.cont, 1), 0.01, 0.99)
    tau = -np.log(ratio)
    peak = float(np.mean(tau[max(0, k - 1) : k + 2]))
    i, j = k, k
    while i > 0 and tau[i] > 0.5 * peak:
        i -= 1
    while j < len(tau) - 1 and tau[j] > 0.5 * peak:
        j += 1
    half = 0.5 * (spec.wave[j] - spec.wave[i]) / wave * C_KMS
    if spec.resolution.specified and not spec.resolution.is_pixel:
        fwhm = float(spec.resolution.fwhm_velocity(wave))
        half = np.sqrt(max(half**2 - (0.5 * fwhm) ** 2, (0.25 * half) ** 2))
    b = max(half / np.sqrt(np.log(2)), 1.0)
    return float(np.log10(peak * b / (TAU0 * line.f * line.wave))), float(b)


def read_line_list(path: str | Path, table: AtomTable) -> list[Line]:
    """Read ion and approximate wavelength pairs, one per line."""
    lines = []
    for raw in Path(path).read_text().splitlines():
        tokens = raw.split()
        if len(tokens) < 2 or tokens[0][0] in "!#":
            continue
        element, level, rest = pop_ion(tokens)
        lines.append(table.nearest(element, level, to_float(rest[0]) if rest else None))
    return lines
