"""Plot commands and drawing, using matplotlib in place of PGPLOT."""

from __future__ import annotations

import shlex
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from .atomdata import AtomTable, is_number, pop_ion, to_float
from .constants import C_KMS
from .spectrum import Spectrum
from .theme import Palette, palette, theme_name

STYLES = {1: "-", 2: "--", 3: "-.", 4: ":", 5: (0, (6, 2, 1, 2, 1, 2, 1, 2))}
STYLE_NAMES = {"co": 1, "da": 2, "dd": 3, "do": 4, "ds": 5}
CURVES = {
    "da": "data",
    "er": "error",
    "rm": "rms",
    "co": "cont",
    "ax": "axes",
    "ti": "ticks",
    "re": "residual",
    "fi": "region",
}

HELP = """ format is cc.. a..a b..b ...
 sc - set scale; lo - low chan; hi - high chan
 sn - y minimum, sx - y maximum; ln, hx - channel limits, also used for y scaling
 ym (yn) - min y; yx - max y; yb - default baseline
 al(l) - plot all; co(ntinuum); er(ror); rm(s array); sp - spectrum only
 re(sidual) p1 p2 - overplot residuals, scale p1, vertical shift p2
 no co (er, rm, re, da) - do not plot continuum (etc)
 wl - low wavelength; wh - high wavelength (wn, wx scale ranges also)
 nu(ll) - no plot; nx - plots/page in x; ny - plots/page in y
 la(bel) x y title; ca(ption) text; te(xt) string x y; ch(aracter) size
 ov # - overplot (bias=#)
 at - set attributes (type at for help)
 tf - tick marks from file; gk - Greek symbols over ticks; ng - numbers
 ns - no symbols; tl - tick top, length (fractions of y range)
 ve - velocity limits; wc - ion and wavelength of zero velocity; rz - reference redshift
 wa - plot on a wavelength scale
 as - ASCII to fort.17 (toggles back to plotting)
 zs - suppress zero lines; zx - x=0 line; zy - y=0 line; zb - both
 cm (n) - cursor style; fx (or an) file - annotate from file (fx ? for help)
 th - theme: light or dark
 pg dev - plot device; qu(it) - leave without plotting
 <CR> - plot"""
AT_HELP = """  at (curve) (attribute) (value)
  curve = data, error, rms, continuum, axes, ticks, residual, (fit region)
  attribute = colour, style, width of lines
  style: co(ntinuous), da(sh), do(ts), dd (=dot-dash), ds, or a number 1-5
  attribute = type, value = curve or hist"""
FX_HELP = """ plot annotation: available options:
 arrow x1 y1 x2 y2 (fstyle, angle, barb)
 chsf i1: set font 1=normal, 2=rm, 3=it, 4=sc
 chsh r1: set character height = r1*normal
 color (or colour) i1: set colour index
 line x1 y1 x2 y2: draw a line from (x1,y1) to (x2,y2)
 linz z1 y1 z2 y2: the same, with redshifts converted to velocities
 point (or pt) x y symbol#: single marker
 style i1: line style
 text x y angle just text_string: write text
 width (or thickness) i1: line width"""


@dataclass
class Curve:
    colour: int
    style: int = 1
    width: float = 1.0
    hist: bool = False


@dataclass
class PlotState:
    """Everything set by plot commands; it persists from one plot to the next."""

    show: set[str] = field(default_factory=lambda: {"data", "error"})
    curves: dict[str, Curve] = field(
        default_factory=lambda: {
            "data": Curve(1),
            "error": Curve(2),
            "rms": Curve(15),
            "cont": Curve(3),
            "axes": Curve(1),
            "ticks": Curve(5),
            "residual": Curve(11),
            "region": Curve(7),
        }
    )
    low: float | None = None
    high: float | None = None
    ymin: float | None = None
    ymax: float | None = None
    base: float = 0.0
    scale: float = 1.0
    overplot: float | None = None
    residual: tuple[float, float] = (1.0, 0.0)
    labels: list[str] = field(default_factory=lambda: ["Wavelength (Å)", "Flux", ""])
    texts: list[tuple[str, float, float, int]] = field(default_factory=list)
    charsize: float = 1.0
    layout: tuple[int, int] = (1, 1)
    velocity: tuple[float, float] | None = None
    zed: float = 0.0
    centre: tuple[str, str, float] | None = None
    zero_x: bool = False
    zero_y: bool = True
    tick_label: str = "number"
    tick_top: float = 0.95
    tick_length: float = 0.05
    tick_file: str | None = None
    ascii: bool = False
    annotate: str | None = None
    device: str | None = None
    cancelled: bool = False
    theme: str = field(default_factory=theme_name)

    def command(
        self, raw: str, spec: Spectrum | None, table: AtomTable | None, say: Callable[[str], None] = print
    ) -> None:
        """Apply one plot command. Two letters are significant."""
        try:
            tokens = shlex.split(raw.replace(",", " "))
        except ValueError:
            tokens = raw.replace(",", " ").split()
        if not tokens:
            return
        key, args = tokens[0].lower()[:2], tokens[1:]
        nums = [to_float(t) for t in args if is_number(t)]
        first = nums[0] if nums else None
        if raw.strip().startswith("?") or key == "he":
            say(HELP)
        elif key == "sc":
            self.scale = first or 1.0
        elif key in ("lo", "ln", "hi", "hx"):
            if spec is not None and first is not None:
                wave = float(spec.wave[int(np.clip(first - 1, 0, len(spec) - 1))])
                self.velocity = None
                if key[0] == "l":
                    self.low = wave
                else:
                    self.high = wave
        elif key in ("wl", "wn"):
            self.low, self.velocity = first, None
        elif key in ("wh", "wx"):
            self.high, self.velocity = first, None
        elif key in ("ym", "yn", "sn"):
            self.ymin = first
        elif key in ("yx", "sx"):
            self.ymax = first
        elif key == "yb":
            self.base = first or 0.0
        elif key == "al":
            self.show |= {"data", "error", "cont"}
        elif key == "co":
            self.show |= {"data", "cont"}
        elif key == "er":
            self.show |= {"data", "error"}
        elif key == "rm":
            self.show.add("rms")
        elif key == "re":
            self.show.add("residual")
            self.residual = (nums[0] if nums else 1.0, nums[1] if len(nums) > 1 else 0.0)
        elif key == "sp":
            self.show = {"data"}
        elif key == "no" and args:
            self.show.discard(CURVES.get(args[0][:2].lower(), ""))
        elif key in ("nu", "qu"):
            self.cancelled = True
        elif key == "nx" and first:
            self.layout = (int(first), self.layout[1])
        elif key == "ny" and first:
            self.layout = (self.layout[0], int(first))
        elif key == "la":
            self.labels = (args + ["", "", ""])[:3]
        elif key == "ca":
            self.labels[2] = " ".join(args)
        elif key == "te" and len(args) >= 3:
            colour = int(to_float(args[3])) if len(args) > 3 else 1
            self.texts.append((args[0], to_float(args[1]), to_float(args[2]), colour))
        elif key == "ch":
            self.charsize = first or 1.0
        elif key == "ov":
            self.overplot = first or 0.0
        elif key == "at":
            self._attribute(args, say)
        elif key == "tf" and args:
            self.tick_file = args[0]
        elif key in ("gk", "ng", "ns"):
            self.tick_label = {"gk": "greek", "ng": "number", "ns": ""}[key]
        elif key == "tl" and nums:
            self.tick_top = nums[0]
            self.tick_length = nums[1] if len(nums) > 1 else self.tick_length
        elif key == "ve" and len(nums) > 1:
            self.velocity = (nums[0], nums[1])
        elif key == "rz":
            self.zed = first or 0.0
        elif key == "wc" and args and table is not None:
            element, level, rest = pop_ion(args)
            near = to_float(rest[0]) if rest else None
            line = table.nearest(element, level, near)
            self.centre = (element, level, line.wave)
        elif key == "wa":
            self.velocity = None
        elif key == "as":
            self.ascii = not self.ascii
            say("  ASCII output (fort.17)" if self.ascii else "  plot output")
        elif key in ("zs", "zx", "zy", "zb"):
            self.zero_x, self.zero_y = key in ("zx", "zb"), key in ("zy", "zb")
        elif key in ("fx", "an") and args:
            if args[0] == "?":
                say(FX_HELP)
            else:
                self.annotate = args[0]
        elif key == "pg" and args:
            self.device = args[0]
        elif key == "th" and args:
            try:
                self.theme = theme_name(args[0])
            except ValueError as err:
                say(f" {err}")
        elif key != "cm":
            say(f" {raw.strip()}: not recognized (he for a list)")

    def _attribute(self, args: list[str], say: Callable[[str], None]) -> None:
        if len(args) < 3 or args[0][:2].lower() not in CURVES:
            say(AT_HELP)
            return
        curve = self.curves[CURVES[args[0][:2].lower()]]
        what, value = args[1][:2].lower(), args[2].lower()
        if what == "co":
            curve.colour = int(to_float(value)) % 16
        elif what == "st":
            curve.style = int(to_float(value)) if is_number(value) else STYLE_NAMES.get(value[:2], 1)
        elif what == "wi":
            curve.width = to_float(value)
        elif what == "ty":
            curve.hist = value.startswith("h")

    def presets(self, commands: list[str], path: str | None = None) -> None:
        """Apply the ``at`` lines of the setup file and the ``$VPFPLOTS`` file."""
        if path and Path(path).is_file():
            commands = commands + Path(path).read_text().splitlines()
        for raw in commands:
            if raw.strip() and raw.strip()[0] not in "!#":
                self.command(raw, None, None, lambda _text: None)

    # ---- drawing --------------------------------------------------------------------

    @property
    def colours(self) -> Palette:
        return palette(self.theme)

    def colour(self, index: int) -> str:
        """A PGPLOT colour index in the current theme."""
        return self.colours.indices[index % 16]

    def paint(self, ax) -> None:
        """Give the page and axes the colours of the theme."""
        ink = self.colour(1)
        ax.figure.set_facecolor(self.colour(0))
        ax.set_facecolor(self.colour(0))
        ax.tick_params(colors=ink)
        for spine in ax.spines.values():
            spine.set_edgecolor(ink)
        for text in (ax.xaxis.label, ax.yaxis.label, ax.title):
            text.set_color(ink)

    def velocity_centre(self) -> float:
        rest = self.centre[2] if self.centre else 1215.6701
        return rest * (1 + self.zed)

    def draw(self, ax, spec: Spectrum, ticks: list[tuple[float, str]] | None = None) -> None:
        """Draw the spectrum and annotations on a matplotlib axes."""
        self.paint(ax)
        x = spec.wave
        low, high = self.low or x[0], self.high or x[-1]
        if self.velocity:
            x = C_KMS * (x / self.velocity_centre() - 1)
            low, high = self.velocity
        keep = (x >= low) & (x <= high)
        bias = self.overplot or 0.0
        for name, values in (("rms", spec.rms), ("error", spec.err), ("data", spec.flux), ("cont", spec.cont)):
            if name in self.show and keep.any():
                self._line(ax, name, x[keep], np.asarray(values)[keep] + bias)
        good = spec.good & keep
        if "residual" in self.show and good.any():
            size, move = self.residual
            unit = 0.05 * size
            res = (spec.flux - spec.cont)[good] / spec.rms[good]
            self._line(ax, "residual", x[good], res * unit + move)
            for level in (-unit, unit):
                ax.axhline(level + move, color=self.colour(self.curves["residual"].colour), lw=0.5)
        top = float(np.nanmax(spec.flux[good])) if good.any() else 1.0
        if "cont" in self.show and good.any():
            top = max(top, float(spec.cont[good].max()))
        ymin = (
            self.ymin
            if self.ymin is not None
            else min(self.base, float(np.nanmin(spec.flux[good])) if good.any() else 0)
        )
        ymax = self.ymax if self.ymax is not None else 1.1 * top / self.scale + bias
        if self.overplot is None or not ax.lines:
            ax.set_xlim(low, high)
        ax.set_ylim(ymin, ymax)
        if self.zero_y:
            ax.axhline(0, color="grey", lw=0.5)
        if self.zero_x:
            ax.axvline(0, color="grey", lw=0.5)
        for wave, label in (ticks or []) + self._file_ticks():
            at = C_KMS * (wave / self.velocity_centre() - 1) if self.velocity else wave
            if low <= at <= high:
                self._tick(ax, at, label)
        size = 10 * self.charsize
        xlabel = "Velocity (km/s)" if self.velocity and self.labels[0].startswith("Wavelength") else self.labels[0]
        ax.set_xlabel(xlabel, fontsize=size)
        ax.set_ylabel(self.labels[1], fontsize=size)
        ax.set_title(self.labels[2], fontsize=size)
        ax.tick_params(labelsize=0.9 * size)
        for string, tx, ty, colour in self.texts:
            ax.text(tx, ty, string, color=self.colour(colour), fontsize=size)
        if self.annotate and Path(self.annotate).is_file():
            self._annotate(ax, Path(self.annotate).read_text(), size)

    def _line(self, ax, name: str, x, y) -> None:
        c = self.curves[name]
        ax.plot(
            x,
            y,
            color=self.colour(c.colour),
            ls=STYLES.get(c.style, "-"),
            lw=0.8 * c.width,
            drawstyle="steps-mid" if c.hist else "default",
            label=name,
        )

    def _tick(self, ax, x: float, label: str) -> None:
        colour = self.colour(self.curves["ticks"].colour)
        transform = ax.get_xaxis_transform()
        ax.plot([x, x], [self.tick_top - self.tick_length, self.tick_top], color=colour, lw=1, transform=transform)
        if self.tick_label and label:
            if self.tick_label == "greek" and label.isdigit():
                label = "αβγδεζηθικλμνξοπρστυφχψω"[min(int(label), 24) - 1]
            ax.text(x, self.tick_top + 0.005, label, color=colour, transform=transform, ha="center", fontsize=7)

    def _file_ticks(self) -> list[tuple[float, str]]:
        marks = []
        if self.tick_file and Path(self.tick_file).is_file():
            for raw in Path(self.tick_file).read_text().splitlines():
                tokens = raw.split()
                if tokens and is_number(tokens[0]):
                    marks.append((to_float(tokens[0]), " ".join(tokens[1:])))
        return marks

    def _annotate(self, ax, text: str, size: float) -> None:
        colour, style, width, height, family = self.colour(1), "-", 1.0, 1.0, "sans-serif"
        for raw in text.splitlines():
            tokens = raw.split()
            if not tokens or tokens[0][0] in "!#":
                continue
            key, args = tokens[0].lower(), tokens[1:]
            if key in ("color", "colour"):
                colour = self.colour(int(args[0]))
            elif key == "style":
                style = STYLES.get(int(args[0]), "-")  # type: ignore[assignment]
            elif key in ("width", "thickness"):
                width = float(args[0])
            elif key == "chsh":
                height = float(args[0])
            elif key == "chsf":
                family = "sans-serif" if args[0] == "1" else "serif"
            elif key == "text":
                tx, ty, angle, just = (float(a) for a in args[:4])
                align = "left" if just < 0.25 else "center" if just < 0.75 else "right"
                ax.text(
                    tx,
                    ty,
                    " ".join(args[4:]),
                    rotation=angle,
                    ha=align,
                    color=colour,
                    fontsize=size * height,
                    family=family,
                )
            elif key in ("line", "linz", "arrow"):
                x1, y1, x2, y2 = (float(a) for a in args[:4])
                if key == "linz":
                    x1, x2 = (C_KMS * ((1 + z) / (1 + self.zed) - 1) for z in (x1, x2))
                if key == "arrow":
                    ax.annotate("", (x2, y2), (x1, y1), arrowprops={"arrowstyle": "->", "color": colour, "lw": width})
                else:
                    ax.plot([x1, x2], [y1, y2], color=colour, ls=style, lw=width)
            elif key in ("point", "pt"):
                markers = {0: "s", 1: ".", 2: "+", 3: "*", 4: "o", 5: "x", 7: "^", 17: "o"}
                ax.plot(
                    float(args[0]),
                    float(args[1]),
                    marker=markers.get(int(args[2]) if len(args) > 2 else 2, "+"),
                    color=colour,
                )

    def write_ascii(self, spec: Spectrum, path: str = "fort.17", ticks=None) -> None:
        low, high = self.low or spec.wave[0], self.high or spec.wave[-1]
        keep = (spec.wave >= low) & (spec.wave <= high)
        with open(path, "a") as out:
            np.savetxt(out, np.column_stack([spec.wave, spec.flux, spec.err, spec.cont])[keep], fmt="%.10g")
            for wave, label in ticks or []:
                out.write(f"!{wave:16.5f}  {label}\n")


class Plotter:
    """Owns the matplotlib figure: panels per page, devices and hard copies."""

    def __init__(self) -> None:
        self.fig: Any = None
        self.axes: list = []
        self.count = 0
        self.saved = 0

    def close(self) -> None:
        import matplotlib.pyplot as plt

        if self.fig is not None:
            plt.close(self.fig)
        self.fig, self.axes, self.count = None, [], 0

    def axes_for(self, state: PlotState):
        import matplotlib.pyplot as plt

        nx, ny = state.layout
        if self.fig is not None and state.overplot is not None:
            return self.axes[(self.count - 1) % len(self.axes)]
        if self.fig is None or len(self.axes) != nx * ny:
            self.close()
            self.fig, axes = plt.subplots(ny, nx, figsize=(9, 5.5), squeeze=False)
            self.axes = list(axes.ravel())
        elif self.count % len(self.axes) == 0:
            for ax in self.axes:
                ax.clear()
        ax = self.axes[self.count % len(self.axes)]
        self.count += 1
        return ax

    def show(self, state: PlotState, say: Callable[[str], None] = print) -> None:
        """Display on screen, or save if the device names a file."""
        import matplotlib
        import matplotlib.pyplot as plt

        assert self.fig is not None
        self.fig.tight_layout()
        path = device_path(state.device)
        if path is None and matplotlib.get_backend().lower() in ("agg", "pdf", "svg", "ps"):
            self.saved += 1
            path = f"pyvpfit_plot{self.saved:03d}.png"  # no display available
        if path:
            self.fig.savefig(path, dpi=150)
            say(f" Plot written to {path}")
        elif "inline" in matplotlib.get_backend().lower():
            from IPython.display import display

            display(self.fig)
            self.close()  # or the notebook would show it again at the end of the cell
        else:
            plt.show(block=False)
            plt.pause(0.05)


def file_only() -> bool:
    """True if matplotlib has no window that reacts to the mouse: a script without a screen, or a notebook."""
    import matplotlib

    name = matplotlib.get_backend().lower()
    return name in ("agg", "pdf", "svg", "ps", "cairo") or "inline" in name


def device_path(device: str | None) -> str | None:
    """Translate a PGPLOT-style device (``out.ps/cps``, ``/xw``) into a filename."""
    if not device:
        return None
    name, _, kind = device.rpartition("/")
    if not name and "." in kind and not device.startswith("/"):
        return kind
    kind = kind.lower()
    suffix = {
        "ps": ".ps",
        "cps": ".ps",
        "vps": ".ps",
        "vcps": ".ps",
        "png": ".png",
        "pdf": ".pdf",
        "svg": ".svg",
        "gif": ".png",
    }.get(kind)
    if suffix is None:
        return device if name and "." in kind else None
    name = name or "pgplot"
    return name if Path(name).suffix else name + suffix
