"""The setup parameter file (``$VPFSETUP``, normally ``vp_setup.dat``)."""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path

from .atomdata import is_number, pop_ion, to_float

#: Options that are read but change nothing; the user is told so


@dataclass
class Setup:
    """Every option that the setup file can change, with its default value."""

    lastchtied: str = "z"
    novars: int = 3
    # parameter limits: (metals, H I)
    bvalmin: tuple[float, float] = (0.2, 0.2)
    bvalmax: tuple[float, float] = (1000.0, 1000.0)
    cvalmin: float = 5.0
    cvalmax: float = 30.0
    cvaldrop: float = 8.0
    bltdrop: float = 0.050001
    clogltdrop: float = 14.0
    bgtdrop: float = 1.0e5
    colglo: float = 0.0
    fcollallzn: tuple[float, float] | None = None
    llscol: float = 15.0
    zerolevels: tuple[float, float] | None = None
    contlevels: tuple[float, ...] | None = None
    sigscalemult: float = 1.0
    sigscale: float | None = None
    # iteration control
    chisqthres: tuple[float, float, float] = (1e-3, 4.0, 1e-2)
    minitn: int = 0
    maxitn: int = 125
    fdbstep: float = 0.0
    fdclog: float = 0.0
    fdclin: float = 0.0
    fdzstep: float = 0.0
    fd4vst: float = 0.0
    lognscale: float = 1.0
    facnscale: float = 1e-14
    thunit: float = 1000.0
    daoaunit: float = 1.0
    dropmode: int = 1
    # automatic line addition and removal
    adsplit: float = 2.5
    maxadrem: int = 25
    absigp: float = 10.0
    adcontf: tuple[float, ...] | None = None
    adzerof: tuple[float, ...] | None = None
    akaike: bool = False
    guessline: tuple[str, str, float] = ("H", "I", 1215.67)
    xlinks: list[tuple[tuple[str, str], float, tuple[str, str], float]] = field(default_factory=list)
    turbulent: bool = False
    nofix: bool = False
    setspecchar: str = "S"
    # profiles
    nchext: int = 10
    nsubmin: int = 1
    nsubmax: int = 11
    nfwhmp: float = 7
    khspec: float | None = None  # off unless requested, as in VPFIT
    khform: str = "vpfit"  # or "standard": the textbook dispersion formula
    vpfitderivs: bool = False  # True: the approximate derivatives of VPFIT for tied widths and fixed lines
    exactdamping: bool = False  # True: exact speed of light in the damping parameter
    fbfn: tuple[str, float] | None = None
    distortion: tuple[float, list[str]] | None = None
    # output
    date: bool = False
    wr13s: str | None = None
    wr26s: str | None = None
    wr26prob: int = 0
    wr26fs: bool = False
    nopchan: int = 2
    vform: str = ""
    wrcitn: bool = False
    dots: int = 0
    verbose: int = 0
    pcvals: bool = False
    gcursor: bool = False
    plot_commands: list[str] = field(default_factory=list)
    unknown: list[str] = field(default_factory=list)  # lines with no effect in pyvpfit
    source: str = ""

    @classmethod
    def load(cls, path: str | os.PathLike | None = None) -> Setup:
        """Read ``path``, else ``$VPFSETUP``, else return the defaults."""
        path = path or os.environ.get("VPFSETUP")
        setup = cls()
        if path:
            setup.source = str(path)
            for raw in Path(path).read_text(errors="replace").splitlines():
                setup.apply(raw)
        return setup

    def apply(self, raw: str) -> None:
        """Interpret one line of a setup file."""
        tokens = raw.replace(",", " ").split()
        if not tokens or tokens[0][0] in "!#":
            return
        key = tokens[0].lower()
        args = tokens[1:]
        if key == "internal" and args:  # "internal lognscale 1.0" is an accepted long form
            key, args = args[0].lower(), args[1:]
        if key == "at":
            self.plot_commands.append(raw.strip())
            return
        nums: list[float] = []
        for token in args:
            if not is_number(token):
                break
            nums.append(to_float(token))
        first = nums[0] if nums else None
        if key in ("bvalmin", "bvalmax"):
            if nums:
                setattr(self, key, (nums[0], nums[1] if len(nums) > 1 else nums[0]))
        elif key in ("cvalmin", "cvalmax", "cvaldrop", "clogltdrop", "llscol"):
            if first is not None:
                setattr(self, key, _log_column(first))
        elif key == "lastchtied":
            self.lastchtied = args[0][0].lower()
        elif key == "setspecchar":
            self.setspecchar = args[0][0].upper()
        elif key == "chisqthres":
            old = self.chisqthres
            self.chisqthres = tuple(nums[:3] + list(old[len(nums[:3]) :]))  # type: ignore[assignment]
            if len(nums) > 3:
                self.minitn = int(nums[3])
            if len(nums) > 4 and nums[4] > 0:
                self.minitn = max(self.minitn, int(nums[4]))
        elif key == "fcollallzn":
            if first is not None:
                self.fcollallzn = (_log_column(first), nums[1] if len(nums) > 1 else 1e-4)
        elif key in ("zerolevels", "contlevels", "adcontf", "adzerof"):
            setattr(self, key, tuple(nums) or None)
        elif key == "khspec":
            self.khspec = 1e19 if first is None else (first if first > 25 else 10**first) if first else None
        elif key == "khform":
            self.khform = "standard" if args and args[0].lower().startswith("st") else "vpfit"
        elif key == "guessline":
            element, level, rest = pop_ion(args)
            wave = to_float(rest[0]) if rest and is_number(rest[0]) else 0.0
            self.guessline = (element, level, wave)
        elif key == "xlink":
            el1, lev1, rest = pop_ion(args)
            el2, lev2, rest2 = pop_ion(rest[1:])
            self.xlinks.append(((el1, lev1), to_float(rest[0]), (el2, lev2), to_float(rest2[0])))
        elif key in (
            "turbulent",
            "nofix",
            "akaike",
            "date",
            "wr26fs",
            "wrcitn",
            "pcvals",
            "gcursor",
            "exactdamping",
            "vpfitderivs",
        ):
            setattr(self, key, True)
        elif key in ("wr13s", "wr26s"):
            setattr(self, key, args[0] if args else None)
        elif key == "wr26prob":
            self.wr26prob = int(first) if first is not None else 1
        elif key == "vform":
            self.vform = "long" if args and args[0].lower() == "long" else "auto"
        elif key == "fbfn":
            self.fbfn = (args[0].lower(), nums_after(args, 1.0))
        elif key == "distortion":
            self.distortion = (first or 1e-3, [t for t in args if not is_number(t)])
        elif key == "ill-co":
            pass  # the damped solver is always on
        elif key == "debug":
            self.verbose = max(self.verbose, int(first or 0))
        elif first is not None and isinstance(getattr(self, key, None), (int, float, type(None))):
            current = getattr(self, key, "missing")
            if current == "missing":
                self.unknown.append(raw.strip())
            else:
                setattr(self, key, int(first) if isinstance(current, int) else first)
        elif key == "verbose":
            self.verbose = 1
        else:
            self.unknown.append(raw.strip())

    def b_limits(self, element: str, level: str) -> tuple[float, float]:
        which = 1 if (element, level) == ("H", "I") else 0
        return self.bvalmin[which], self.bvalmax[which]


def nums_after(tokens: list[str], default: float) -> float:
    """The first number in ``tokens``, or ``default``."""
    return next((to_float(t) for t in tokens if is_number(t)), default)


def _log_column(value: float) -> float:
    """Limits above 50 are linear column densities; smaller ones are already logs."""
    from math import log10

    return log10(value) if value > 50 else value
