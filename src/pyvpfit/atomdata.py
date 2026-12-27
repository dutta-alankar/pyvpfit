"""Atomic data tables (``atom.dat`` format) and ion-name handling."""

from __future__ import annotations

import os
import re
from dataclasses import dataclass
from importlib import resources
from pathlib import Path

SPECIAL = ("??", ">>", "<<", "<>", "__", "~~")
_NUMBER = re.compile(r"[+-]?(\d+\.?\d*|\.\d+)([eEdD][+-]?\d+)?")


def to_float(text: str) -> float:
    """Convert a number that may use a Fortran ``d`` exponent."""
    return float(re.sub("[dD]", "e", text))


def is_number(text: str) -> bool:
    return _NUMBER.fullmatch(text) is not None


def split_ion(name: str) -> tuple[str, str]:
    """Split an ion name into (element, level): ``SiIV`` -> ``('Si', 'IV')``.

    The level starts at the first capital letter after the first character. The
    molecules HD and CO are the only exceptions, as in the ``atom.dat`` convention.
    """
    name = name.replace(" ", "")
    if name[:2] in SPECIAL:
        return name[:2], ""
    if name[:2] in ("HD", "CO"):
        return name[:2], name[2:]
    for i, char in enumerate(name[1:], 1):
        if char.isupper():
            return name[:i], name[i:]
    return name, ""


def pop_ion(tokens: list[str]) -> tuple[str, str, list[str]]:
    """Take an ion, written with or without an internal space, off a token list."""
    element, level = split_ion(tokens[0])
    if not level and element not in SPECIAL and len(tokens) > 1 and tokens[1][0].isupper():
        return element, tokens[1], tokens[2:]
    return element, level, tokens[1:]


def ion_name(element: str, level: str) -> str:
    """Fixed-width printed form of an ion, e.g. ``'C IV'``."""
    return f"{element:<2}{level}"


@dataclass(frozen=True)
class Line:
    """One transition: wavelength (A), oscillator strength, damping, mass (amu), q."""

    element: str
    level: str
    wave: float
    f: float
    gamma: float
    mass: float
    q: float = 0.0


class AtomTable:
    """The list of known transitions, indexed by ion."""

    def __init__(self, lines: list[Line], source: str = ""):
        self.lines = lines
        self.source = source
        self._ions: dict[tuple[str, str], list[Line]] = {}
        self._mass: dict[str, float] = {}
        for line in lines:
            self._ions.setdefault((line.element, line.level), []).append(line)
            self._mass.setdefault(line.element, line.mass)

    @classmethod
    def load(cls, path: str | os.PathLike | None = None, short: bool = False) -> AtomTable:
        """Read a table from ``path``, else ``$ATOMDIR``, else the packaged data."""
        path = path or os.environ.get("ATOMDIR")
        if path:
            text = Path(path).read_text(errors="replace")
        else:
            path = "pyvpfit packaged data"
            text = (resources.files("pyvpfit") / "data" / "atom.dat").read_text()
        lines: list[Line] = []
        masses: dict[str, float] = {}
        for raw in text.splitlines():
            if short and raw.startswith("! -- Suppl"):
                break
            if not raw.strip() or raw.lstrip()[0] in "!#":
                continue
            if raw.split()[0].lower() == "end":
                break
            element, level, rest = pop_ion(raw.split())
            if len(rest) < 3 or not all(is_number(t) for t in rest[:3]):
                continue
            wave, f, gamma = (to_float(t) for t in rest[:3])
            mass = to_float(rest[3]) if len(rest) > 3 and is_number(rest[3]) else 0.0
            q = to_float(rest[4]) if mass and len(rest) > 4 and is_number(rest[4]) else 0.0
            if mass <= 0:
                mass = masses.get(element, 1.0)
            masses[element] = mass
            lines.append(Line(element, level, wave, f, gamma, mass, q))
        if not lines:
            raise ValueError(f"no atomic data found in {path}")
        return cls(lines, str(path))

    def ion(self, element: str, level: str) -> list[Line]:
        """All transitions of an ion, in table order."""
        return self._ions.get((element, level), [])

    def ions(self) -> list[tuple[str, str]]:
        """All ions in the table, in file order."""
        return list(dict.fromkeys((x.element, x.level) for x in self.lines))

    def __contains__(self, ion: tuple[str, str]) -> bool:
        return ion in self._ions

    def mass(self, element: str) -> float:
        return self._mass.get(element, 1.0)

    def nearest(self, element: str, level: str, wave: float | None = None) -> Line:
        """The ion's transition nearest ``wave``, or its first if none is given."""
        lines = self.ion(element, level)
        if not lines:
            raise KeyError(f"{ion_name(element, level)} is not in the atomic data table")
        return lines[0] if not wave else min(lines, key=lambda line: abs(line.wave - wave))
