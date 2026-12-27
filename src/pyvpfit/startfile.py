"""Reading fit start files in either of the two classic layouts.

*fort.13* style: ``*`` separators, then ``ion logN z b [x4] [bturb T region]``.
*fort.26* style: ``%%`` region lines, then ``ion z err b err logN err [x4 err] region``.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field, replace
from pathlib import Path

from .atomdata import SPECIAL, is_number, pop_ion, to_float

_TAGGED = re.compile(r"([+-]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?)([A-Za-z%]{0,2})")
_KINDS = {"<>": "cont", "__": "zero", ">>": "shift", "~~": "distort"}


@dataclass
class Component:
    """One entry of the fitted model, with tie/fix flags and error estimates.

    ``kind`` is ``line`` for real ions and ``cont``, ``zero`` or ``shift`` for the
    special ``<>``, ``__`` and ``>>`` entries, and ``distort`` for ``~~``. ``N`` is a (log)
    column density for lines, a level for ``<>`` and ``__``, and a slope in km/s/A for ``~~``.
    """

    element: str
    level: str
    N: float
    z: float
    b: float
    x4: float = 0.0
    tN: str = ""
    tz: str = ""
    tb: str = ""
    tx: str = ""
    bturb: float = 0.0
    temp: float = 0.0
    region: int = 0
    eN: float = 0.0
    ez: float = 0.0
    eb: float = 0.0
    ex: float = 0.0
    ebturb: float = 0.0
    etemp: float = 0.0
    solved_temp: bool = False
    note: str = ""

    @property
    def kind(self) -> str:
        return _KINDS.get(self.element, "line")

    @property
    def ion(self) -> tuple[str, str]:
        return self.element, self.level

    def copy(self, **changes) -> Component:
        return replace(self, **changes)


@dataclass
class RegionSpec:
    """A fitting region: spectrum file, spectrum number, wavelength limits, options."""

    filename: str
    order: int
    low: float
    high: float
    options: dict[str, str] = field(default_factory=dict)

    def option_text(self) -> str:
        return " ".join(f"{k}={v}" for k, v in self.options.items())


@dataclass
class FitSet:
    """Regions and starting components that are fitted together."""

    regions: list[RegionSpec] = field(default_factory=list)
    components: list[Component] = field(default_factory=list)


def tagged(token: str) -> tuple[float, str]:
    """Split ``2.765821aa`` into its value and its tie/fix flag."""
    match = _TAGGED.fullmatch(token)
    if not match:
        raise ValueError(f"cannot interpret {token!r} as a parameter value")
    return to_float(match.group(1)), match.group(2)


def _number(tokens: list[str], index: int, default: float = 0.0) -> float:
    if index < len(tokens) and is_number(tokens[index]):
        return to_float(tokens[index])
    return default


def parse_region(raw: str) -> RegionSpec:
    text = raw.split("!")[0].replace(",", " ").strip()
    if text.startswith("%%"):
        text = text[2:]
    tokens = text.split()
    if len(tokens) < 4:
        raise ValueError(f"bad region line: {raw.strip()!r}")
    options = {}
    for token in tokens[4:]:
        if "=" in token:
            key, value = token.split("=", 1)
            options[key] = value
    return RegionSpec(tokens[0], int(float(tokens[1])), to_float(tokens[2]), to_float(tokens[3]), options)


def parse_component13(raw: str, novars: int = 3) -> Component:
    element, level, rest = pop_ion(raw.split("!")[0].replace(",", " ").split())
    if len(rest) < 3:
        raise ValueError(f"bad parameter line: {raw.strip()!r}")
    (column, tn), (z, tz), (b, tb) = (tagged(t) for t in rest[:3])
    rest = rest[3:]
    x4, tx = 0.0, ""
    if novars > 3 and rest:
        x4, tx = tagged(rest[0])
        rest = rest[1:]
    return Component(
        element,
        level,
        column,
        z,
        b,
        x4,
        tn,
        tz,
        tb,
        tx,
        bturb=_number(rest, 0),
        temp=_number(rest, 1),
        region=int(_number(rest, 2)),
    )


def parse_component26(raw: str) -> Component:
    main, _, extra = raw.split("!")[0].partition("[")
    element, level, rest = pop_ion(main.replace(",", " ").split())
    if len(rest) < 5:
        raise ValueError(f"bad parameter line: {raw.strip()!r}")
    z, tz = tagged(rest[0])
    b, tb = tagged(rest[2])
    column, tn = tagged(rest[4])
    comp = Component(
        element,
        level,
        column,
        z,
        b,
        tN=tn,
        tz=tz,
        tb=tb,
        ez=_number(rest, 1),
        eb=_number(rest, 3),
        eN=_number(rest, 5),
    )
    rest = rest[6:]
    if len(rest) >= 2:
        comp.x4, comp.tx = tagged(rest[0])
        comp.ex = _number(rest, 1)
        rest = rest[2:]
    comp.region = int(_number(rest, 0))
    tail = extra.split()
    comp.bturb, comp.ebturb = _number(tail, 0), _number(tail, 1)
    comp.temp, comp.etemp = _number(tail, 2), _number(tail, 3)
    return comp


def read_start(path: str | Path, novars: int = 3) -> list[FitSet]:
    """Read every fit set in a start file, detecting the layout automatically."""
    return parse_start(Path(path).read_text(errors="replace"), novars)


def parse_start(text: str, novars: int = 3) -> list[FitSet]:
    sets: list[FitSet] = []
    current = FitSet()
    in_components = False
    style = ""

    def finish() -> None:
        nonlocal current, in_components
        if current.regions:
            sets.append(current)
        current, in_components = FitSet(), False

    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            finish()
        elif line[0] == "!" or (line[0] == "#"):
            continue
        elif line.startswith("%%"):
            style = "26"
            if in_components:
                finish()
            current.regions.append(parse_region(line))
        elif line[0] == "*":
            style = "13"
            if in_components:
                finish()
            elif current.regions:
                in_components = True
        elif style == "13" and not in_components:
            current.regions.append(parse_region(line))
        else:
            in_components = True
            parse = parse_component26 if style == "26" else None
            current.components.append(parse(line) if parse else parse_component13(line, novars))
    finish()
    return sets


def read_components(path: str | Path, style: str = "26", novars: int = 3) -> list[Component]:
    """Read only the component lines of a file, ignoring regions and comments."""
    comps = []
    for raw in Path(path).read_text(errors="replace").splitlines():
        line = raw.strip()
        if not line or line[0] in "!#*" or line.startswith("%%"):
            continue
        tokens = line.split()
        if style == "13" and len(tokens) > 3 and tokens[0][:2] not in SPECIAL and "." in tokens[0]:
            continue  # a region line
        comps.append(parse_component13(line, novars) if style == "13" else parse_component26(line))
    return comps
