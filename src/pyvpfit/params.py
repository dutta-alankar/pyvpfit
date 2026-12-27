"""Mapping between free fit variables and the parameters of every component.

Flags after a parameter value control it. An upper-case flag with no lower-case
partner fixes the value; with a partner it ties the value to that reference. Flags
whose first letter comes after ``lastchtied`` switch on summed column densities,
common abundance patterns (``%``) and simultaneous turbulent/thermal broadening.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .atomdata import AtomTable, pop_ion
from .constants import C_KMS, THERMAL
from .setupfile import Setup
from .startfile import Component


@dataclass
class Variable:
    """One free variable. ``target`` says where its value and error are reported."""

    kind: str  # N, z, b, x4, bturb, temp, lawA, lawB
    comp: int
    value: float
    step: float
    low: float = -np.inf
    high: float = np.inf
    max_step: float = np.inf


@dataclass
class Values:
    """Physical parameters of every component for one set of variable values."""

    N: np.ndarray
    z: np.ndarray
    b: np.ndarray
    x4: np.ndarray
    bturb: dict[int, float] = field(default_factory=dict)
    temp: dict[int, float] = field(default_factory=dict)


def _is_ref(flag: str) -> bool:
    return bool(flag) and flag[0].islower()


def _is_upper(flag: str) -> bool:
    return bool(flag) and flag[0].isupper()


class ParameterMap:
    """Works out which parameters vary, and expands variables into all parameters."""

    def __init__(self, comps: list[Component], table: AtomTable, setup: Setup, log_n: bool = True):
        self.comps = comps
        self.table = table
        self.setup = setup
        self.log_n = log_n
        self.variables: list[Variable] = []
        n = len(comps)
        self._base = Values(
            np.array([c.N for c in comps], float),
            np.array([c.z for c in comps], float),
            np.array([c.b for c in comps], float),
            np.array([c.x4 for c in comps], float),
        )
        self._free: list[tuple[int, str, int]] = []  # (variable, kind, component)
        self._same: list[tuple[str, int, int, float]] = []  # (kind, comp, reference, offset or factor)
        self._sums: list[list[int]] = []
        self._ratios: list[tuple[list[int], list[int]]] = []
        self._mixed: list[tuple[int, int, list[int]]] = []  # bturb var, T var, components
        self._laws: list[tuple[int, int, list[int]]] = []
        self._thermal: list[tuple[int, int, float, float]] = []  # comp, ref, fixed T, fixed bturb
        self._derived_errors: set[tuple[str, int]] = set()
        if n:
            self._build_columns()
            self._build_simple("z")
            self._build_widths()
            self._build_simple("x4")

    # ---- construction -------------------------------------------------------------

    def _add(self, kind: str, comp: int, value: float) -> int:
        self.variables.append(self._variable(kind, comp, value))
        return len(self.variables) - 1

    def _variable(self, kind: str, i: int, value: float) -> Variable:
        s, c = self.setup, self.comps[i]
        special = c.kind != "line"
        if kind == "N":
            if c.kind == "distort":
                return Variable(kind, i, value, s.distortion[0] if s.distortion else 1e-3)
            if special:
                limits = {"cont": s.contlevels, "zero": s.zerolevels}.get(c.kind) or (-np.inf, np.inf)
                return Variable(kind, i, value, 1e-3, limits[0], limits[1], 0.5)
            if self.log_n:
                step = (s.fdclog if s.fdclog > 0 else 2e-3) / abs(s.lognscale or 1.0)
                return Variable(kind, i, value, step, s.cvalmin, s.cvalmax, 1.0)
            step = s.fdclin if s.fdclin > 0 else 0.0
            scale = max(abs(value), 1e10)
            return Variable(kind, i, value, step or 5e-3 * scale, 10**s.cvalmin, 10**s.cvalmax, 5 * scale)
        if kind == "z":
            width = max(self._base.b[i], 1.0) if not special else 10.0
            step = min(1e-6, 0.02 * width / C_KMS * (1 + value))
            if s.fdzstep > 0:
                step = min(s.fdzstep, step)
            return Variable(kind, i, value, step, max_step=2 * width / C_KMS * (1 + value))
        if kind == "b":
            if special:
                limits = (-np.inf, np.inf)
                if c.kind == "cont" and s.contlevels and len(s.contlevels) >= 4:
                    limits = s.contlevels[2:4]
                return Variable(kind, i, value, 0.05 if c.kind == "shift" else 0.1, *limits)
            low, high = s.b_limits(*c.ion)
            step = s.fdbstep if s.fdbstep > 0 else 0.01 * max(value, 0.5)
            return Variable(kind, i, value, step, low, high, max(value, 2.0))
        if kind == "x4":
            unit = s.daoaunit
            return Variable(kind, i, value, s.fd4vst if s.fd4vst > 0 else 1e-6 / unit, max_step=1e-3 / unit)
        if kind == "bturb":
            high = s.b_limits(*c.ion)[1]
            return Variable(kind, i, value, 0.01 * max(value, 0.5), 0.0, high, max(value, 2.0))
        if kind == "temp":  # internal units: thunit kelvin
            return Variable(kind, i, value, 0.01 * max(value, 0.1), 0.0, 1e7 / s.thunit, max(value, 5.0))
        return Variable(kind, i, value, 1e-3, 0.0 if kind == "lawB" else -np.inf, np.inf, 1.0)

    def _build_simple(self, name: str) -> None:
        flags = [getattr(c, "tz" if name == "z" else "tx") for c in self.comps]
        values = getattr(self._base, name)
        refs = {f.lower(): i for i, f in reversed(list(enumerate(flags))) if _is_ref(f)}
        for i, flag in enumerate(flags):
            if name == "x4" and self.setup.novars < 4:
                continue
            if name == "x4" and (self.comps[i].kind != "line" or not flag):
                continue  # a fourth parameter must be flagged q or m to vary
            ref = refs.get(flag.lower()) if flag else None
            if ref is None and _is_upper(flag):
                continue
            if ref is not None and ref != i:
                self._same.append((name, i, ref, 0.0))
                continue
            self._free.append((self._add(name, i, values[i]), name, i))

    def _special_letter(self, flag: str) -> bool:
        return bool(flag) and flag[0].isalpha() and flag[0].lower() > self.setup.lastchtied

    def _build_columns(self) -> None:
        comps, N = self.comps, self._base.N
        flags = [c.tN for c in comps]
        done: set[int] = set()
        i = 0
        previous_block: list[int] = []
        while i < len(comps):
            flag = flags[i]
            if _is_ref(flag) and self._special_letter(flag):
                block = [i]
                while block[-1] + 1 < len(comps) and flags[block[-1] + 1] == flag:
                    block.append(block[-1] + 1)
                self._add_sum(block)
                previous_block = block
                done.update(block)
                i = block[-1] + 1
            elif flag == "%":
                size = len(previous_block)
                block = list(range(i, min(i + size, len(comps))))
                if not size or len(block) != size:
                    raise ValueError("a '%' block must follow, and match in size, the block it is tied to")
                self._add_ratio(block, previous_block)
                done.update(block)
                i = block[-1] + 1
            else:
                i += 1
        refs = {f.lower(): i for i, f in reversed(list(enumerate(flags))) if _is_ref(f) and i not in done}
        offsets = self._abundance_offsets()
        for i, flag in enumerate(flags):
            if i in done:
                continue
            ref = refs.get(flag.lower()) if flag else None
            if ref is None and _is_upper(flag):
                continue
            if ref is not None and ref != i:
                if comps[i].kind != "line":
                    offset = 0.0
                elif self.log_n:
                    offset = offsets.get((comps[i].ion, flag, comps[i].tz), N[i] - N[ref])
                else:
                    offset = N[i] / N[ref]
                self._same.append(("N", i, ref, offset))
                continue
            self._free.append((self._add("N", i, N[i]), "N", i))

    def _abundance_offsets(self) -> dict:
        """Column density offsets from ``vp_abund.dat`` in the working directory."""
        path = Path("vp_abund.dat")
        offsets = {}
        if path.is_file():
            for raw in path.read_text().splitlines():
                tokens = raw.split()
                if len(tokens) >= 3 and tokens[0][0] not in "!#":
                    element, level, rest = pop_ion(tokens)
                    offsets[(element, level), rest[1], rest[2] if len(rest) > 2 else ""] = float(rest[0])
        return offsets

    def _lin(self, value):
        return 10.0 ** np.asarray(value) if self.log_n else np.asarray(value)

    def _unlin(self, value):
        value = np.maximum(value, 1.0)
        return np.log10(value) if self.log_n else value

    def _add_sum(self, block: list[int]) -> None:
        N = self._base.N
        rest = float(self._lin(N[block[1:]]).sum()) if len(block) > 1 else 0.0
        if self._lin(N[block[0]]) <= rest:  # the value given is that of the component itself
            N[block[0]] = self._unlin(self._lin(N[block[0]]) + rest)
        for i in block:
            self._free.append((self._add("N", i, N[i]), "N", i))
        self._sums.append(block)

    def _add_ratio(self, block: list[int], base: list[int]) -> None:
        N = self._base.N
        rest = float(self._lin(N[block[1:]]).sum()) if len(block) > 1 else 0.0
        if self._lin(N[block[0]]) <= rest:
            N[block[0]] = self._unlin(self._lin(N[block[0]]) + rest)
        self._free.append((self._add("N", block[0], N[block[0]]), "N", block[0]))
        self._ratios.append((block, base))

    def _build_widths(self) -> None:
        comps, b = self.comps, self._base.b
        flags = [c.tb for c in comps]
        groups: dict[str, list[int]] = {}
        for i, flag in enumerate(flags):
            if flag:
                groups.setdefault(flag.lower(), []).append(i)
        handled: set[int] = set()
        for flag, members in groups.items():
            refs = [i for i in members if _is_ref(flags[i])]
            if not refs or any(comps[i].kind != "line" for i in members):
                continue
            if self.setup.fbfn and flag == self.setup.fbfn[0] and len(members) > 2:
                self._add_law(members)
                handled.update(members)
            elif self._special_letter(flag):
                masses = {self._mass(i) for i in members}
                if len(masses) > 1:
                    self._add_mixed(refs, members)
                    handled.update(members)
        for i, flag in enumerate(flags):
            if i in handled:
                continue
            refs = [j for j in groups.get(flag.lower(), []) if _is_ref(flags[j])] if flag else []
            if not refs and _is_upper(flag):
                continue
            if refs and refs[0] != i:
                ref = refs[0]
                if comps[i].kind != "line":
                    self._same.append(("b", i, ref, 0.0))
                else:
                    self._thermal.append((i, ref, comps[ref].temp, comps[ref].bturb))
                continue
            self._free.append((self._add("b", i, b[i]), "b", i))

    def _mass(self, i: int) -> float:
        return self.table.mass(self.comps[i].element)

    def _add_mixed(self, refs: list[int], members: list[int]) -> None:
        """Solve for a turbulent width and a temperature common to all members."""
        b = self._base.b
        light = min(members if len(refs) < 2 else refs, key=self._mass)
        heavy = max(members if len(refs) < 2 else refs, key=self._mass)
        inverse = 1 / self._mass(light) - 1 / self._mass(heavy)
        temp = (b[light] ** 2 - b[heavy] ** 2) / (THERMAL * inverse) if inverse > 0 else 0.0
        first = self.comps[refs[0]]
        if first.temp > 1.0 and first.bturb > 0:
            temp = first.temp
        largest = 0.95 * b[heavy] ** 2 * self._mass(heavy) / THERMAL
        temp = float(np.clip(temp, 0.05 * largest, largest))
        turb = float(np.sqrt(b[heavy] ** 2 - THERMAL * temp / self._mass(heavy)))
        k = self._add("bturb", refs[0], turb)
        j = self._add("temp", refs[0], temp / self.setup.thunit)
        self._mixed.append((k, j, members))

    def _add_law(self, members: list[int]) -> None:
        """Constrain log b = A + B log N, with B >= 0, for flagged components."""
        logn = np.log10(self._lin(self._base.N[members]))
        logb = np.log10(self._base.b[members])
        slope = float(np.polyfit(logn, logb, 1)[0]) if np.ptp(logn) > 1e-6 else 0.0
        slope = max(slope, 0.0)
        a = self._add("lawA", members[0], float(np.mean(logb - slope * (logn - 13))))
        b = self._add("lawB", members[0], slope)
        self._laws.append((a, b, members))

    def equal_shift(self, k: int, centre: Values, moved: Values) -> None:
        """Give every width tied to variable ``k`` the same absolute change, as VPFIT's derivatives do.

        The true changes differ, because thermal widths scale with mass. VPFIT's error estimates, and where it
        stops (or fails to), show that it uses equal ones.
        """
        i = self.variables[k].comp
        if self.variables[k].kind != "b":
            return
        change = moved.b[i] - centre.b[i]
        for j, ref, _, _ in self._thermal:
            if ref == i:
                moved.b[j] = centre.b[j] + change

    # ---- use ----------------------------------------------------------------------

    @property
    def nfree(self) -> int:
        return len(self.variables)

    def start(self) -> np.ndarray:
        return self.clip(np.array([v.value for v in self.variables], float))

    def clip(self, x: np.ndarray) -> np.ndarray:
        low = np.array([v.low for v in self.variables])
        high = np.array([v.high for v in self.variables])
        return np.clip(x, low, high)

    def steps(self) -> np.ndarray:
        return np.array([v.step for v in self.variables])

    def max_steps(self) -> np.ndarray:
        return np.array([v.max_step for v in self.variables])

    def expand(self, x: np.ndarray, totals: bool = False) -> Values:
        """All component parameters for variable values ``x``.

        With ``totals`` the first member of a summed group keeps the total column
        density, as in the output files; otherwise it holds its own share.
        """
        base = self._base
        out = Values(base.N.copy(), base.z.copy(), base.b.copy(), base.x4.copy())
        for k, kind, i in self._free:
            getattr(out, kind)[i] = x[k]
        for kind, i, ref, offset in self._same:
            array = getattr(out, kind)
            if kind == "N" and not self.log_n and self.comps[i].kind == "line":
                array[i] = array[ref] * offset
            else:
                array[i] = array[ref] + offset
        for i, ref, temp, turb in self._thermal:
            b_ref, m_ref, m = out.b[ref], self._mass(ref), self._mass(i)
            if turb > 0:
                thermal2 = max(b_ref**2 - turb**2, 0.0) * m_ref / m
                out.b[i] = np.sqrt(turb**2 + thermal2)
            elif temp > 0:
                turb2 = max(b_ref**2 - THERMAL * temp / m_ref, 0.0)
                out.b[i] = np.sqrt(turb2 + THERMAL * temp / m)
            else:
                out.b[i] = b_ref * np.sqrt(m_ref / m)
        for kb, kt, members in self._mixed:
            turb, temp = x[kb], x[kt] * self.setup.thunit
            for i in members:
                low = self.setup.b_limits(*self.comps[i].ion)[0]
                out.b[i] = max(np.sqrt(turb**2 + THERMAL * temp / self._mass(i)), low)
                out.bturb[i], out.temp[i] = turb, temp
        totals_N = out.N.copy()
        for block in self._sums:
            rest = self._lin(out.N[block[1:]]).sum()
            share = max(self._lin(out.N[block[0]]) - rest, 1e-4 * self._lin(out.N[block[0]]))
            out.N[block[0]] = self._unlin(share)
        for block, base_block in self._ratios:
            total = self._lin(totals_N[block[0]])
            shares = self._lin(out.N[base_block])
            out.N[block] = self._unlin(shares * total / shares.sum())
            totals_N[block[1:]] = out.N[block[1:]]
        for ka, kb, members in self._laws:
            logn = np.log10(self._lin(out.N[members]))
            out.b[members] = 10 ** (x[ka] + x[kb] * (logn - 13))
        if totals:
            out.shares = out.N  # type: ignore[attr-defined]
            out.N = totals_N
        return out

    def to_components(self, x: np.ndarray, errors: np.ndarray | None = None) -> list[Component]:
        """Components carrying the fitted values and their error estimates."""
        values = self.expand(x, totals=True)
        shares = values.shares  # type: ignore[attr-defined]
        comps = []
        for i, c in enumerate(self.comps):
            comps.append(
                c.copy(
                    N=float(values.N[i]),
                    z=float(values.z[i]),
                    b=float(values.b[i]),
                    x4=float(values.x4[i]),
                    eN=0.0,
                    ez=0.0,
                    eb=0.0,
                    ex=0.0,
                    ebturb=0.0,
                    etemp=0.0,
                    note="",
                )
            )
        for block in self._sums + [b for b, _ in self._ratios]:
            if len(block) > 1:
                comps[block[0]].note = f"Component column density: {shares[block[0]]:13.5f}"
        for kb, kt, members in self._mixed:
            for i in members:
                if _is_ref(self.comps[i].tb):
                    comps[i].solved_temp = True
                    comps[i].bturb, comps[i].temp = values.bturb[i], values.temp[i]
                    if errors is not None:
                        comps[i].ebturb = errors[kb]
                        comps[i].etemp = errors[kt] * self.setup.thunit
        for ref in {r for _, r, _, _ in self._thermal}:
            self._note_width(
                comps[ref],
                ref,
                float(errors[self._variable_of("b", ref)])
                if errors is not None and self._variable_of("b", ref) is not None
                else 0.0,
            )
        if errors is not None:
            names = {"N": "eN", "z": "ez", "b": "eb", "x4": "ex"}
            for k, kind, i in self._free:
                setattr(comps[i], names[kind], float(errors[k]))
        return comps

    def _variable_of(self, kind: str, comp: int) -> int | None:
        return next((k for k, name, i in self._free if name == kind and i == comp), None)

    def _note_width(self, c: Component, i: int, error: float) -> None:
        """Describe the turbulent width or temperature implied by an assumed other one."""
        mass = self._mass(i)
        if c.bturb > 0:
            temp = max(c.b**2 - c.bturb**2, 0.0) * mass / THERMAL
            c.note = f"      temperature= {temp:9.3E} approx error= {2 * c.b * error * mass / THERMAL:9.3E}"
            c.note += f" fixed bturb= {c.bturb:9.3f}"
        elif c.temp > 0:
            turb = float(np.sqrt(max(c.b**2 - THERMAL * c.temp / mass, 0.0)))
            c.note = f"      bturb= {turb:9.3f} approx error= {error * c.b / max(turb, 1e-6):13.3E}"
            c.note += f" fixed temperature= {c.temp:13.3E}"
