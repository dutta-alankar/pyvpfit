"""Interactive set-up of fitting regions and first guesses (option I)."""

from __future__ import annotations

from .atomdata import AtomTable, Line, is_number, pop_ion, to_float
from .cursor import Cursor, estimate_line
from .plotting import PlotState
from .spectrum import Spectrum, load_spectrum
from .startfile import Component, FitSet, RegionSpec


def _numbers(reply: str) -> list[float]:
    return [to_float(t) for t in reply.replace(",", " ").split() if is_number(t)]


def _choose_region(session, spec: Spectrum, ask) -> tuple[float, float]:
    """Region limits from the cursor if there is a display, else typed."""
    if not ask(" Plot? [y]").lower().startswith("n"):
        state = PlotState(show={"data", "cont"})
        state.presets(session.setup.plot_commands)
        cursor = Cursor(spec, session.table, state, session.plotter, choose=ask)
        cursor.run()
        if cursor.regions:
            return cursor.regions[-1]
        if cursor.done and state.low and state.high:
            reply = _numbers(ask(f" Region limits? [{state.low:.3f} {state.high:.3f}]"))
            return (reply[0], reply[1]) if len(reply) > 1 else (state.low, state.high)
    while True:
        reply = _numbers(ask(" Region limits (wavelengths)?"))
        if len(reply) > 1:
            return min(reply[:2]), max(reply[:2])


def _enter_lines(spec: Spectrum, table: AtomTable, log_n: bool, ask) -> list[Component]:
    """Prompt for ions; missing parameters are estimated from the data."""
    comps: list[Component] = []
    while True:
        reply = ask(f"  Line {len(comps) + 1}: ion, lambda0, N,b,z? <CR> to end")
        if not reply:
            return comps
        element, level, rest = pop_ion(reply.replace(",", " ").split())
        values = _numbers(" ".join(rest))
        try:
            line: Line = table.nearest(element, level, values[0] if values else None)
        except KeyError as err:
            print(f" {err}")
            continue
        print(f" Wavelength used: {line.wave:.4f}")
        if len(values) >= 4:
            comps.append(Component(element, level, values[1], values[3], values[2]))
            continue
        observed = _numbers(ask(" observed wavelength of the line centre?"))
        if not observed:
            continue
        logn, b = estimate_line(spec, line, observed[0])
        z = observed[0] / line.wave - 1
        print(f"  Estimated log N, b & z are {logn:.4f} {b:.3f} {z:.7f}")
        comps.append(Component(element, level, logn if log_n else 10**logn, z, b))


def interactive_sets(session, options) -> list[FitSet]:
    """Build a fit specification by prompting the user."""
    from .cli import ask

    fitset = FitSet()
    spec: Spectrum | None = None
    while True:
        if spec is None:
            tokens = ask("  Filename for data, order number [required, 1]?").replace(",", " ").split()
            if not tokens:
                continue
            spec = load_spectrum(tokens[0], int(to_float(tokens[1])) if len(tokens) > 1 else 1)
        low, high = _choose_region(session, spec, ask)
        print(f" Region limits: {low:.3f}A - {high:.3f}A")
        fitset.regions.append(RegionSpec(spec.filename, spec.order, low, high))
        fitset.components += _enter_lines(spec, session.table, options.log_n, ask)
        reply = ask("  Include other data? y, n (def),\n   (or sf for more from the same file)").lower()
        if reply.startswith("y"):
            spec = None
        elif not reply.startswith("s"):
            return [fitset]
