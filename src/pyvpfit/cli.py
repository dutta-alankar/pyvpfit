"""The interactive ``pyvpfit`` program."""

from __future__ import annotations

import contextlib
import os
import sys
from collections.abc import Sequence
from pathlib import Path

from . import __version__, commands, output
from .api import Fit, fit
from .atomdata import AtomTable, is_number, pop_ion, to_float
from .autofit import FitOptions
from .lsf import Resolution
from .plotting import PlotState, Plotter
from .setupfile import Setup
from .spectrum import load_spectrum
from .startfile import FitSet, read_components, read_start
from .theme import theme_name

MENU = """
  options:   <CR> for previous value
  I - interactive setup and fit
  F - run from an input file
  D - display profiles from input file
  ? for help
  option (key) (key)..."""
OPTION_HELP = """  D  Display fit from file
  E  Display and compute errors from file
  F  File start, fit parameters
  G  Provide initial guesses and fit
  I  Interactive start, fit parameters
  X  As E, but removing column density sums

  Key words checked are:
  add (p) (p)  -  add new lines if needed to
       get an acceptable fit, the values (p)
       are threshold probabilities for CHI^2
       and KS test respectively [0.01,1E-8]
       OR, threshold normalized CHI^2 (if >1)
  Ly-a all added lines are assumed to be Ly-a
  unknown, or ??, all added lines ?? (1215.67)
  zup (p1) add Ly-a if its redshift < p1, nearest otherwise
  ecol (p1) (p2) - remove lines at end if
       log col < (p1) AND log col err > (p2)
  fixb (p) - added lines have fixed b [20]
  diagnostics  -  write diagnostic o/p
  inc  filename - include earlier data
  cum  filename - cumulatively include earlier data"""


class EndOfInput(Exception):
    """Standard input ran out while a reply was needed."""


def ask(prompt: str) -> str:
    """Prompt in the VPFIT manner: the question, then ``>`` for the reply."""
    with contextlib.suppress(ImportError):
        import readline  # noqa: F401  (line editing and history)
    if prompt:
        print(prompt)
    try:
        return input("> ").strip()
    except EOFError as err:
        raise EndOfInput from err


def parse_options(reply: str, setup: Setup, options: FitOptions) -> tuple[str, str | None]:
    """Interpret the option line; returns the mode letter and any cumulative file."""
    tokens = reply.replace(",", " ").split()
    mode, cumulative = tokens[0][0].lower(), None
    i = 1

    def numbers() -> list[float]:
        nonlocal i
        found = []
        while i < len(tokens) and is_number(tokens[i]):
            found.append(to_float(tokens[i]))
            i += 1
        return found

    while i < len(tokens):
        key = tokens[i].lower()
        i += 1
        if key.startswith("ad"):
            options.add = True
            values = numbers()
            if values and values[0] > 1:
                options.max_reduced = values[0]
            elif values:
                options.prob = values[0]
                options.ks = values[1] if len(values) > 1 else options.ks
        elif key.startswith("ly"):
            options.added_ion = ("H", "I")
        elif key == "??" or key.startswith("un"):
            options.added_ion = ("??", "")
        elif key.startswith("zu"):
            options.zup = (numbers() or [1e30])[0]
        elif key.startswith("ec"):
            values = numbers()
            options.ecol = (values[0] if values else 14.5, values[1] if len(values) > 1 else 1.0)
        elif key.startswith("fixb"):
            options.fixb = (numbers() or [20.0])[0]
        elif key.startswith(("inc", "cum")) and i < len(tokens):
            path = tokens[i]
            i += 1
            if key.startswith("cum"):
                cumulative = path
            if Path(path).is_file():
                options.preset = _lines_only(path)
        elif key.startswith("di"):
            setup.verbose = max(setup.verbose, 1)
        else:
            print(f" option {key!r} not recognized")
    return mode, cumulative


def _lines_only(path: str):
    return [c for c in read_components(path) if c.kind == "line"]


class Session:
    """One run of the program."""

    def __init__(self, setup: Setup, table: AtomTable, vfwx: float = 1.0):
        self.setup, self.table, self.vfwx = setup, table, vfwx
        self.plotter, self.plot_state = Plotter(), PlotState(show={"data", "error", "cont"})
        self.plot_state.presets(setup.plot_commands, os.environ.get("VPFPLOTS"))
        self.log = open("fort.18", "w") if setup.nopchan >= 2 else None  # noqa: SIM115
        self.summary_started = False

    def write(self, text: str) -> None:
        if self.setup.nopchan >= 1:
            print(text)
        if self.log:
            self.log.write(text + "\n")

    def report(self, options: FitOptions):
        def inner(iteration, attempt, chi2, dof, comps):
            self.write(output.iteration_text(iteration, attempt, chi2, dof, comps, self.setup, options.log_n))
            if self.setup.wrcitn:
                Path("junk.dat").write_text(output.start13_text(self.current.regions, comps, self.setup))

        return inner

    def ask_resolution(self, spec) -> Resolution:
        reply = ask("FWHM (km/s & A) were    0.0  0.000 <CR> to accept, or enter values").replace(",", " ").split()
        values = [to_float(t) for t in reply] + [0.0, 0.0]
        return Resolution(vfwhm=values[0], wfwhm=values[1])

    def load(self, name: str, order: int = 1, **kwargs):
        data = load_spectrum(name, order, **kwargs)
        print(f" filename       : {name}\n spectrum number: {order:4d}\n {len(data):11d}  data values")
        return data

    def run_set(self, fitset: FitSet, options: FitOptions, evaluate_only: bool = False) -> Fit:
        self.current = fitset
        print(f"\n {len(fitset.regions):11d}  regions fitted\n")
        if fitset.components:
            print(f"  no. of ions for fitting is {len(fitset.components):12d}\n")
        done = fit(
            fitset,
            self.setup,
            self.table,
            options,
            self.vfwx,
            evaluate_only,
            say=self.write,
            report=self.report(options),
            loader=self.load,
            ask=self.ask_resolution,
        )
        self.write(output.errors_text(done.result, self.setup, options.log_n))
        self.write(output.statistics_text(done.result))
        return done

    def save(self, done: Fit, options: FitOptions, cumulative: str | None) -> None:
        """Write the summary file(s)."""
        setup, regions = self.setup, done.fitset.regions
        text = output.summary_text(
            done.result, regions, setup, options.log_n, bad=options.add and not done.good, vfwx=self.vfwx
        )
        mode = "a" if self.summary_started else "w"
        with open("fort.26", mode) as out:
            out.write(text)
        self.summary_started = True
        if setup.wr26s:
            name = output.region_name(setup.wr26s, regions)
            Path(name).write_text(text)
            print(f" Summary output was to {name}")
        if setup.wr13s:
            name = output.region_name(setup.wr13s, regions)
            Path(name).write_text(output.start13_text(regions, done.result.components, setup))
        if cumulative:
            with open(cumulative, "a") as out:
                out.write(text)
        if self.log:
            self.log.flush()
        Path("junk.dat").unlink(missing_ok=True)

    def look(self, done: Fit) -> None:
        """Offer plots of the fitted regions."""
        while True:
            reply = ask("Plot? y,n, c=change device, as=ASCII file [y]").lower()
            if reply.startswith("n"):
                return
            if reply.startswith("c"):
                self.plot_state.device = ask("Device (/xw, or a filename such as fit.pdf)?") or None
                self.plotter.close()
                continue
            index = 0
            if len(done.fitset.regions) > 1:
                print("  Identify which dataset:\n  # ID   Filename             Start       End    nchans  KS prob")
                for i, (spec, stats) in enumerate(zip(done.fitset.regions, done.result.regions), 1):
                    print(
                        f"{i:3d}{i:3d}    {spec.filename:<16}{spec.low:10.2f}{spec.high:10.2f}"
                        f"{stats.npix:8d}{stats.ks_prob:9.3f}"
                    )
                choice = ask(" Which # ? [ 1 ]")
                index = min(max(int(choice) if choice.isdigit() else 1, 1), len(done.fitset.regions)) - 1
            if reply.startswith("a"):
                name = f"vpfit_chunk{index + 1:03d}.txt"
                output.ascii_region(name, done.result, index)
                print(f" wavelengths, data, error, fit -> {name}")
                continue
            self.plot(done, index)

    def plot(self, done: Fit, index: int, prompt: bool = True) -> None:
        region, stats = done.result.model.regions[index], done.result.regions[index]
        view = region.spec.copy()
        cut = slice(region.xlo, region.xhi + 1)
        view.wave, view.flux, view.err, view.rms = (a[cut] for a in (view.wave, view.flux, view.err, view.rms))
        view.cont = stats.fit
        state = self.plot_state
        state.cancelled = False
        while prompt:
            raw = ask(" plot parameter? (type he for options list)")
            if not raw:
                break
            state.command(raw, view, self.table)
        if state.cancelled:
            return
        ticks = [(w, f"{i}\n{j}") for w, i, j in done.result.model.ticks(region, done.result.values)]
        if state.ascii:
            output.ascii_region("fort.17", done.result, index)
            print(" written to fort.17")
            return
        ax = self.plotter.axes_for(state)
        state.draw(ax, view, ticks)
        self.plotter.show(state)


def _prompt_setup(setup: Setup) -> None:
    """The ``pcvals`` prompt for step sizes and limits."""
    names = {"n": "fdclog", "z": "fdzstep", "b": "fdbstep", "x4": "fd4vst"}
    while True:
        reply = ask(" setup: ? print values, <CR> OK, n,z,b,x4,cs,p to change").split()
        if not reply:
            return
        if reply[0] == "?":
            for key, name in names.items():
                print(f"  {key}: {name} = {getattr(setup, name)} (0 = internal default)")
            print(f"  cs: chi-squared stopping = {setup.chisqthres}\n  p: output level = {setup.nopchan}")
        elif reply[0] in names and len(reply) > 1:
            setattr(setup, names[reply[0]], to_float(reply[1]))
        elif reply[0] == "cs":
            setup.apply("chisqthres " + " ".join(reply[1:]))
        elif reply[0] == "p" and len(reply) > 1:
            setup.nopchan = int(reply[1])


def _column_mode(options: FitOptions) -> None:
    reply = (
        ask("\n Column density (n), logN (l) or emission (e), scalefactor [l, 1.0]").replace(",", " ").lower().split()
    )
    if reply:
        options.log_n = not reply[0].startswith("n")
        options.emission = reply[0].startswith("e")
        if len(reply) > 1 and is_number(reply[1]):
            options.scale = to_float(reply[1]) or 1.0


def _banner(setup: Setup, table: AtomTable) -> None:
    print(f"\n pyvpfit {__version__}: Voigt profile fitting\n")
    print(f" Setup file: {setup.source or 'none (defaults)'}\n Atomic data: {table.source}")
    print(f" {setup.novars} parameters per ion; {setup.nsubmin}-{setup.nsubmax} sub-bins per pixel")
    print(f" {setup.bvalmin[0]:.3g} < b < {setup.bvalmax[0]:.3g} km/s")
    for line in setup.unknown:
        print(f" Setup line has no effect: {line}")


def main(argv: Sequence[str] | None = None) -> int:
    """Entry point of the ``pyvpfit`` command."""
    args = list(sys.argv[1:] if argv is None else argv)
    if args and args[0] in commands.NAMES:
        return commands.run(args)
    if any(a in ("-h", "--help") for a in args):
        print(
            "usage: pyvpfit [vfwx=FACTOR]        prompts as in VPFIT; replies may be piped in\n"
            "       pyvpfit fit START [...]    fit a start file without prompts\n"
            "       pyvpfit gui [SPECTRUM]     browser interface\n"
            "       pyvpfit view SPECTRUM      interactive HTML plot\n"
            "Add --help after fit, gui or view for their options.\n"
            "Environment: ATOMDIR (atomic data), VPFSETUP (setup file), VPFPLOTS (plot presets),\n"
            "             PYVPFIT_THEME (light or dark plots)."
        )
        return 0
    if "--version" in args:
        print(__version__)
        return 0
    vfwx = next((to_float(a.split("=", 1)[1]) for a in args if a.lower().startswith("vfwx=")), 1.0)
    try:
        setup, table = Setup.load(), AtomTable.load()
        theme_name()
    except (OSError, ValueError) as err:
        print(f"pyvpfit: {err}", file=sys.stderr)
        return 1
    _banner(setup, table)
    session = Session(setup, table, vfwx)
    try:
        while _one_round(session):
            pass
    except EndOfInput:
        pass
    except (OSError, ValueError, KeyError) as err:
        print(f"pyvpfit: {err}", file=sys.stderr)
        return 1
    finally:
        if session.log:
            session.log.close()
    return 0


def _one_round(session: Session) -> bool:
    options = FitOptions()
    reply = ask(MENU)
    while reply.startswith("?"):
        reply = ask(OPTION_HELP + "\n" + MENU)
    mode, cumulative = parse_options(reply or "i", session.setup, options)
    if options.add:
        print(f" Add lines if prob(tot) <{options.prob:9.6f}   or prob(KS) <{options.ks:11.8f}")
    if options.ecol:
        print(f" Try removing lines at end if logN < {options.ecol[0]:7.2f} and err(logN) > {options.ecol[1]:7.2f}")
    if session.setup.pcvals:
        _prompt_setup(session.setup)
    _column_mode(options)
    if mode == "i":
        from .interactive import interactive_sets

        sets = interactive_sets(session, options)
    elif mode in "fdegx":
        name = (ask(" Parameter input file, # entries? [fort.13,1]").replace(",", " ").split() + [""] * 2)[:2]
        sets = read_start(name[0] or "fort.13", session.setup.novars)
        sets = sets[: int(to_float(name[1])) if name[1] else 1]
    else:
        print(f" option {mode!r} not recognized")
        return True
    last = None
    for fitset in sets:
        if Path("stop_series").is_file():
            Path("stop_series").unlink()
            print(" stop_series: finishing")
            break
        if cumulative and Path(cumulative).is_file():
            options.preset = _lines_only(cumulative)
        if mode == "x":
            fitset.components = _without_sums(fitset, session, options)
        try:
            last = session.run_set(fitset, options, evaluate_only=mode in "dex")
        except (ValueError, KeyError) as err:
            if len(sets) == 1:
                raise
            print(f" {fitset.regions[0].filename}: {err}; continuing with the next set")
            continue
        if mode != "d":
            session.save(last, options, cumulative)
    if last is not None:
        session.look(last)
    return ask(" Fit more lines? [n]").lower().startswith("y")


def _without_sums(fitset: FitSet, session: Session, options: FitOptions):
    """Replace summed column densities by those of the individual components."""
    from .params import ParameterMap

    pmap = ParameterMap(fitset.components, session.table, session.setup, options.log_n)
    values = pmap.expand(pmap.start())
    comps = []
    for i, c in enumerate(fitset.components):
        summed = c.tN == "%" or (c.tN and c.tN[0].lower() > session.setup.lastchtied)
        comps.append(c.copy(N=float(values.N[i]), tN="" if summed else c.tN))
    return comps


def ion_from_text(text: str) -> tuple[str, str, float | None]:
    element, level, rest = pop_ion(text.split())
    return element, level, to_float(rest[0]) if rest and is_number(rest[0]) else None


if __name__ == "__main__":
    raise SystemExit(main())
