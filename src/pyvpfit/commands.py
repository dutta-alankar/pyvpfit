"""Scriptable subcommands: ``pyvpfit fit``, ``pyvpfit gui`` and ``pyvpfit view``."""

from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence
from pathlib import Path

from .api import fit_file
from .atomdata import AtomTable
from .autofit import FitOptions
from .setupfile import Setup
from .startfile import read_components

NAMES = ("fit", "gui", "view")


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="pyvpfit", description="Voigt profile fitting")
    sub = parser.add_subparsers(dest="command", required=True)
    f = sub.add_parser("fit", help="fit every set in a start file, without prompts")
    f.add_argument("start", help="fort.13 or fort.26 style file")
    f.add_argument("-o", "--output", default="fort.26", help="summary file [fort.26]")
    f.add_argument("--html", metavar="FILE", help="also write an interactive HTML report")
    f.add_argument(
        "--theme",
        choices=("system", "light", "dark"),
        help="theme of the report at the start [$PYVPFIT_THEME, or system]",
    )
    f.add_argument("--add", action="store_true", help="add lines until the fit is acceptable")
    f.add_argument("--prob", type=float, default=0.01, help="chi-squared probability to accept [0.01]")
    f.add_argument("--ks", type=float, default=1e-8, help="K-S probability to accept [1e-8]")
    f.add_argument("--linear", action="store_true", help="column densities are linear, not logs")
    f.add_argument("--evaluate", action="store_true", help="errors and statistics only; do not fit")
    f.add_argument("--include", metavar="FILE", help="earlier fort.26 whose lines are held fixed in the model")
    f.add_argument("--vfwx", type=float, default=1.0, help="factor applied to all vfwhm values")
    f.add_argument("--setup", help="setup file [$VPFSETUP or vp_setup.dat]")
    f.add_argument("--atomdir", help="atomic data file [$ATOMDIR or the packaged table]")
    f.add_argument("-q", "--quiet", action="store_true")
    g = sub.add_parser("gui", help="open the browser interface")
    g.add_argument("file", nargs="?", help="spectrum to load")
    g.add_argument("--start", help="start file to load")
    g.add_argument(
        "--theme", choices=("system", "light", "dark"), default="system", help="theme at the start [that of the system]"
    )
    g.add_argument("--port", type=int, default=8050)
    g.add_argument("--no-browser", action="store_true", help="do not open a browser window")
    v = sub.add_parser("view", help="write a spectrum, or a velocity stack, as interactive HTML")
    v.add_argument("spectrum")
    v.add_argument("-o", "--output", default="spectrum.html")
    v.add_argument(
        "--theme",
        choices=("system", "light", "dark"),
        help="theme of the page at the start [$PYVPFIT_THEME, or system]",
    )
    v.add_argument("--fits", help="fort.26 file whose lines are marked")
    v.add_argument(
        "--stack", metavar="LIST", help="line list for a velocity stack: hiion, loion, lowz, lyman or a file"
    )
    v.add_argument("-z", type=float, default=0.0, help="reference redshift for the stack")
    return parser


def _fit(a: argparse.Namespace) -> None:
    options = FitOptions(log_n=not a.linear, add=a.add, prob=a.prob, ks=a.ks)
    if a.include:
        options.preset = [c for c in read_components(a.include) if c.kind == "line"]
    setup, table = Setup.load(a.setup), AtomTable.load(a.atomdir)
    for line in setup.unknown:
        print(f"pyvpfit: setup option has no effect: {line}", file=sys.stderr)
    say = (lambda _text: None) if a.quiet else print
    fits = fit_file(a.start, setup, table, options, vfwx=a.vfwx, evaluate_only=a.evaluate, say=say)
    text = "".join(f.summary() for f in fits)
    Path(a.output).write_text(text)
    say(text)
    if a.html:
        from .report import html_report

        html_report(fits, a.html, f"pyvpfit: {Path(a.start).name}", theme=a.theme)
        say(f" Report written to {a.html}")


def _view(a: argparse.Namespace) -> None:
    from .cursor import read_line_list
    from .report import drawn_theme, figure_page, spectrum_figure, velocity_figure
    from .spectrum import load_spectrum

    spec, table = load_spectrum(a.spectrum), AtomTable.load()
    drawn = drawn_theme(a.theme)
    comps = [c for c in read_components(a.fits) if c.kind == "line"] if a.fits else []
    if a.stack:
        path = Path(a.stack)
        if not path.is_file():
            path = Path(__file__).parent / "data" / f"{path.stem}.pg"
        figure = velocity_figure(spec, read_line_list(path, table), a.z, comps, theme=drawn)
    else:
        marks = [
            (x.wave * (1 + c.z), f"{i}")
            for i, c in enumerate(comps, 1)
            for x in table.ion(*c.ion)
            if x.f > 1e-10 and spec.wave[0] < x.wave * (1 + c.z) < spec.wave[-1]
        ]
        figure = spectrum_figure(spec, marks=marks, theme=drawn)
    page = figure_page(figure, f"pyvpfit: {Path(a.spectrum).name}", a.theme)
    Path(a.output).write_text(page, encoding="utf-8")
    print(f" Written to {a.output}")


def run(argv: Sequence[str]) -> int:
    """Run one subcommand; returns the exit status."""
    a = _parser().parse_args(argv)
    try:
        if a.command == "fit":
            _fit(a)
        elif a.command == "view":
            _view(a)
        else:
            from .gui import serve

            serve(a.file, a.start, a.port, not a.no_browser, a.theme)
    except (OSError, ValueError, KeyError) as err:
        print(f"pyvpfit: {err}", file=sys.stderr)
        return 1
    return 0
