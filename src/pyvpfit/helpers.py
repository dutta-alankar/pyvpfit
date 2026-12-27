"""The smaller programs supplied with VPFIT but not described in its manual.

``rhedit``, ``chisum26``, ``ginsert``, ``gen_vpin``, ``tabsort``, ``atomtab`` and ``flgen``. Each is a
function, and a command that takes arguments or asks for them as the original did.
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from .atomdata import AtomTable, is_number, pop_ion, to_float
from .startfile import read_components, read_start
from .tools import hedit, lyregset


def _ask(value: str | None, prompt: str, default: str = "") -> str:
    """An argument from the command line, or a reply to a prompt."""
    if value is not None:
        return value
    try:
        return input(prompt + "\n").strip() or default
    except EOFError:
        return default


# ---- rhedit: FITS header editing ------------------------------------------------------


def rhedit(request: str) -> str:
    """``filename [keyword [value [action]]]``: list the header, show, set or (action ``d``) delete a keyword."""
    tokens = request.replace(",", " ").split()
    if not tokens:
        raise ValueError("a file name is needed")
    delete = len(tokens) > 3 and tokens[3][0].lower() == "d"
    keyword, value = [*tokens[1:3], None, None][:2]
    return hedit(tokens[0], keyword, value, delete)


def rhedit_main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="List or edit a FITS header: filename keyword value action")
    parser.add_argument("request", nargs="*", help="filename [keyword [value [d]]]; d deletes the keyword")
    given = parser.parse_args(argv).request
    print(rhedit(_ask(" ".join(given) if given else None, " Filename, variable, value, action?")))
    return 0


# ---- chisum26: total chi-squared of many fits ------------------------------------------


@dataclass
class ChiSum:
    """Totals over the fits in a file, and the values of the last fit."""

    chi2: float = 0.0
    dof: float = 0.0
    count: int = 0
    last_chi2: float = 0.0
    last_dof: float = 0.0


def chisum26(filename: str) -> ChiSum:
    """Add up chi-squared and degrees of freedom over a concatenated summary (fort.26) file.

    Reads the ``! Stats:`` line of present files, and the older layout with the normalized chi-squared and
    degrees of freedom as the 10th and 12th items (the ion being the first) of a fit's first line.
    """
    total = ChiSum()
    new_fit = True

    def add(reduced: float, dof: float) -> None:
        total.last_chi2, total.last_dof = reduced * dof, dof
        total.chi2 += total.last_chi2
        total.dof += dof
        total.count += 1

    has_stats = False
    for raw in Path(filename).read_text(errors="replace").splitlines():
        tokens = raw.replace(",", " ").split()
        if tokens[:2] == ["!", "Stats:"]:
            add(to_float(tokens[3]), to_float(tokens[5]))
            has_stats = True
        elif not tokens or raw.startswith("%%") or tokens[0][0] in "!#":
            new_fit = True
        elif not has_stats:
            numbers = pop_ion(tokens)[2]
            reduced = to_float(numbers[8]) if len(numbers) > 10 and is_number(numbers[8]) else 0.0
            if reduced > 0:
                add(reduced, to_float(numbers[10]))
            elif new_fit:
                total.count += 1
            new_fit = False
    return total


def chisum26_main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Total chi-squared of the fits in concatenated fort.26 files")
    parser.add_argument("filename", nargs="*")
    names = parser.parse_args(argv).filename or [_ask(None, " Filename?")]
    print(" file                chi-squared      deg. freedom    fits    last chi-squared  last d.o.f.")
    for name in filter(None, names):
        t = chisum26(name)
        print(f" {name:<16}{t.chi2:14.6f}{t.dof:16.3f}{t.count:9d}{t.last_chi2:18.6f}{t.last_dof:14.3f}")
    return 0


# ---- ginsert: add lines after every line of a file ---------------------------------------


def ginsert(filename: str, added: Sequence[str], output: str) -> int:
    """Copy a file, writing the ``added`` lines after each of its lines. Returns the lines read."""
    lines = Path(filename).read_text().splitlines()
    Path(output).write_text("".join("\n".join([line, *added]) + "\n" for line in lines))
    return len(lines)


def ginsert_main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Insert the same lines after every line of a file")
    parser.add_argument("filename", nargs="?")
    parser.add_argument("output", nargs="?")
    parser.add_argument("-a", "--add", action="append", help="a line to insert; repeat for more")
    a = parser.parse_args(argv)
    name = _ask(a.filename, " Input filename")
    added = a.add
    if added is None:
        count = int(to_float(_ask(None, " Number of added lines?", "0")))
        added = [_ask(None, f" Line{i:13d}  string:") for i in range(1, count + 1)]
    print(f" {ginsert(name, added, _ask(a.output, ' Output filename?', 'ginsert.out'))} lines read")
    return 0


# ---- gen_vpin: fitting regions from a printed RDGEN line list -------------------------------


def gen_vpin(
    spectrum: str,
    linelist: str = "fort.9",
    output: str = "vpin.dat",
    reverse: bool = True,
    sigma: float = 4.5,
    prob: float = 0.0,
    max_extend: float = 20,
    min_extend: float = 5,
) -> list[tuple[float, float]]:
    """Fitting regions from the printed table (`` abs`` lines) of RDGEN's ``ab``.

    Lines below ``sigma`` are left out if ``prob`` is above zero and their table entry ``pbty`` exceeds it.
    Each region reaches ``max_extend`` channels beyond its line, and lines with less than ``min_extend``
    channels between their regions share one.
    """
    spans: list[tuple[float, float, float]] = []
    for raw in Path(linelist).read_text().splitlines():
        t = raw.split()
        if len(t) < 15 or t[0] != "abs" or not all(is_number(x) for x in t[1:15]):
            continue
        if prob > 0 and to_float(t[7]) < sigma and to_float(t[12]) > prob:
            continue
        spans.append((to_float(t[13]), to_float(t[14]), to_float(t[8])))
    regions: list[tuple[float, float]] = []
    for low, high, channel in sorted(spans):
        start, end = low - max_extend * channel, high + max_extend * channel
        if regions and start - regions[-1][1] < min_extend * channel:
            regions[-1] = (regions[-1][0], max(end, regions[-1][1]))
        else:
            regions.append((start, end))
    regions.sort(reverse=reverse)
    Path(output).write_text("".join(f" %% {spectrum}  1 {a:14.5f}{b:14.5f}\n\n" for a, b in regions))
    return regions


def gen_vpin_main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Make fitting regions from the printed table of pyrdgen's ab")
    parser.add_argument("spectrum", nargs="?")
    parser.add_argument("linelist", nargs="?")
    parser.add_argument("output", nargs="?")
    parser.add_argument("--order", choices=("i", "r"), help="as input (increasing wavelength) or reversed")
    parser.add_argument("--limits", nargs="+", type=float, help="sigma, probability, max and min extension")
    a = parser.parse_args(argv)
    asking = a.spectrum is None
    spectrum = _ask(a.spectrum, " Spectral data filename?")
    linelist = a.linelist or (_ask(None, " linelist filename? [fort.9]") if asking else "") or "fort.9"
    output = a.output or (_ask(None, " output filename? [vpin.dat]") if asking else "") or "vpin.dat"
    order = a.order or (_ask(None, " List order as input, or reversed? (i/r) [r]") if asking else "") or "r"
    limits = a.limits or []
    if asking and not limits:
        reply = _ask(None, " sigmathres,pbtythres,maxext,minext\n [4.5,0.0,20,5]")
        limits = [to_float(t) for t in reply.replace(",", " ").split()]
    limits = [*limits, *(4.5, 0.0, 20.0, 5.0)[len(limits) :]]
    regions = gen_vpin(spectrum, linelist, output, not order.startswith("i"), *limits[:4])
    print(f" {len(regions)} regions written to {output}")
    return 0


# ---- tabsort: sorted line tables ------------------------------------------------------------


def tabsort(
    filenames: Sequence[str],
    output: str,
    logn: tuple[float, float] = (0.0, 0.0),
    z: tuple[float, float] = (0.0, 0.0),
    b: tuple[float, float] = (0.0, 0.0),
    lya_only: bool = False,
    drop: Sequence[str] = (),
) -> tuple[int, int]:
    """Write the ions of one or more fort.26 files in order of redshift, without region information.

    Limits of zero are ignored. ``drop`` lists ions to leave out, such as ``["HI"]`` or ``["??"]``. Returns the
    number of ions, and of H I lines.
    """

    def keep(value: float, limits: tuple[float, float]) -> bool:
        return (not limits[0] or value >= limits[0]) and (not limits[1] or value <= limits[1])

    unwanted = {pop_ion([name])[:2] for name in drop}
    chosen = [
        c
        for name in filenames
        for c in read_components(name)
        if c.kind == "line"
        and c.ion not in unwanted
        and (c.ion == ("H", "I") or not lya_only)
        and keep(c.N, logn)
        and keep(c.z, z)
        and keep(c.b, b)
    ]
    chosen.sort(key=lambda c: (c.z, c.element, c.level))
    with open(output, "w") as out:
        for c in chosen:
            out.write(
                f"  {c.element:<2}{c.level:<4}{c.z:13.8f}{c.ez:12.8f}{c.b:9.3f}{c.eb:8.3f}{c.N:9.4f}{c.eN:8.4f} 0 !\n"
            )
    return len(chosen), sum(c.ion == ("H", "I") for c in chosen)


def tabsort_main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Sort the ions of fort.26 files by redshift")
    parser.add_argument("files", nargs="*")
    parser.add_argument("-o", "--output")
    for name in ("logn", "z", "b"):
        parser.add_argument(f"--{name}", nargs=2, type=float, default=(0.0, 0.0), metavar=("LOW", "HIGH"))
    parser.add_argument("--lya-only", action="store_true", help="H I lines only")
    parser.add_argument("--drop", nargs="+", default=[], help="ions to leave out")
    a = parser.parse_args(argv)
    output = _ask(a.output, " output file name?", "tabsort.out")
    files = list(a.files)
    while not a.files and (name := _ask(None, " <filename>; terminates on <CR>")):
        files.append(name)
    count, hydrogen = tabsort(files, output, tuple(a.logn), tuple(a.z), tuple(a.b), a.lya_only, a.drop)
    print(f"{count:12d}  ions, {hydrogen:12d}  HI\n sorted data to {output}")
    return 0


# ---- atomtab: update an atomic data file -------------------------------------------------------


def _new_values(filename: str) -> dict[tuple[str, str], list[tuple[float, float]]]:
    """Rows of ``wavelength ion number f``, e.g. ``1550.7700 CIV 1550 0.09522``; other rows are ignored."""
    found: dict[tuple[str, str], list[tuple[float, float]]] = {}
    for raw in Path(filename).read_text(errors="replace").splitlines():
        tokens = raw.split()
        if len(tokens) < 4 or not is_number(tokens[0]) or is_number(tokens[1]):
            continue
        element, level, rest = pop_ion(tokens[1:])
        if len(rest) > 1 and is_number(rest[0]) and is_number(rest[1]):
            found.setdefault((element, level), []).append((to_float(tokens[0]), to_float(rest[1])))
    return found


def atomtab(atomfile: str, table: str, output: str, tolerance: float = 0.1) -> list[str]:
    """Copy an atom.dat file, taking wavelengths and oscillator strengths from another table.

    A line is changed when the other table has the same ion within ``tolerance`` A and the values differ.
    Damping constants, masses and comments stay, and changed lines end in ``updated``. Lines found only in
    the other table are not added. Returns the changed lines.
    """
    new = _new_values(table)
    changed, lines = [], []
    for raw in Path(atomfile).read_text(errors="replace").splitlines():
        tokens = raw.split()
        lines.append(raw)
        if len(tokens) < 4 or tokens[0][0] in "!#":
            continue
        element, level, rest = pop_ion(tokens)
        if len(rest) < 2 or not (is_number(rest[0]) and is_number(rest[1])):
            continue
        wave, f = to_float(rest[0]), to_float(rest[1])
        near = min(new.get((element, level), []), key=lambda row: abs(row[0] - wave), default=None)
        if near is None or abs(near[0] - wave) > tolerance or near == (wave, f):
            continue
        lines[-1] = f"{element:<2}{level:<4}{near[0]:11.4f} {near[1]:11.6g}  {' '.join(rest[2:])} updated"
        changed.append(lines[-1])
    Path(output).write_text("\n".join(lines) + "\n")
    return changed


def atomtab_main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Update wavelengths and oscillator strengths of an atom.dat file")
    parser.add_argument("atomfile", nargs="?")
    parser.add_argument("table", nargs="?", help="rows of: wavelength ion number f")
    parser.add_argument("output", nargs="?")
    parser.add_argument("--tolerance", type=float, default=0.1, help="largest change of wavelength (A) [0.1]")
    a = parser.parse_args(argv)
    names = [
        _ask(value, prompt)
        for value, prompt in (
            (a.atomfile, " VPFIT atomic data file?"),
            (a.table, " New atomic data file?"),
            (a.output, " Destination atomic data file?"),
        )
    ]
    changed = atomtab(names[0], names[1], names[2], a.tolerance)
    print("\n".join([*changed, f" {len(changed)} lines changed; check them, and look for duplicated lines"]))
    return 0


# ---- flgen: Lyman series start files --------------------------------------------------------------


def flgen(
    filename: str = "fort.26",
    threshold: float = 14.0,
    root: str = "fl",
    table: AtomTable | None = None,
) -> list[str]:
    """Write a start file with Lyman series regions for each fit with a strong Ly-a line.

    ``filename`` is a (concatenated) fort.26 file of Ly-a fits. Every fit with an H I line of log column density
    above ``threshold`` gives ``<root>001.13``, ``<root>002.13``, and so on, ready for a new fit.
    """
    table = table or AtomTable.load()
    written: list[str] = []
    for fit in read_start(filename):
        if not any(c.ion == ("H", "I") and threshold < c.N for c in fit.components):
            continue
        name = f"{root}{len(written) + 1:03d}.13"
        single = Path(name + ".tmp")
        regions = [f"%% {r.filename}  {r.order} {r.low:12.4f}{r.high:12.4f} {r.option_text()}" for r in fit.regions]
        ions = [f" {c.element} {c.level} {c.z:.7f} 0 {c.b:.3f} 0 {c.N:.4f} 0 0 !" for c in fit.components]
        single.write_text("\n".join(regions + ions) + "\n")
        lyregset(str(single), name, table=table)
        single.unlink()
        written.append(name)
    return written


def flgen_main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Make Lyman series start files from Ly-a fits")
    parser.add_argument("filename", nargs="?", default="fort.26")
    parser.add_argument("--threshold", type=float, default=14.0, help="lowest log N(H I) [14.0]")
    parser.add_argument("--root", default="fl", help="start of the output file names [fl]")
    a = parser.parse_args(argv)
    names = flgen(a.filename, a.threshold, a.root)
    print("\n".join(f" {name}" for name in names) or " no fits above the threshold")
    return 0
