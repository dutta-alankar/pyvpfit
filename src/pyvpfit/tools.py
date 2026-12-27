"""Small companion programs: header editing, region lists, Lyman series, table conversion."""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from pathlib import Path

import numpy as np
from astropy.io import fits

from .atomdata import AtomTable, is_number, to_float
from .spectrum import find_file, load_spectrum, write_fits
from .startfile import read_start


def _value(text: str) -> bool | int | float | str:
    if text.upper() in ("T", "TRUE"):
        return True
    if text.upper() in ("F", "FALSE"):
        return False
    if is_number(text):
        return int(text) if text.lstrip("+-").isdigit() else to_float(text)
    return text


def hedit(filename: str, keyword: str | None = None, value: str | None = None, delete: bool = False) -> str:
    """List a FITS header, or set or delete one keyword."""
    path = find_file(filename)
    if path is None:
        raise FileNotFoundError(filename)
    if keyword is None:
        return repr(fits.getheader(path))
    if value is None and not delete:
        return f"{keyword} = {fits.getheader(path)[keyword]}"
    with fits.open(path, mode="update") as hdus:
        if delete:
            del hdus[0].header[keyword]
        else:
            hdus[0].header[keyword] = _value(value or "")
    return f"{path}: {keyword} {'deleted' if delete else 'set'}"


def hedit_main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="List or edit a FITS header")
    parser.add_argument("filename")
    parser.add_argument("keyword", nargs="?")
    parser.add_argument("value", nargs="?")
    parser.add_argument("--delete", action="store_true", help="remove the keyword")
    a = parser.parse_args(argv)
    print(hedit(a.filename, a.keyword, a.value, a.delete))
    return 0


def autovpin(
    spectrum: str,
    linelist: str = "fort.9",
    output: str = "vpin.dat",
    reverse: bool = True,
    sigma: float = 4.5,
    max_extend: float = 20,
    min_extend: float = 5,
    zmax: float | None = None,
    series: int = 1,
    table: AtomTable | None = None,
) -> list[tuple[float, float]]:
    """Turn an absorption line list from ``pyrdgen ab`` into fitting regions.

    Features are extended by up to ``max_extend`` pixels, or half way to the next one.
    Neighbours that would get less than ``min_extend`` pixels are merged.
    """
    wave = load_spectrum(spectrum).wave
    spans = []
    for raw in Path(linelist).read_text().splitlines():
        t = raw.split()
        if len(t) < 8 or t[0] != "absn" or to_float(t[4]) < sigma * to_float(t[5]):
            continue
        low, high = (int(np.abs(wave - to_float(x)).argmin()) for x in t[6:8])
        spans.append([low, high])
    merged: list[list[int]] = []
    for span in sorted(spans):
        if merged and span[0] - merged[-1][1] < 2 * min_extend:
            merged[-1][1] = max(merged[-1][1], span[1])
        else:
            merged.append(span)
    regions = []
    last = len(wave) - 1
    for i, (low, high) in enumerate(merged):
        left = (low - merged[i - 1][1]) // 2 if i else low
        right = (merged[i + 1][0] - high) // 2 if i + 1 < len(merged) else last - high
        regions.append(
            (
                float(wave[max(0, low - int(min(max_extend, left)))]),
                float(wave[min(last, high + int(min(max_extend, right)))]),
            )
        )
    if series > 1:
        lyman = sorted((x.wave for x in (table or AtomTable.load()).ion("H", "I") if x.f > 1e-10), reverse=True)
        extra = [(a * w / lyman[0], b * w / lyman[0]) for w in lyman[1:series] for a, b in regions]
        regions += [(a, b) for a, b in extra if a > wave[0]]
    if zmax is not None:
        regions = [(a, b) for a, b in regions if a < 1215.6701 * (1 + zmax)]
    regions.sort(reverse=reverse)
    with open(output, "w") as out:
        for low_wave, high_wave in regions:
            out.write(f"%% {spectrum}  1 {low_wave:12.4f}{high_wave:12.4f}\n")
    return regions


def autovpin_main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Make fitting regions from a pyrdgen absorption line list")
    parser.add_argument("spectrum")
    parser.add_argument("linelist", nargs="?", default="fort.9")
    parser.add_argument("-o", "--output", default="vpin.dat")
    parser.add_argument("--in-order", action="store_true", help="increasing wavelength (default: decreasing)")
    parser.add_argument("--sigma", type=float, default=4.5, help="significance threshold [4.5]")
    parser.add_argument("--max-extend", type=float, default=20, help="pixels [20]")
    parser.add_argument("--min-extend", type=float, default=5, help="pixels [5]")
    parser.add_argument("--zmax", type=float, help="maximum Ly-a redshift")
    parser.add_argument("--series", type=int, default=1, help="number of Lyman lines [1]")
    a = parser.parse_args(argv)
    regions = autovpin(
        a.spectrum, a.linelist, a.output, not a.in_order, a.sigma, a.max_extend, a.min_extend, a.zmax, a.series
    )
    print(f" {len(regions)} regions written to {a.output}")
    return 0


#: Lowest log N(H I) at which the 2nd, 3rd, ... Lyman series line is wanted
LYMAN_COLUMNS = (14.25, 14.69, 15.00, 15.26, 15.47, 15.65, 15.80, 15.94)


def lyregset(
    fitfile: str = "fort.26",
    output: str = "fort.17",
    columns: Sequence[float] = LYMAN_COLUMNS,
    table: AtomTable | None = None,
) -> int:
    """Add higher Lyman series regions for strong Ly-a lines in a preliminary fit."""
    lyman = sorted((x for x in (table or AtomTable.load()).ion("H", "I") if x.f > 1e-10), key=lambda x: -x.wave)
    count = 0
    lines = []
    for fit in read_start(fitfile):
        regions = [(r.filename, r.order, r.low, r.high, r.option_text()) for r in fit.regions]
        for c in fit.components:
            if c.ion != ("H", "I") or c.kind != "line":
                continue
            home = next((r for r in regions if r[2] <= lyman[0].wave * (1 + c.z) <= r[3]), None)
            if home is None:
                continue
            for line, least in zip(lyman[1:], columns):
                if least > c.N:
                    break
                scale = line.wave / lyman[0].wave
                new = (home[0], home[1], home[2] * scale, home[3] * scale, home[4])
                if new not in regions:
                    regions.append(new)
                    count += 1
        lines += [f"%% {f}  {o} {a:12.4f}{b:12.4f} {t}".rstrip() for f, o, a, b, t in regions]
        lines += [f" {c.element} {c.level} {c.z:.7f} 0 {c.b:.3f} 0 {c.N:.4f} 0 0 !" for c in fit.components]
    Path(output).write_text("\n".join(lines) + "\n")
    return count


def lyregset_main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Add higher Lyman series regions to a Ly-a fit")
    parser.add_argument("fitfile", nargs="?", default="fort.26")
    parser.add_argument("-o", "--output", default="fort.17")
    parser.add_argument("--columns", type=float, nargs="+", default=LYMAN_COLUMNS, help="log N(H I) thresholds")
    a = parser.parse_args(argv)
    print(f" {lyregset(a.fitfile, a.output, a.columns)} regions added; written to {a.output}")
    return 0


def bintofits_main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Convert a FITS binary table spectrum to plain FITS images")
    parser.add_argument("table")
    parser.add_argument("output", help="root name; writes .fits, .sig.fits, .rms.fits, .cont.fits")
    a = parser.parse_args(argv)
    spec = load_spectrum(a.table)
    root = a.output.removesuffix(".fits")
    for what, suffix in (("data", ""), ("error", ".sig"), ("rms", ".rms"), ("cont", ".cont")):
        print(f" wrote {write_fits(spec, root + suffix + '.fits', what)}")
    return 0
