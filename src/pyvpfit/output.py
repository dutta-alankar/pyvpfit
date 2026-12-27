"""Formatting of screen, fort.13, fort.18 and fort.26 style output."""

from __future__ import annotations

from datetime import date
from pathlib import Path

import numpy as np

from .atomdata import ion_name
from .fitter import FitResult, velocity_precision
from .setupfile import Setup
from .startfile import Component, RegionSpec
from .stats import KS_LEVELS, chi2_levels


def region_line(spec: RegionSpec, suffix: str = "") -> str:
    options = f" {spec.option_text()}" if spec.options else ""
    return f"%% {spec.filename:<16}{spec.order:2d}{spec.low:12.4f}{spec.high:12.4f}{options}{suffix}"


def iteration_text(
    number: int, attempt: int, chi2: float, dof: int, comps: list[Component], setup: Setup, log_n: bool = True
) -> str:
    """One iteration of the running commentary."""
    lines = [
        f" iteration   : {number:3d} ({attempt:2d} )",
        f" chi-squared : {chi2 / max(dof, 1):14.3f} ({chi2:15.4f}, {dof:5d} ) ",
        " ",
    ]
    for i, c in enumerate(comps, 1):
        lines.append(_screen_line(c, i, setup, log_n))
    return "\n".join(lines) + "\n "


def _screen_line(c: Component, i: int, setup: Setup, log_n: bool) -> str:
    column = f"{c.N:12.5f}{c.tN:<2}" if log_n or c.kind != "line" else f"{c.N:12.4E}{c.tN:<2}"
    extra = f"{c.x4:11.2E}{c.tx:<2}" if setup.novars > 3 else ""
    return (
        f"   {ion_name(c.element, c.level):<6}{column}{c.z:12.7f}{c.tz:<2}{c.b:11.4f}{c.tb:<2}{extra}"
        f"{c.bturb:10.2f}{c.temp:11.2E}{c.region:3d} !{i:5d}"
    )


def errors_text(result: FitResult, setup: Setup, log_n: bool = True) -> str:
    lines = [" Rescaled parameter errors:" if result.rescaled else " Parameter errors:"]
    for i, c in enumerate(result.components, 1):
        err = f"{c.eN:12.5f}" if log_n or c.kind != "line" else f"{c.eN:12.4E}"
        extra = f"{c.ex:11.2E}  " if setup.novars > 3 else ""
        lines.append(
            f"   {ion_name(c.element, c.level):<6}{err}  {c.ez:12.7f}  {c.eb:11.4f}  {extra}"
            f"{c.ebturb:10.2f}{c.etemp:11.2E}    !{i:5d}"
        )
    return "\n".join(lines) + "\n"


def statistics_text(result: FitResult) -> str:
    xp = chi2_levels(result.dof)
    lines = [
        " statistics for whole fit:",
        "  Runs test  K-S test Chi-squared  Chans ndf     APr    Xp(.68)  Xp(.95)  Xp(.99)     AICc",
        f"{result.runs:10.5f}{result.ks_prob:11.5f}{result.chi2:10.2f}{result.npix:8d}{result.dof:7d}"
        f"{result.prob:8.3f}{xp[0]:10.2f}{xp[1]:9.2f}{xp[2]:9.2f}{result.aicc:10.2f}",
        "",
        " Statistics for each region :",
        "     Start        End     Chi-squared  Chans df?",
    ]
    for i, r in enumerate(result.regions, 1):
        lines.append(
            f"  {r.start:11.2f} {r.end:11.2f}{r.chi2:10.2f}{r.npix:8d}{r.npix - result.pmap.nfree:5d}"
            f"   {r.prob_low:.3f} < Prob < {r.prob_high:.3f} g= {r.prob_low:.3f}{i:4d}"
        )
        levels = "".join(f"{v:8.3f}" for v in KS_LEVELS)
        lines.append(f"  {r.start:11.2f}    maxdev  {r.maxdev:12.4f}   {r.ks_prob:16.3f}{levels}\n")
    return "\n".join(lines)


def component_line(c: Component, setup: Setup, log_n: bool = True) -> str:
    """One component in the summary (fort.26) layout, plus any comment lines."""
    long = setup.vform == "long" or (setup.vform == "auto" and (0 < c.ez < 5e-6 or 0 < c.eN < 5e-3))
    if long:
        text = f" {ion_name(c.element, c.level):<7}{c.z:14.10f}{c.tz:<2}{c.ez:14.10f}{c.b:12.5f}{c.tb:<2}{c.eb:11.5f}"
        text += (
            f"{c.N:11.6f}{c.tN:<2}{c.eN:10.6f}" if log_n or c.kind != "line" else f"{c.N:12.5E}{c.tN:<2}{c.eN:12.4E}"
        )
    else:
        text = f" {ion_name(c.element, c.level):<7}{c.z:10.6f}{c.tz:<2}{c.ez:10.6f}{c.b:8.2f}{c.tb:<2}{c.eb:8.2f}"
        text += f"{c.N:8.3f}{c.tN:<2}{c.eN:8.3f}" if log_n or c.kind != "line" else f"{c.N:12.3E}{c.tN:<2}{c.eN:10.3E}"
    if setup.novars > 3 and c.tx:
        text += f"  {c.x4:11.4E}{c.tx:<2}{c.ex:12.4E}"
    text += f"{c.region:3d}"
    if c.solved_temp or c.bturb or c.temp:
        text += f" [ {c.bturb:7.3f} {c.ebturb:7.3f} {c.temp:9.3E} {c.etemp:9.3E}"
    else:
        text += " !"
    return text + (f"\n! {c.note}" if c.note else "")


def summary_text(
    result: FitResult, regions: list[RegionSpec], setup: Setup, log_n: bool = True, bad: bool = False, vfwx: float = 1.0
) -> str:
    """The fort.26 style summary, which is also a valid start file."""
    lines = []
    for i, spec in enumerate(regions):
        suffix = "    !"
        if setup.wr26prob:
            suffix += f"{result.regions[i].prob_high:10.3f}{result.regions[i].npix:6d}"
        if setup.date and i == 0:
            suffix += f" {date.today():%Y/%m/%d}"
        else:
            suffix += f"{i + 1:5d}"
        lines.append(region_line(spec, suffix))
    if vfwx != 1.0:
        lines.append(f"! vfwhm values multiplied by {vfwx:.4f}")
    if setup.wr26fs:
        for i, (region, stats) in enumerate(zip(result.model.regions, result.regions), 1):
            lines.append(f"! chunk {i} sigma_v= {velocity_precision(region, stats.fit):14.8f}")
    lines.append(
        f"! Stats:{result.iterations:4d}{result.reduced:14.7f}{result.npix:5d}{result.dof:5d}"
        f"{result.prob:7.3f}{result.dropped:3d}  AICc:{result.aicc:11.2f}{'  BAD' if bad else ''}"
    )
    lines += [component_line(c, setup, log_n) for c in result.components]
    return "\n".join(lines) + "\n"


def start13_text(regions: list[RegionSpec], comps: list[Component], setup: Setup) -> str:
    """The fort.13 layout."""
    lines = ["   *"]
    for spec in regions:
        lines.append(
            f"{spec.filename:<16}{spec.order:2d}{spec.low:12.3f}{spec.high:12.3f} {spec.option_text()}".rstrip()
        )
    lines.append("   *")
    for c in comps:
        extra = f"{c.x4:12.4E}{c.tx:<2}" if setup.novars > 3 else ""
        column = f"{c.N:11.5f}" if abs(c.N) < 1e4 else f"{c.N:11.4E}"
        lines.append(
            f"   {ion_name(c.element, c.level):<6}{column}{c.tN:<2}{c.z:12.7f}{c.tz:<2}{c.b:10.4f}{c.tb:<2}"
            f"{extra}{c.bturb:9.2f}{c.temp:11.2E}{c.region:3d}"
        )
    return "\n".join(lines) + "\n"


def region_name(root: str, regions: list[RegionSpec]) -> str:
    """Summary filename: the root followed by the first region's central wavelength."""
    return f"{root}{round(0.5 * (regions[0].low + regions[0].high))}"


def ascii_region(path: str | Path, result: FitResult, index: int) -> None:
    """Write wavelength, data, error and fit, then the tick marks, for one region."""
    region, stats = result.model.regions[index], result.regions[index]
    rows = np.column_stack([region.wave, region.data, region.err, stats.fit])
    with open(path, "w") as out:
        out.write("! wavelength data error fit\n")
        np.savetxt(out, rows, fmt="%.10g")
        out.write("!  ---- tick mark positions for above ----\n")
        for wave, comp, line in result.model.ticks(region, result.values):
            out.write(f"!{wave:16.5f}{comp:6d}{line:6d}\n")
