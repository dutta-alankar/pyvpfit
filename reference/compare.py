"""Run the original VPFIT/RDGEN and pyvpfit on the same inputs and compare the results.

    python reference/build_reference.py build/reference
    python reference/compare.py build/reference --output build/comparison

Writes ``results.json``, ``comparison.md``, ``comparison.rst`` and plots. The exit status is 1
if any required quantity is outside its tolerance.
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from astropy.io import fits

from pyvpfit import Component, FitOptions, Setup, fit, read_start
from pyvpfit.iraf import write_imh
from pyvpfit.startfile import read_components

HERE = Path(__file__).resolve().parent
SETUP = """lastchtied v
bvalmax 100.0
bvalmin 0.15
bltdrop 0.099
clogltdrop 14.3
novars {novars}
nopchan 2
vform long
nsubmin 9
nsubmax 9
chisqthres 1.0e-6 15.0 1.0e-5 2
nchext 50
"""
CIV = "civ.txt  1  4642.0 4648.0\nciv.txt  1  4650.0 4655.0\n"
PAIR = " C IV  13.2  2.00001  9.0\n C IV  12.8  2.00022  10.0\n"

#: Largest allowed difference of a parameter, in units of the original's 1-sigma error
MAX_SIGMA = 0.02
#: Largest allowed relative difference of error estimates and of chi-squared
MAX_ERROR, MAX_CHI2 = 0.01, 1e-4
#: Largest allowed absolute difference of the printed probabilities
MAX_PROB = 0.005
#: Largest relative chi-squared difference when both models are evaluated at the original's solution
MAX_MODEL = 2e-4
#: Largest allowed difference of normalized flux with Kramers-Heisenberg profiles
MAX_KRAMERS = 1e-3
#: Decimals of z and b in the original's output when column densities are linear
PRINTED = {"z": 6, "b": 2}
#: Seconds before giving up on the original (it never finishes the "thermal" case)
LIMITS = {"thermal": 15, "kramers": 60}


@dataclass
class FitCase:
    name: str
    title: str
    regions: str
    lines: str
    replies: str = "f\n\nfort.13\nn\nn\n"
    novars: int = 3
    extra: dict[str, str] = field(default_factory=dict)
    linear: bool = False
    known: str = ""  # explanation of an expected difference
    own_setup: str = ""  # extra setup lines for pyvpfit only
    setup: str = ""  # extra setup lines for both programs
    quality: float = MAX_PROB  # allowed difference of the quality statistics

    @property
    def start(self) -> str:
        if self.regions.startswith("%%"):
            return self.regions
        return f"   *\n{self.regions}   *\n{self.lines}"


FITS = [
    FitCase("basic", "Two blended C IV components, two regions", CIV, PAIR),
    FitCase(
        "add",
        "Automatic line addition from one component",
        CIV,
        " C IV  13.4  2.00005  12.0\n",
        "f ad\n\nfort.13\nn\nn\n",
    ),
    FitCase(
        "guess",
        "No first guesses: found and fitted automatically",
        "%% civ.txt  1  4642.0 4648.0\n\n",
        "",
        "f ad\n\nfort.13\nn\nn\n",
    ),
    FitCase(
        "continuum",
        "Continuum level and slope, and zero level",
        CIV,
        PAIR + " <>  1.0  2.8212SZ  0.0\n __  0.0  2.8275SZ  0.0SB\n",
    ),
    FitCase("shift", "Velocity shift between regions", CIV, PAIR + " >>  1.0SC  2.8275SZ  0.2\n"),
    FitCase(
        "fixed",
        "Fixed redshift and fixed Doppler parameter",
        CIV,
        " C IV  13.2  2.00001F  9.0\n C IV  12.8  2.00022  10.0F\n",
    ),
    FitCase("summed", "Summed column density", CIV, " C IV  13.45x  2.00001  9.0\n C IV  12.8x  2.00022  10.0\n"),
    FitCase(
        "tied_b",
        "Tied Doppler parameters",
        CIV,
        " C IV  13.2  2.00001aa  9.0ba 0.0 1.0E0\n C IV  12.8  2.00022  9.0BA 0.0 1.0E0\n",
    ),
    FitCase(
        "alpha",
        "Fourth parameter: change in the fine-structure constant",
        CIV,
        " C IV  13.2  2.00001  9.0 0.0qa\n C IV  12.8  2.00022  10.0 0.0QA\n",
        novars=4,
    ),
    FitCase("errors", "Error estimates and statistics without fitting", CIV, PAIR, "e\n\nfort.13\nn\nn\n"),
    FitCase(
        "include",
        "Earlier results held fixed; VPFIT's derivatives",
        "civ.txt  1  4650.0 4655.0\n",
        " C IV 13.0 2.0 8.0\n",
        "f inc old.26\n\nfort.13\nn\nn\n",
        extra={"old.26": " C IV 2.0002 0 12.0 0 12.87 0 0 !\n"},
        own_setup="vpfitderivs\n",
    ),
    FitCase(
        "linear",
        "Linear column densities",
        CIV,
        " C IV  1.6E13  2.00001  9.0\n C IV  6.3E12  2.00022  10.0\n",
        "f\nn\nfort.13\nn\nn\n",
        linear=True,
        setup="chisqthres 1.0e-9 15.0 1.0e-9 3\n",
    ),
    FitCase(
        "lyman",
        "Saturated H I: Ly-alpha and Ly-beta together",
        "lya.txt  1  4608.0 4630.0\nlyb.txt  1  3889.0 3906.0\n",
        " H I  15.2  2.80002  27.0\n H I  13.6  2.8021  21.0\n H I  13.1  2.7985  31.0\n",
    ),
    FitCase(
        "damped",
        "Damped Ly-alpha line",
        "damped.txt  1  4540.0 4700.0\n",
        " H I  20.3  2.8001  24.0\n",
        
    ),
    FitCase(
        "kramers",
        "Kramers-Heisenberg profile: errors and statistics at the best fit",
        "damped.txt  1  4540.0 4700.0\n",
        " H I  20.398931  2.7998885  5.000\n",
        replies="e\n\nfort.13\nn\nn\n",
        quality=0.02,  # a few residuals near zero change sign, which moves the runs and K-S probabilities
        setup="khspec 1.0D19\n",
    ),
    FitCase(
        "scaling",
        "Internal scaling of log N and other step sizes",
        CIV,
        PAIR,
        setup="fdclog 0.001\nfdbstep 0.05\nabsigp 5.0\n",
    ),
    FitCase(
        "thermal",
        "C IV and Si IV tied, with b thermally scaled",
        "si4c4.txt  1  4178.0 4185.0\nsi4c4.txt  1  4641.0 4648.0\n",
        " C IV  13.4  2.00001aa  9.5ba\n SiIV  12.9  2.00001AA  6.0BA\n",
        known="the original never stops, and is stuck short of the minimum: it reports a lower chi-squared itself at the "
        "solution of pyvpfit (next case); its last iteration is shown",
    ),
    FitCase(
        "thermal_at",
        "The original evaluated at pyvpfit's solution of the case above; VPFIT's derivatives",
        "si4c4.txt  1  4178.0 4185.0\nsi4c4.txt  1  4641.0 4648.0\n",
        " C IV  13.499339  1.9999997489aa  10.45598ba\n SiIV  13.011500  1.9999997489AA  6.83775BA\n",
        replies="e\n\nfort.13\nn\nn\n",
        own_setup="vpfitderivs\n",
    ),
    FitCase(
        "assumed",
        "C IV and Si IV tied, turbulence assumed; VPFIT's derivatives",
        "si4c4.txt  1  4178.0 4185.0\nsi4c4.txt  1  4641.0 4648.0\n",
        " C IV  13.4  2.00001aa  9.5ba 4.66 0.0E0\n SiIV  12.9  2.00001AA  6.5BA 4.66 0.0E0\n",
        own_setup="vpfitderivs\n",
    ),
    FitCase(
        "turbulent",
        "C IV and Si IV tied: turbulence and temperature solved for",
        "si4c4.txt  1  4178.0 4185.0\nsi4c4.txt  1  4641.0 4648.0\n",
        " C IV  13.4  2.00001aa  9.5wa\n SiIV  12.9  2.00001AA  6.5wa\n",
    ),
]

IN26 = " C IV 2.00001 0 9.0 0 13.2 0 0 !\n C IV 2.00022 0 10.0 0 12.8 0 0 !\n"


GP = "gp\nin.26\n6.6\n"
ROOM = "se 0.02 0.03\n"  # different error and fluctuation arrays, to tell them apart


@dataclass
class ArrayCase:
    """RDGEN commands ending in an ASCII file whose columns are compared."""

    name: str
    title: str
    commands: str
    own: str | None = None  # commands for pyrdgen, if prompts differ
    tolerance: float = 2e-6
    columns: tuple[int, ...] = (0, 1, 2, 3, 4)  # wavelength, data, error, continuum, fluctuations
    skip: int = 0  # pixels left out at each end
    relative: bool = False
    extra: dict[str, str] = field(default_factory=dict)
    window: tuple[float, float] | None = None  # part of the first column to compare


PROFILE = {"tolerance": 2e-5, "skip": 25}
ARRAYS = [
    ArrayCase("profile", "Generated Voigt profile (gp)", GP + "cy cw\n", columns=(0, 1), **PROFILE),
    ArrayCase("divide", "Divide by continuum (dc)", GP + "dc\n", **PROFILE),
    ArrayCase("divide_low", "Divide by continuum with a threshold (dc p1)", GP + ROOM + "dc 0.5\n", **PROFILE),
    ArrayCase("multiply", "Multiply by continuum (mc)", GP + ROOM + "mc\n", **PROFILE),
    ArrayCase("unity", "Unit continuum (un)", GP + "un\n"),
    ArrayCase("exponential", "Exponential of the continuum (de)", GP + "de\n", **PROFILE),
    ArrayCase("math_minus", "Data minus continuum (dm d=d-c)", GP + "dm d=d-c\n", **PROFILE),
    ArrayCase("math_times", "Data times continuum (dm d=d*c)", GP + ROOM + "dm d=d*c\n", **PROFILE),
    ArrayCase("scale", "Multiply data and errors (dx)", "dx 2.5\n"),
    ArrayCase("offset", "Add a constant (d+)", "d+ 0.5\n"),
    ArrayCase("copy", "Copy continuum to data (cy cd)", GP + "cy cd\n", **PROFILE),
    ArrayCase("copy_back", "Copy data to continuum (cy dc)", "cy dc\n"),
    ArrayCase("error_const", "Constant error (ec)", "ec 0.05\n"),
    ArrayCase("error_set", "Set error and fluctuations (se)", ROOM),
    ArrayCase("error_level", "Error from the data (el)", "el 0.1\n"),
    ArrayCase("error_scale", "Errors times a function of wavelength (em)", "em 1.0 0.0001 1.5 0\ny\n"),
    ArrayCase("error_modify", "Raise errors in line cores (me)", "me\n\ny\n"),
    ArrayCase("error_flag", "Flag large errors (te)", "me\n\ny\nte 0.021\n", tolerance=1e-5),
    ArrayCase("fluctuations", "Scale the fluctuations (rx)", "rx 2.0\n"),
    ArrayCase("bad", "Flag bad pixels (bd)", "bd 100 105\n"),
    ArrayCase("bad_replace", "Replace flagged data (db)", "bd 100 105\ndb\n"),
    ArrayCase("error_fill", "Interpolate errors across flags (ie)", "bd 100 105\nie\n"),
    ArrayCase("smooth", "Boxcar smoothing, odd width (sm 5)", ROOM + "sm 5\n", skip=5),
    ArrayCase("smooth_even", "Boxcar smoothing, even width (sm 4)", ROOM + "sm 4\n", skip=5),
    ArrayCase("median", "Running median (mf 21)", "mf 21\n", skip=21),
    ArrayCase("median_low", "Running median with a lower quantile (mf 21 0.3)", "mf 21 0.3\n", skip=21),
    ArrayCase("store", "Store and recall (st, rc)", "st\ndx 2.0\nrc\n", columns=(0, 1, 2, 3)),
    ArrayCase("swap", "Store and swap (st, sw)", "st\ndx 2.0\nsw\n", columns=(0, 1, 2, 3)),
    ArrayCase("truncate", "Truncate (le)", "le 100\n"),
    ArrayCase("rest", "Rest wavelengths (zr)", "zr 2.0\n"),
    ArrayCase("rest_twice", "Saved wavelength scale (zr p1 n, zr p1 b)", "zr 2.0 n\nzr 1.0 b\n"),
    ArrayCase("wave_scale", "Scale wavelengths (wx)", "wx 1.001\n"),
    ArrayCase("wave_poly", "Wavelength coefficients (wa)", "wa\n4000 0.1\n"),
    ArrayCase("wave_linear", "Linear wavelengths, truncated (wl)", "wl\n4642 0.05 300\n"),
    ArrayCase("wave_longer", "Linear wavelengths, extended (wl)", "wl\n4642 0.05 900\n"),
    ArrayCase("wave_log", "Log-linear wavelengths (wl)", "wl\n3.6 0.00001 300 log\n", tolerance=1e-5),
    ArrayCase("velocity", "Wavelengths from velocities (vw)", "wa\n-500 1.5\nvw\n1215.67 0\n", tolerance=2e-5),
    ArrayCase("black_body", "Black body in mJy (bb)", "bb\nK 10\n10000\n\n", tolerance=1e-3, relative=True),
    ArrayCase(
        "redshift", "Redshift search, near the true value (zt)",
        "zt\n1.99 0.00001 2.01\n\n5 4\npair.txt\n", columns=(0, 1), window=(1.9998, 2.0002),
        extra={"pair.txt": "C IV 1548.204\nC IV 1550.781\n"},
    ),
    ArrayCase("command_file", "Commands from a file (<)", "< cmds.txt\n", extra={"cmds.txt": "dx 2.0\nd+ 0.1\n"}),
    ArrayCase("iraf_1", "Reads an IRAF .imh image, version 1", "rd one.imh\n\n", "rd one.imh\n", 5e-6),
    ArrayCase("iraf_2", "Reads an IRAF .imh image, version 2", "rd two.imh\n\n", "rd two.imh\n", 5e-6),
]


@dataclass
class KramersCase:
    """An H I profile with ``khspec`` on, between two rest wavelengths."""

    low: float
    high: float
    column: float


KRAMERS = [
    KramersCase(low, high, column)
    for low, high in ((1032, 1100), (1100, 1200), (1230, 1330))
    for column in (20.5, 21.5, 22.5)
]


def reference_run(program: Path, atom: Path, folder: Path, text: str) -> str:
    env = {**os.environ, "ATOMDIR": str(atom), "VPFSETUP": "setup.dat"}
    with open(folder / "out.txt", "w") as out:
        try:
            subprocess.run(
                [str(program)],
                input=text,
                cwd=folder,
                env=env,
                stdout=out,
                stderr=out,
                text=True,
                timeout=LIMITS.get(folder.name, 100),
            )
        except subprocess.TimeoutExpired:
            out.write("\nTIMED OUT\n")
    return (folder / "out.txt").read_text(errors="replace")


def own_run(module: str, folder: Path, text: str) -> str:
    env = {**os.environ, "VPFSETUP": "setup.dat", "MPLBACKEND": "agg"}
    env.pop("ATOMDIR", None)
    done = subprocess.run(
        [sys.executable, "-m", module], input=text, cwd=folder, env=env, capture_output=True, text=True, timeout=120
    )
    (folder / "out.txt").write_text(done.stdout + done.stderr)
    return done.stdout


def prepare(folder: Path, novars: int, extra: dict[str, str], setup: str = "") -> Path:
    shutil.rmtree(folder, ignore_errors=True)
    folder.mkdir(parents=True)
    for spectrum in (HERE / "cases").glob("*.txt"):
        shutil.copy(spectrum, folder)
    (folder / "setup.dat").write_text(SETUP.format(novars=novars) + setup)
    for name, content in extra.items():
        (folder / name).write_text(content)
    return folder


def read_summary(path: Path) -> tuple[dict, list[Component]]:
    if not path.is_file():
        return {}, []
    text = path.read_text(errors="replace")
    match = re.search(r"Stats:\s*(\d+)\s+(\S+)\s+(\d+)\s+(\d+)\s+(\S+)\s+(\d+)\s+AICc:\s*(\S+)", text)
    keys = ("iterations", "chi2n", "npix", "dof", "prob", "dropped", "aicc")
    stats = dict(zip(keys, map(float, match.groups()))) if match else {}
    return stats, read_components(path) if stats else []


def last_iteration(text: str, start: Path) -> tuple[dict, list[Component]]:
    """Results so far of a run that did not finish."""
    blocks = re.findall(r"chi-squared :\s*(\S+) \(\s*(\S+),\s*(\d+) \)\s*\n(.*?)(?=\n\s*\n\s*\n|\Z)", text, re.S)
    if not blocks:
        return {}, []
    _, chi2, dof, body = blocks[-1]
    comps = read_start(start)[0].components
    rows = re.findall(r"(\d+\.\d+)\s*\w*\s+(\d+\.\d+)\w*\s+(\d+\.\d+)\w*\s+\d", body)
    if len(rows) != len(comps):
        return {}, []
    for c, (n, z, b) in zip(comps, rows):
        c.N, c.z, c.b = float(n), float(z), float(b)
    return {"chi2n": float(chi2) / int(dof), "dof": float(dof)}, comps


def model_at(case: FitCase, folder: Path, comps: list[Component]) -> float:
    """Reduced chi-squared of pyvpfit's model at the solution found by the original."""
    here = Path.cwd()
    os.chdir(folder)
    try:
        start = read_start("fort.13", case.novars)[0]
        start.components = comps
        options = FitOptions(log_n=not case.linear)
        if (folder / "old.26").exists():
            options.preset = read_components("old.26")
        return fit(start, Setup.load("setup.dat"), options=options, evaluate_only=True).result.reduced
    finally:
        os.chdir(here)


def read_quality(text: str) -> list[float]:
    """Runs and K-S probabilities, and the deviation statistic of each region."""
    text = text[max(text.rfind("Runs test"), 0) :]  # the last fit, if lines were added
    match = re.search(r"Runs test.*\n\s*(\S+)\s+(\S+)", text)
    deviations = re.findall(r"maxdev\s+(\S+)", text)
    return [float(x) for x in (*match.groups(), *deviations)] if match else []


def compare_fit(case: FitCase, reference: Path, output: Path) -> dict:
    files = {**case.extra, "fort.13": case.start}
    theirs = prepare(output / "original" / case.name, case.novars, files, case.setup)
    ours = prepare(output / "pyvpfit" / case.name, case.novars, files, case.setup + case.own_setup)
    t0 = time.perf_counter()
    text = reference_run(reference / "vpfit", reference / "atom.dat", theirs, case.replies)
    t1 = time.perf_counter()
    own_text = own_run("pyvpfit.cli", ours, case.replies)
    t2 = time.perf_counter()
    row: dict = {
        "name": case.name,
        "title": case.title,
        "kind": "fit",
        "status": "pass",
        "problems": [],
        "seconds": [round(t1 - t0, 2), round(t2 - t1, 2)],
        "parameters": [],
    }
    (stats, comps), (own_stats, own_comps) = read_summary(theirs / "fort.26"), read_summary(ours / "fort.26")
    if not stats:
        stats, comps = last_iteration(text, theirs / "fort.13")
    row["original"], row["pyvpfit"] = stats, own_stats
    if not stats or not own_stats:
        row["status"] = "error"
        row["problems"].append("no result from " + ("the original" if not stats else "pyvpfit"))
        return row
    if len(comps) != len(own_comps) or stats["dof"] != own_stats["dof"]:
        row["status"] = "fail"
        row["problems"].append("different number of components or degrees of freedom")
        return row
    unit = "sigma"
    finished = "iterations" in stats
    worst = worst_error = 0.0
    for i, a in enumerate(comps, 1):
        b = min((c for c in own_comps if c.ion == a.ion), key=lambda c: abs(c.z - a.z), default=None)
        if b is None:
            row["problems"].append(f"component {i} has no counterpart")
            continue
        for label, error in (("z", "ez"), ("b", "eb"), ("N", "eN"), ("x4", "ex")):
            old, new, sigma, own_sigma = getattr(a, label), getattr(b, label), getattr(a, error), getattr(b, error)
            if case.linear and label == "N":  # the original prints the error of log N, times 1e14
                sigma *= 1e-14 * old * np.log(10)
            if not finished:
                sigma = own_sigma  # the original gives no errors until it stops
            if sigma <= 0:
                continue
            rounding = 0.5 * 10.0 ** -PRINTED.get(label, 9) if case.linear else 0.0  # digits printed by the original
            difference = max(abs(new - old) - rounding, 0.0) / sigma
            constrained = sigma < abs(old) or label == "x4"
            if constrained:
                worst_error = max(worst_error, max(abs(own_sigma - sigma) - rounding, 0.0) / sigma)
            worst = max(worst, difference)
            row["parameters"].append(
                {
                    "component": i,
                    "ion": f"{a.element} {a.level}".strip(),
                    "parameter": label,
                    "original": old,
                    "pyvpfit": new,
                    "error": sigma,
                    "pyvpfit_error": own_sigma,
                    "difference": round(difference, 6),
                }
            )
    chi2 = abs(own_stats["chi2n"] / stats["chi2n"] - 1)
    quality, own_quality = read_quality(text), read_quality(own_text)
    spread = max((abs(p - q) for p, q in zip(quality, own_quality)), default=0.0)
    row.update(worst=worst, worst_error=worst_error, chi2_difference=chi2, quality_difference=spread, unit=unit)
    for value, limit, label in (
        (worst, MAX_SIGMA, "parameters"),
        (worst_error, MAX_ERROR, "error estimates"),
        (chi2, MAX_CHI2, "chi-squared"),
        (spread, case.quality, "quality statistics"),
    ):
        if value > limit:
            row["problems"].append(f"{label} differ by {value:.3g} (limit {limit:g})")
    if row["problems"]:
        row["status"] = "explained" if case.known else "fail"
        row["known"] = case.known
        if finished and own_stats["chi2n"] > stats["chi2n"] * (1 + MAX_CHI2):
            row["status"] = "fail"
            row["problems"].append("pyvpfit has the higher chi-squared")
    row["folder"], row["components"] = str(ours), comps
    return row


def check_model(row: dict, case: FitCase) -> None:
    """Compare the two models themselves, at identical parameters."""
    comps = row.pop("components", None)
    folder = row.pop("folder", None)
    if comps is None or folder is None:
        return
    row["model_difference"] = abs(model_at(case, Path(folder), comps) / row["original"]["chi2n"] - 1)
    if row["model_difference"] > MAX_MODEL:
        row["status"] = "fail"
        row["problems"].append(f"models differ at the same parameters by {row['model_difference']:.2g} in chi-squared")


def write_images(folder: Path) -> None:
    """The C IV spectrum as IRAF images."""
    wave, flux, err = np.loadtxt(HERE / "cases" / "civ.txt", skiprows=1)[:, :3].T
    header = fits.Header({"CRVAL1": wave[0], "CDELT1": wave[1] - wave[0], "CRPIX1": 1.0, "RESVEL": 6.6})
    for version, name in ((1, "one"), (2, "two")):
        write_imh(folder / f"{name}.imh", flux, header, version)
        write_imh(folder / f"{name}.sig.imh", err, header, version)


def compare_array(case: ArrayCase, reference: Path, output: Path) -> dict:
    files = {"in.26": IN26, **case.extra}
    theirs = prepare(output / "original" / f"rd_{case.name}", 3, files)
    ours = prepare(output / "pyvpfit" / f"rd_{case.name}", 3, files)
    if case.name.startswith("iraf"):
        write_images(theirs)
        write_images(ours)
    tail = "wt out.asc a\nex\n"
    reference_run(reference / "rdgen", reference / "atom.dat", theirs, "rd civ.txt\n" + case.commands + tail)
    own_run("pyvpfit.rdgen", ours, "rd civ.txt\n" + (case.own or case.commands) + tail)
    row: dict = {"name": f"rd_{case.name}", "title": case.title, "kind": "array", "status": "pass", "problems": []}
    try:
        a, b = (np.loadtxt(f / "out.asc", ndmin=2) for f in (theirs, ours))
    except (OSError, ValueError) as err:
        row.update(status="error", problems=[str(err)])
        return row
    if len(a) != len(b):
        row.update(status="fail", problems=[f"lengths differ: {len(a)} and {len(b)}"])
        return row
    part = slice(case.skip, len(a) - case.skip)
    if case.window:
        part = (a[:, 0] >= case.window[0]) & (a[:, 0] <= case.window[1])
    difference = np.abs(a[part] - b[part])
    if case.relative:
        difference /= np.maximum(np.abs(a[part]), 1e-30)
    row["worst"] = max(float(difference[:, k].max()) for k in case.columns)
    row["unit"] = "(relative)" if case.relative else ""
    if row["worst"] > case.tolerance:
        row.update(status="fail", problems=[f"arrays differ by {row['worst']:.3g} (limit {case.tolerance:g})"])
    return row


def compare_kramers(case: KramersCase, reference: Path, output: Path) -> dict:
    """Optical depth of the damping wings with the Kramers-Heisenberg profile in both programs."""
    name = f"kh_{case.low:.0f}_{case.column:.1f}"
    wave = np.linspace(case.low * 3.8, case.high * 3.8, 400)
    spectrum = "RESVEL 6.6\n" + "".join(f"{w:.6f} 1.0 0.01 1.0\n" for w in wave)
    region = f"{wave[3]:.3f} {wave[-4]:.3f}"
    files = {"kh.txt": spectrum, "fort.13": f"   *\nkh.txt 1 {region}\n   *\n H I {case.column} 2.8 20.0\n"}
    theirs = prepare(output / "original" / name, 3, files, "khspec 1.0D19\n")
    ours = prepare(output / "pyvpfit" / name, 3, files, "khspec 1.0D19\n")
    reference_run(reference / "vpfit", reference / "atom.dat", theirs, "d\n\nfort.13\ny\nas\n\nn\nn\n")
    own_run("pyvpfit.cli", ours, "d\n\nfort.13\nas\nn\nn\n")
    title = f"Kramers-Heisenberg, {case.low:.0f}-{case.high:.0f} A at rest, log N = {case.column:g}"
    row: dict = {"name": name, "title": title, "kind": "array", "unit": "flux", "status": "pass", "problems": []}
    try:
        a, b = (_profile(folder)[5:-5, 3] for folder in (theirs, ours))
    except (OSError, IndexError) as err:
        return {**row, "status": "error", "problems": [str(err)]}
    row["worst"] = float(np.abs(a - b).max())
    if row["worst"] > MAX_KRAMERS:
        row.update(status="fail", problems=[f"profiles differ by {row['worst']:.2g} (limit {MAX_KRAMERS:g})"])
    return row


def compare_measurements(reference: Path, output: Path) -> list[dict]:
    """Equivalent widths and upper limits, read from the printed output."""
    rows = []
    commands = "rd civ.txt\new 4644.2 4645.2\ntm 4644.2 4645.2\npw 5\nuc s\n0.16 6.6\n\nCIV 9.0 1.0 2.00001 CIV\nex\n"
    theirs = prepare(output / "original" / "rd_measure", 3, {})
    ours = prepare(output / "pyvpfit" / "rd_measure", 3, {})
    a = reference_run(reference / "rdgen", reference / "atom.dat", theirs, commands)
    b = own_run("pyvpfit.rdgen", ours, commands)

    def widths(text):
        match = re.search(r"^\W*(464\d\.\d+)\s+(\d\.\d+)\s+(\d\.\d+)\s*$", text, re.M)
        return [float(x) for x in match.groups()] if match else []

    def limit(text):
        match = re.search(r"SB\s+\S+\s+<(\d+\.\d+)", text)
        return [float(match.group(1))] if match else []

    def mean_depth(text):
        found = re.search(r"<1-data/cont>=\s*(\S+)\s*,\s*err=\s*(\S+)", text)
        return [float(x) for x in found.groups()] if found else []

    def printed_waves(text):
        return [float(x) for x in re.findall(r"^\s+[1-5]\s+(46\d\d\.\d+)", text, re.M)[:5]]

    for name, title, pick, allowed, unit in (
        ("rd_mean", "Mean depth and its error (tm)", mean_depth, 1e-6, ""),
        ("rd_print", "Printed wavelengths (pw)", printed_waves, 1e-6, "A"),
        ("rd_ew", "Equivalent width (ew)", widths, 1e-3, "A"),
        ("rd_limit", "Column density upper limit (uc)", limit, 0.05, "dex"),
    ):
        x, y = pick(a), pick(b)
        row: dict = {
            "name": name,
            "title": title,
            "kind": "value",
            "status": "pass",
            "problems": [],
            "original": x,
            "pyvpfit": y,
            "unit": unit,
        }
        if not x or len(x) != len(y):
            row.update(status="error", problems=["no value to compare"])
        else:
            row["worst"] = max(abs(p - q) for p, q in zip(x, y))
            if row["worst"] > allowed:
                row.update(status="fail", problems=[f"differs by {row['worst']:.3g} (limit {allowed:g})"])
        rows.append(row)
    return rows


OLD_SUMMARY = (
    "%% spec.txt 1 4642.0 4648.0 ! 1\n"
    " C IV 2.00001 0.00001 8.1 0.3 13.3 0.01 0 1.02 0.99 278 25\n"
    " C IV 2.0002 0.00001 12.1 0.3 12.3 0.01 0 0 0 0 0\n"
    "%% spec.txt 1 4650.0 4655.0 ! 1\n"
    " SiIV 2.0002 0.00001 12.1 0.3 12.3 0.01 0 2.0 1.25 100 50\n"
)


def compare_helpers(reference: Path, output: Path) -> list[dict]:
    """The small stand-alone programs that can be built from the original."""
    theirs, ours = (prepare(output / who / "helpers", 3, {"old.26": OLD_SUMMARY}) for who in ("original", "pyvpfit"))
    for folder in (theirs, ours):
        fits.PrimaryHDU(np.arange(5.0)).writeto(folder / "one.fits")

    def original(name: str, text: str) -> str:
        done = subprocess.run([str(reference / name)], input=text, cwd=theirs, capture_output=True, text=True, timeout=20)
        return done.stdout

    def own(name: str, *arguments: str) -> str:
        code = f"import sys; from pyvpfit.helpers import {name}_main as main; main(sys.argv[1:])"
        done = subprocess.run([sys.executable, "-c", code, *arguments], cwd=ours, capture_output=True, text=True)
        return done.stdout

    def sums(text: str) -> list[float]:
        found = re.search(r"old\.26\s+(.*)", text)
        return [float(x) for x in found.group(1).split()] if found else []

    a, b = sums(original("chisum26", "old.26\n\n")), sums(own("chisum26", "old.26"))
    original("ginsert", "old.26\n2\nAAA\nBBB\nnew.26\n")
    own("ginsert", "old.26", "new.26", "-a", "AAA", "-a", "BBB")
    for request in ("one.fits OBJECT Test", "one.fits CRVAL1 5.5", "one.fits EXTEND T d"):
        original("rhedit", request + "\n")
        own("rhedit", *request.split())

    def cards(folder: Path) -> list[tuple]:
        return [(c.keyword, c.value) for c in fits.getheader(folder / "one.fits").cards]

    def text(folder: Path) -> list[str]:
        return [line.rstrip() for line in (folder / "new.26").read_text().splitlines()]

    checks = (
        ("chisum26", "Total chi-squared of many fits", bool(a) and len(a) == len(b) and np.allclose(a, b, rtol=1e-6)),
        ("ginsert", "Insert lines into a file", text(theirs) == text(ours)),
        ("rhedit", "Edit a FITS header", cards(theirs) == cards(ours)),
    )
    return [
        {
            "name": f"helper_{name}",
            "title": f"{title} ({name})",
            "kind": "text",
            "status": "pass" if same else "fail",
            "problems": [] if same else ["output differs"],
        }
        for name, title, same in checks
    ]


def compare_display(reference: Path, output: Path) -> dict:
    """Fitted flux, pixel by pixel, after both programs have made the basic fit."""
    files = {"fort.13": f"   *\n{CIV.splitlines()[0]}\n   *\n{PAIR}"}  # one region: no menu to choose from
    theirs = prepare(output / "original" / "display", 3, files)
    ours = prepare(output / "pyvpfit" / "display", 3, files)
    reference_run(reference / "vpfit", reference / "atom.dat", theirs, "f\n\nfort.13\ny\nas\n\nn\nn\n")
    own_run("pyvpfit.cli", ours, "f\n\nfort.13\nas\nn\nn\n")
    row: dict = {"name": "display", "title": "Fitted profile of the basic case", "kind": "array", "unit": "flux",
                 "status": "pass", "problems": []}  # fmt: skip
    try:
        a, b = (_profile(folder) for folder in (theirs, ours))
    except OSError as err:
        return {**row, "status": "error", "problems": [str(err)]}
    inside = (a[:, 0] >= 4642) & (a[:, 0] <= 4648)
    row["worst"] = float(np.abs(a[inside, 3] - b[inside, 3]).max())
    if row["worst"] > 2e-5:
        row.update(status="fail", problems=[f"profiles differ by {row['worst']:.2g}"])
    return row


def _profile(folder: Path) -> np.ndarray:
    rows = [r.split()[:4] for r in (folder / "vpfit_chunk001.txt").read_text().splitlines()]
    return np.array([[float(x) for x in r] for r in rows if len(r) == 4 and r[0][0].isdigit()])


def table(header: list[str], rows: list[list[str]], style: str) -> str:
    if style == "md":
        lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
        return "\n".join(lines + ["| " + " | ".join(r) + " |" for r in rows]) + "\n"
    lines = [".. list-table::", "   :header-rows: 1", ""]
    for r in [header, *rows]:
        lines += [("   * - " if k == 0 else "     - ") + cell for k, cell in enumerate(r)]
    return "\n".join(lines) + "\n"


def report(rows: list[dict], style: str) -> str:
    """The comparison as Markdown or reStructuredText."""
    code = "`" if style == "md" else "``"
    passed = sum(r["status"] == "pass" for r in rows)
    fits = [r for r in rows if r["kind"] == "fit" and "worst" in r]
    others = [r for r in rows if r["kind"] != "fit"]
    explained = [r for r in rows if r["status"] == "explained"]
    failed = len(rows) - passed - len(explained)
    out = [
        f"**{passed} of {len(rows)} comparisons agree within tolerance; {len(explained)} differ for an understood "
        f"reason; {failed} fail** "
        f"({platform.system()} {platform.machine()}, Python {platform.python_version()}).\n"
    ]
    out.append(
        table(
            [
                "Fit",
                "What it tests",
                "χ²/ν original",
                "χ²/ν pyvpfit",
                "Largest parameter difference (σ)",
                "Model difference at same parameters",
                "Status",
            ],
            [
                [
                    f"{code}{r['name']}{code}",
                    r["title"],
                    f"{r['original']['chi2n']:.7f}",
                    f"{r['pyvpfit']['chi2n']:.7f}",
                    f"{r['worst']:.5f}" if r["parameters"] else "n/a",
                    f"{r.get('model_difference', 0):.1e}",
                    r["status"],
                ]
                for r in fits
            ],
            style,
        )
    )
    out.append(
        table(
            ["Other output", "Largest difference", "Status"],
            [[r["title"], f"{r['worst']:.2g} {r['unit']}".strip() if "worst" in r else "identical" if r["status"] == "pass" else "n/a", r["status"]] for r in others],
            style,
        )
    )
    for title, status in (("Understood differences", "explained"), ("Failures", "fail"), ("Errors", "error")):
        notes = [
            f"* {code}{r['name']}{code}: "
            + (
                f"{r['known']} ({'; '.join(r['problems'])})."
                if status == "explained"
                else "; ".join(r["problems"]) + "."
            )
            for r in rows
            if r["status"] == status
        ]
        if notes:
            out.append(f"{title}:\n\n" + "\n".join(notes) + "\n")
    basic = next((r for r in fits if r["name"] == "basic"), None)
    if basic:
        out.append(f"Parameters of the {code}basic{code} case, with 1σ errors:\n")
        digits = {"z": 9, "b": 4, "N": 5}
        out.append(
            table(
                ["Component", "Parameter", "Original", "pyvpfit", "Difference (σ)"],
                [
                    [
                        f"{p['component']} ({p['ion']})",
                        "log N" if p["parameter"] == "N" else p["parameter"],
                        f"{p['original']:.{digits[p['parameter']]}f} ± {p['error']:.{digits[p['parameter']]}f}",
                        f"{p['pyvpfit']:.{digits[p['parameter']]}f} ± {p['pyvpfit_error']:.{digits[p['parameter']]}f}",
                        f"{p['difference']:.5f}",
                    ]
                    for p in basic["parameters"]
                ],
                style,
            )
        )
    return "\n".join(out)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("reference", type=Path, help="folder given to build_reference.py")
    parser.add_argument("--output", type=Path, default=Path("build/comparison"))
    args = parser.parse_args()
    source, output = (args.reference / "vpfit12.4").resolve(), args.output.resolve()
    with ThreadPoolExecutor(4) as pool:
        fit_rows = [pool.submit(compare_fit, c, source, output) for c in FITS]
        arrays = [pool.submit(compare_array, c, source, output) for c in ARRAYS]
        kramers = [pool.submit(compare_kramers, c, source, output) for c in KRAMERS]
        rows = [f.result() for f in fit_rows + arrays + kramers]
    for row, case in zip(rows, FITS):
        check_model(row, case)
    rows += compare_measurements(source, output)
    rows.append(compare_display(source, output))
    rows += compare_helpers(source, output)
    (output / "results.json").write_text(json.dumps({"rows": rows, "fits": [asdict(c) for c in FITS]}, indent=1))
    for style in ("md", "rst"):
        (output / f"comparison.{style}").write_text(report(rows, style))
    print(report(rows, "md"))
    return 0 if all(r["status"] in ("pass", "explained") for r in rows) else 1


if __name__ == "__main__":
    raise SystemExit(main())
