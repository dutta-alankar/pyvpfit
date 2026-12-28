"""Fit two C IV lines, giving the regions and first guesses in Python."""

from pathlib import Path

from pyvpfit import Component, FitSet, RegionSpec, Setup, fit
from pyvpfit.report import html_report

setup = Setup.load("setup.dat")
start = FitSet(
    regions=[
        RegionSpec("civ.txt", 1, 4642.0, 4648.0),  # file, spectrum number, wavelength range
        RegionSpec("civ.txt", 1, 4650.0, 4655.0),
    ],
    components=[
        Component("C", "IV", 13.2, 2.00001, 9.0),  # element, ionisation, log N, z, b
        Component("C", "IV", 12.8, 2.00022, 10.0),
    ],
)
done = fit(start, setup)

for c in done.result.components:
    print(f"{c.element} {c.level}  z={c.z:.7f}±{c.ez:.7f}  b={c.b:.2f}±{c.eb:.2f}  logN={c.N:.3f}±{c.eN:.3f}")
print(f"reduced chi-squared {done.result.reduced:.4f}, probability {done.result.prob:.3f}")

Path("fort.26").write_text(done.summary())
html_report([done], "report.html")
