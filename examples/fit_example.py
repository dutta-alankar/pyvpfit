"""Fit the example and print the parameters."""

from pathlib import Path

from pyvpfit import Setup, fit_file
from pyvpfit.report import html_report

if __name__ == "__main__":
    import os

    os.chdir(Path(__file__).parent)
    done = fit_file("fort.13", Setup.load("setup.dat"))[0]
    for c in done.result.components:
        print(f"{c.element} {c.level}  z={c.z:.7f}±{c.ez:.7f}  b={c.b:.2f}±{c.eb:.2f}  logN={c.N:.3f}±{c.eN:.3f}")
    print(f"reduced chi-squared {done.result.reduced:.4f}, probability {done.result.prob:.3f}")
    html_report([done], "report.html")
