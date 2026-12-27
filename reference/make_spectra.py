"""Make the extra synthetic spectra used by the comparison (already in ``cases/``).

This does not use pyvpfit, so the comparison data are independent of the code under test.
"""

from pathlib import Path

import numpy as np
from scipy.special import wofz

C = 299792.458
# wavelength, oscillator strength, damping constant (values as in the atomic data table)
LINES = {
    "HI": [(1215.6701, 0.416400, 6.265e8), (1025.7223, 0.079120, 1.897e8)],
    "CIV": [(1548.2041, 0.189900, 2.642e8), (1550.7812, 0.094750, 2.628e8)],
    "SiIV": [(1393.76018, 0.513, 8.80e8), (1402.77291, 0.254, 8.62e8)],
}


def spectrum(path, start, npix, comps, noise, seed, fwhm=6.6, step=2.5, sub=9):
    """Write a spectrum on a log-linear grid of ``step`` km/s pixels."""
    wave = start * np.exp(np.arange(npix) * step / C)
    fine = start * np.exp((np.arange(npix * sub) - (sub - 1) / 2) / sub * step / C)
    tau = np.zeros_like(fine)
    for ion, logn, z, b in comps:
        for rest, f, gamma in LINES[ion]:
            u = C * (rest * (1 + z) / fine - 1) / b
            a = gamma * rest * 1e-13 / (4 * np.pi * b)
            tau += 10**logn * f * rest * 1.4973612e-15 / b * wofz(u + 1j * a).real
    sigma = fwhm / 2.354820045 / (step / sub)
    x = np.arange(-120, 121)
    kernel = np.exp(-0.5 * (x / sigma) ** 2)
    flux = np.convolve(np.pad(np.exp(-tau), 120, mode="edge"), kernel / kernel.sum(), "valid")
    flux = flux.reshape(-1, sub).mean(axis=1) + np.random.default_rng(seed).normal(0, noise, npix)
    with open(path, "w") as out:
        out.write(f"RESVEL {fwhm}\n")
        for w, d in zip(wave, flux):
            out.write(f"{w:.6f} {d:.7f} {noise} 1.0\n")


if __name__ == "__main__":
    here = Path(__file__).parent / "cases"
    forest = [("HI", 15.3, 2.8000, 28.0), ("HI", 13.6, 2.8021, 22.0), ("HI", 13.1, 2.7985, 30.0)]
    spectrum(here / "lya.txt", 4590.0, 2200, forest, 0.02, 11)
    spectrum(here / "lyb.txt", 3880.0, 1800, forest, 0.03, 12)
    spectrum(here / "damped.txt", 4500.0, 6000, [("HI", 20.4, 2.8000, 25.0)], 0.02, 13)
    thermal = [("CIV", 13.5, 2.0, 10.0), ("SiIV", 13.0, 2.0, 7.38)]
    spectrum(here / "si4c4.txt", 4170.0, 13500, thermal, 0.01, 14)
