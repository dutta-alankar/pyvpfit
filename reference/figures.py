"""Draw the figures of the README and manual, in light and dark, from a finished comparison.

python reference/figures.py build/comparison manual/_static
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("agg")
import matplotlib.pyplot as plt

from pyvpfit.theme import Palette, palette


def style(c: Palette) -> dict[str, object]:
    """Matplotlib settings for one theme."""
    return {
        "font.size": 10, "axes.edgecolor": c.muted, "axes.labelcolor": c.ink, "xtick.color": c.muted,
        "ytick.color": c.muted, "axes.spines.top": False, "axes.spines.right": False, "text.color": c.ink,
        "figure.facecolor": c.paper, "axes.facecolor": c.paper, "savefig.facecolor": c.paper,
    }  # fmt: skip


def fitted(folder: Path) -> np.ndarray:
    """Wavelength, data, error, fit from an ASCII plot file."""
    rows = [r.split()[:4] for r in (folder / "vpfit_chunk001.txt").read_text().splitlines()]
    return np.array([[float(x) for x in r] for r in rows if len(r) == 4 and r[0][0].isdigit()])


def overlay(comparison: Path, path: Path, c: Palette) -> None:
    """Data with both fits, and the difference between the fits."""
    a, b = (fitted(comparison / who / "display") for who in ("original", "pyvpfit"))
    cut = (a[:, 0] >= 4642) & (a[:, 0] <= 4648)
    a, b = a[cut], b[cut]
    fig, (top, low) = plt.subplots(2, 1, figsize=(7.5, 4.6), sharex=True, height_ratios=[3, 1.2], layout="constrained")
    top.step(a[:, 0], a[:, 1], where="mid", color=c.muted, lw=0.9, label="data")
    top.plot(a[:, 0], a[:, 3], color=c.parts, lw=4, alpha=0.55, label="VPFIT 12.4")
    top.plot(b[:, 0], b[:, 3], color=c.total, lw=1.4, label="pyvpfit")
    top.set_ylabel("Normalised flux")
    top.legend(frameon=False, loc="lower right")
    top.set_title("C IV 1548 at z = 2: the same start file fitted by both programs", loc="left", fontsize=10)
    low.plot(a[:, 0], 1e6 * (b[:, 3] - a[:, 3]), color=c.total, lw=1.2)
    low.axhline(0, color=c.muted, lw=0.6)
    low.set_ylabel("pyvpfit − VPFIT\n(10⁻⁶)")
    low.set_xlabel("Vacuum wavelength (Å)")
    fig.savefig(path, dpi=150, metadata={"Software": None})
    plt.close(fig)


def differences(comparison: Path, path: Path, c: Palette) -> None:
    """Largest parameter difference of every fit, in units of the 1-sigma error."""
    rows = [r for r in json.loads((comparison / "results.json").read_text())["rows"] if r.get("parameters")]
    rows.reverse()
    fig, ax = plt.subplots(figsize=(7.5, 0.6 + 0.27 * len(rows)), layout="constrained")
    y = np.arange(len(rows))
    values = np.maximum([r["worst"] for r in rows], 1e-5)
    known = np.array([r["status"] != "pass" for r in rows])
    ax.hlines(y, 1e-5, values, color=c.error, lw=1.5)
    ax.plot(values[~known], y[~known], "o", color=c.total, ms=7, label="within tolerance")
    if known.any():
        ax.plot(values[known], y[known], "D", color=c.parts, ms=7, label="listed as different")
    ax.axvline(1, color=c.muted, lw=0.8, ls="--")
    ax.annotate("1σ", (1, len(rows) - 0.4), xytext=(-4, 0), textcoords="offset points", ha="right", color=c.muted)
    ax.set_xscale("log")
    ax.set_xlim(1e-5, 2)
    ax.set_yticks(y, [r["name"] for r in rows], color=c.ink)
    ax.set_xlabel("Largest difference of any fitted parameter from VPFIT 12.4 (units of its 1σ error)")
    ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncols=2)
    fig.savefig(path, dpi=150, metadata={"Software": None})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("comparison", type=Path)
    parser.add_argument("target", type=Path)
    args = parser.parse_args()
    args.target.mkdir(parents=True, exist_ok=True)
    for theme, suffix in (("light", ""), ("dark", "-dark")):
        colours = palette(theme)
        with plt.rc_context(style(colours)):
            overlay(args.comparison, args.target / f"overlay{suffix}.png", colours)
            differences(args.comparison, args.target / f"differences{suffix}.png", colours)
