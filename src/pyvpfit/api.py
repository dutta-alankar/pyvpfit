"""High-level Python interface: ``fit`` and ``fit_file``."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .atomdata import AtomTable
from .autofit import AutoFitter, FitOptions
from .fitter import FitResult
from .lsf import Resolution
from .model import Region
from .setupfile import Setup
from .spectrum import Spectrum, load_spectrum
from .startfile import FitSet, RegionSpec, read_start


@dataclass
class Fit:
    """A finished fit: its result and the specification it came from."""

    result: FitResult
    fitset: FitSet
    setup: Setup
    log_n: bool
    good: bool

    def summary(self) -> str:
        """The fort.26 style text."""
        from .output import summary_text

        return summary_text(self.result, self.fitset.regions, self.setup, self.log_n, bad=not self.good)

    def plot(self, index: int = 0, components: bool = True, theme: str | None = None) -> Any:
        """Interactive Plotly figure of one region, counted from 0. A notebook displays it.

        ``theme`` is ``light`` or ``dark``; by default ``$PYVPFIT_THEME``, or else light.
        """
        from .report import region_figure

        return region_figure(self, index, components, theme)

    def _repr_html_(self) -> str:
        """Statistics and parameters, shown when a notebook cell ends with a fit."""
        from .report import fit_table

        return fit_table(self)


def make_regions(
    specs: list[RegionSpec],
    setup: Setup,
    vfwx: float = 1.0,
    loader: Callable[..., Spectrum] = load_spectrum,
    ask: Callable[[RegionSpec], Resolution] | None = None,
) -> list[Region]:
    """Load the data for each region and work out its instrument profile."""
    cache: dict[tuple[str, int], Spectrum] = {}
    regions = []
    for number, spec in enumerate(specs, 1):
        key = (spec.filename, spec.order)
        if key not in cache:
            cache[key] = loader(
                *key, sigscale=setup.sigscale or (setup.sigscalemult if setup.sigscalemult != 1.0 else None)
            )
        data = cache[key]
        resolution = Resolution.from_options(spec.options, vfwx) or data.resolution
        if not resolution.specified:
            if ask is None:
                raise ValueError(f"no instrument resolution given for {spec.filename}; add e.g. vfwhm=6.6")
            resolution = ask(spec)
        regions.append(Region(data, spec, resolution, setup, number))
    return regions


def fit(
    fitset: FitSet,
    setup: Setup | None = None,
    table: AtomTable | None = None,
    options: FitOptions | None = None,
    vfwx: float = 1.0,
    evaluate_only: bool = False,
    **callbacks,
) -> Fit:
    """Fit one set of regions and components."""
    setup = setup or Setup.load()
    table = table or AtomTable.load()
    options = options or FitOptions()
    ask = callbacks.pop("ask", None)
    loader = callbacks.pop("loader", load_spectrum)
    regions = make_regions(fitset.regions, setup, vfwx, loader, ask)
    auto = AutoFitter(regions, fitset.components, table, setup, options, **callbacks)
    result = auto.evaluate() if evaluate_only else auto.run()
    return Fit(result, fitset, setup, options.log_n, auto.acceptable(result))


def fit_file(
    path: str | Path,
    setup: Setup | None = None,
    table: AtomTable | None = None,
    options: FitOptions | None = None,
    **kwargs,
) -> list[Fit]:
    """Fit every set in a fort.13 or fort.26 style start file."""
    setup = setup or Setup.load()
    table = table or AtomTable.load()
    return [fit(s, setup, table, options, **kwargs) for s in read_start(path, setup.novars)]
