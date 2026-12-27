"""pyvpfit: Voigt profile fitting of absorption-line spectra."""

from .api import Fit, fit, fit_file
from .atomdata import AtomTable
from .autofit import FitOptions
from .setupfile import Setup
from .spectrum import Spectrum, load_spectrum
from .startfile import Component, FitSet, RegionSpec, read_start

__version__ = "0.1.0"
__all__ = [
    "AtomTable",
    "Component",
    "Fit",
    "FitOptions",
    "FitSet",
    "RegionSpec",
    "Setup",
    "Spectrum",
    "fit",
    "fit_file",
    "load_spectrum",
    "read_start",
]
