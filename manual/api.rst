Python interface
================

.. literalinclude:: ../examples/fit_example.py
   :language: python

.. automodule:: pyvpfit.api
   :members:

.. autoclass:: pyvpfit.FitOptions
   :members:

Spectra
-------

.. automodule:: pyvpfit.spectrum
   :members: Spectrum, load_spectrum, write_fits, write_ascii

Start files and atomic data
---------------------------

.. automodule:: pyvpfit.startfile
   :members: Component, RegionSpec, FitSet, read_start, read_components

.. autoclass:: pyvpfit.AtomTable
   :members:

Reports
-------

.. automodule:: pyvpfit.report
   :members: region_figure, spectrum_figure, velocity_figure, html_report

Measurements
------------

.. automodule:: pyvpfit.absorption
   :members:
