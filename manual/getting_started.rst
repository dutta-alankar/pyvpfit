Getting started
===============

This walkthrough fits two blended C IV lines at z = 2 in a small synthetic spectrum. There are four ways to do it, and
all run the same calculation:

* :ref:`a command <start-command>` or :ref:`a Python script <start-script>`, for work to be repeated,
* :ref:`questions in the terminal <start-prompts>`, as in VPFIT,
* :ref:`the browser <start-browser>`, to choose regions and lines with the mouse,
* :doc:`a Jupyter notebook <notebook>`.

Install pyvpfit and get the example files::

   pip install git+https://github.com/dutta-alankar/pyvpfit
   git clone https://github.com/dutta-alankar/pyvpfit
   cd pyvpfit/examples
   export VPFSETUP=setup.dat

``VPFSETUP`` names the file with the limits and stopping rules of the fit (:doc:`setup`).

What a fit needs
----------------

``civ.txt`` is the spectrum: wavelength, flux, error and continuum in columns. Its first line, ``RESVEL 6.6``, gives the
instrument resolution (FWHM) in km/s.

``fort.13`` is the start file. It lists the wavelength regions to fit, then a first guess for each line: ion, log column
density, redshift and Doppler parameter in km/s (:doc:`startfiles`).

.. literalinclude:: ../examples/fort.13
   :language: text

.. _start-command:

From the command line
---------------------

::

   pyvpfit fit fort.13 --html report.html

This fits without asking anything. It writes the results to ``fort.26``, and an interactive page to ``report.html``
(`see it <example-report.html>`__). ``fort.26`` contains:

.. literalinclude:: generated/fort.26
   :language: text

Each line has the redshift, Doppler parameter and log column density, each followed by its error. The reduced χ² is the
second number after ``Stats:``. :doc:`fitting` explains the rest.

.. _start-script:

From a Python script
--------------------

Save this as ``my_fit.py`` and run ``python my_fit.py``. It needs no start file:

.. literalinclude:: ../examples/script_example.py
   :language: python

It prints:

.. literalinclude:: generated/script.txt
   :language: text

To use a start file instead, call ``fit_file("fort.13", setup)``, which returns a list with one fit for each set in the
file. :doc:`api` describes all functions.

.. _start-prompts:

Interactively in the terminal
-----------------------------

``pyvpfit`` alone asks the questions of VPFIT. Option ``i`` builds the fit from the spectrum, without a start file. Your
replies follow the ``>``; press Enter alone to accept a default or to finish a list.

.. literalinclude:: generated/session_fit.txt
   :language: text

Here the regions are typed. If you reply ``y`` to ``Plot? [y]``, a plot window opens instead: press ``e`` at each edge of
the region, then ``q`` (:doc:`plotting`). For each line, give the ion and transition, then the observed wavelength
of its centre. pyvpfit estimates the first guess from the data.

The second region holds the other line of the doublet, 1550 Å, so it needs no new lines. The results are in ``fort.26``
as before. They agree with those above to a small fraction of the errors, although the first guesses were different.

``pyrdgen`` works in the same way, for looking at and changing spectra (:doc:`rdgen`). This session reads the spectrum,
measures an equivalent width (wavelength, equivalent width and its error, in Å), smooths the data, and saves them:

.. literalinclude:: generated/session_rdgen.txt
   :language: text

.. _start-browser:

Interactively in the browser
----------------------------

::

   pyvpfit gui civ.txt

1. Drag across an absorption line to add a region. Add one for each line of the doublet.
2. Select *Click to add a line*, choose the ion, and click on the centre of each component.
3. Press *Fit*. The plots, parameters and statistics appear below.
4. *Save start file* and *Save results* download ``fort.13`` and ``fort.26``.

``pyvpfit gui --start fort.13`` starts with the regions and lines of a start file.

.. image:: _static/gui.png
   :class: only-light
   :alt: The browser interface with a spectrum, two regions and two lines

.. image:: _static/gui-dark.png
   :class: only-dark
   :alt: The browser interface with a spectrum, two regions and two lines

In a Jupyter notebook
---------------------

A notebook shows the parameters and zoomable plots below each cell, and can hold the browser interface too:
:doc:`notebook`.
