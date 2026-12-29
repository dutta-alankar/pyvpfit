Plots
=====

PGPLOT is replaced by two modern libraries. The numbers plotted are unchanged.

* **Plotly** draws the browser interface, the HTML reports and ``pyvpfit view``: zoom, pan and read values with the
  mouse. ::

     pyvpfit view spectrum.fits -o spectrum.html
     pyvpfit view spectrum.fits --stack hiion -z 2.0 -o stack.html

* **matplotlib** draws the plots of the prompted programs. In a script without a screen, or after ``pg name.pdf``, they
  are saved to a file: PNG, PDF, SVG or PostScript.

Light and dark themes
---------------------

Plots are drawn on white unless you choose the dark theme:

* ``pyvpfit fit fort.13 --html report.html --theme dark``, and the same option for ``pyvpfit view``;
* ``result.plot(theme="dark")`` in Python, also for ``html_report`` and the functions of ``pyvpfit.report``;
* ``th dark`` as a plot command in ``pyvpfit`` and ``pyrdgen``, or in the ``VPFPLOTS`` file;
* ``export PYVPFIT_THEME=dark`` for all of these at once.

The browser interface follows the setting of your system or browser. The *Theme* buttons at the top right change it to
light or dark, and your browser remembers the choice.

.. image:: _static/gui.png
   :class: only-light
   :alt: The browser interface with a spectrum, two regions and two lines

.. image:: _static/gui-dark.png
   :class: only-dark
   :alt: The browser interface with a spectrum, two regions and two lines

Plot commands
-------------

The prompted programs take VPFIT's plot commands:

.. include:: generated/plot.rst

Cursor keys
-----------

With ``pg`` in ``pyrdgen`` the plot window responds to:

.. include:: generated/cursor.rst
