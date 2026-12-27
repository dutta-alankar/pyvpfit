Plots
=====

PGPLOT is replaced by two modern libraries. The numbers plotted are unchanged.

* **Plotly** draws the browser interface, the HTML reports and ``pyvpfit view``: zoom, pan and read values with the
  mouse. ::

     pyvpfit view spectrum.fits -o spectrum.html
     pyvpfit view spectrum.fits --stack hiion -z 2.0 -o stack.html

* **matplotlib** draws the plots of the prompted programs. In a script without a screen, or after ``pg name.pdf``, they
  are saved to a file: PNG, PDF, SVG or PostScript.

Plot commands
-------------

The prompted programs take VPFIT's plot commands:

.. include:: generated/plot.rst

Cursor keys
-----------

With ``pg`` in ``pyrdgen`` the plot window responds to:

.. include:: generated/cursor.rst
