Comparison with VPFIT 12.4
==========================

On every push, GitHub Actions compiles the original VPFIT and RDGEN from the distribution kept in ``reference/``, runs
both programs on the same input, and rebuilds this page. The spectra are synthetic, with known noise.

.. image:: _static/differences.png
   :alt: Largest parameter difference for each test fit, in units of the error

The ``thermal`` case is not in the figure, because VPFIT does not finish it.

A fit passes if every parameter agrees within 0.02σ, every error within 1%, χ² within 1 part in 10⁴ and the quality
statistics within 0.005. Independently, pyvpfit's model evaluated at the original's solution must give the same χ²
within 2 parts in 10⁴. Cases marked *explained* exceed one of the first limits for the reason stated; they do not
count as agreement.

.. include:: generated/comparison.rst
