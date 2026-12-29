Comparison with VPFIT 12.4
==========================

On every push, GitHub Actions compiles the original VPFIT and RDGEN from the distribution kept in ``reference/``, runs
both programs on the same input, and rebuilds this page. The spectra are synthetic, with known noise.

.. image:: _static/differences.png
   :class: only-light
   :alt: Largest parameter difference for each test fit, in units of the error

.. image:: _static/differences-dark.png
   :class: only-dark
   :alt: Largest parameter difference for each test fit, in units of the error

VPFIT does not finish the ``thermal`` case, so its last iteration is used, with the errors of pyvpfit. It is stuck at χ² =
419.64. Started from pyvpfit's solution, VPFIT itself reports χ² = 416.44, which is lower, so pyvpfit has the better fit.
The cause is described under *Tied widths* in :doc:`differences`.

A fit passes if every parameter agrees within 0.02σ, every error within 1%, χ² within 1 part in 10⁴ and the quality
statistics within 0.005 (0.02 for ``kramers``, where tiny changes of the model turn the sign of a few of its 4153
residuals). Independently, pyvpfit's model evaluated at the original's solution must give the same χ²
within 2 parts in 10⁴. Cases marked *explained* exceed one of the first limits for the reason stated; they do not
count as agreement. Three cases use the pyvpfit option ``vpfitderivs``, as their titles say: with the default, correct
derivatives the errors differ from those of VPFIT for the reasons in :doc:`differences`.

The spectra compared for the Kramers–Heisenberg profile are the wings of single H I lines at three column densities.

.. include:: generated/comparison.rst
