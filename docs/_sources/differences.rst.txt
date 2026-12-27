Differences from VPFIT
======================

pyvpfit was written from the published manuals and the physics of line absorption, and checked by running VPFIT, not by
translating it.

Numerical differences
---------------------

* **Damping wings.** VPFIT's far wings are 0.065% weaker than the exact Voigt function used here. For a damped Ly-α
  line this changes log *N* by about 0.0003.
* **Kramers–Heisenberg profile.** pyvpfit sums the full series, and with ``khspec`` on its wing correction differs from
  VPFIT's. In one test at rest wavelength 1230 Å the ratio to the Voigt wing was 1.065 for VPFIT and about 1.02
  here. The option is off by default in both programs. **Results with khspec have not been verified against VPFIT.**
* **Tied widths with an assumed turbulence or temperature.** VPFIT's error on *b* was 20% smaller than a direct χ² scan
  gives in the test case; pyvpfit agrees with the scan.
* Iteration counts differ, as the minimiser is a different implementation.

Not included
------------

* IRAF ``.imh`` images; convert them to FITS.
* The setup options ``distortion``, ``absigp`` and ``lognscale``; a message says so.
* The undocumented helper programs ``tabsort``, ``atomtab``, ``flgen``, ``gen_vpin``, ``ginsert``, ``chisum26`` and
  ``rhedit``.

Automatic line addition follows the documented strategy, but in crowded spectra it may add lines in a different order
from VPFIT and so reach a different, equally acceptable, set.

Not every RDGEN command has been compared with the original: those that have are listed in :doc:`verification`. The others
have only their own tests.

Licence
-------

pyvpfit is distributed under the MIT licence. VPFIT and RDGEN are by R. F. Carswell and J. K. Webb, under the GNU General
Public License. The unmodified copy in ``reference/`` keeps that licence and is not part of the installed package. Please
cite VPFIT (Carswell & Webb 2014, Astrophysics Source Code Library, ascl:1408.015) for the method.
