# Reference material

`vpfit12.4.zip` is the original VPFIT 12.4 distribution by R. F. Carswell and J. K. Webb, unmodified
(sha256 `50da5a270d80ffea1e270820c3cc76cb928fa6d53241aa0137a63fe510314173`). It is a **separate work under the GNU
General Public License**; the MIT licence of pyvpfit does not apply to it. It is kept here only so that the original
can be compiled and compared, and it is not included in the pyvpfit package.

| File | Purpose |
|---|---|
| `make_spectra.py` | makes the synthetic test spectra in `cases/` without using pyvpfit |
| `build_reference.py` | compiles VPFIT, RDGEN and three helper programs from the zip (gfortran, CFITSIO; plotting library replaced by stubs) |
| `compare.py` | runs both programs on the same input; writes `results.json`, `comparison.md`, `comparison.rst` |
| `figures.py` | draws the comparison figures |
| `update_readme.py` | puts the latest table into the main README |

    python reference/build_reference.py build/reference
    python reference/compare.py build/reference --output build/comparison

The comparison exits with an error if any case fails.
