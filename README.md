# pyvpfit

[![CI](https://github.com/dutta-alankar/pyvpfit/actions/workflows/ci.yml/badge.svg)](https://github.com/dutta-alankar/pyvpfit/actions/workflows/ci.yml)
[![Manual](https://github.com/dutta-alankar/pyvpfit/actions/workflows/docs.yml/badge.svg)](https://dutta-alankar.github.io/pyvpfit/)

Voigt profile fitting of absorption lines in spectra, in Python: a replacement for VPFIT 12.4 and RDGEN that reads the
same start files, setup files, atomic data and spectra, and writes the same summaries. No Fortran compiler, PGPLOT or
CFITSIO is needed.

**[Read the manual](https://dutta-alankar.github.io/pyvpfit/)**, beginning with
[Getting started](https://dutta-alankar.github.io/pyvpfit/getting_started.html)

    pip install git+https://github.com/dutta-alankar/pyvpfit

## Use

    cd examples
    export VPFSETUP=setup.dat
    pyvpfit fit fort.13 --html report.html    # fit without prompts, with an interactive report
    pyvpfit gui --start fort.13               # choose regions and lines in the browser
    pyvpfit                                   # the same questions as VPFIT
    pyrdgen                                   # the RDGEN commands

```python
from pyvpfit import Setup, fit_file

result = fit_file("fort.13", Setup.load("setup.dat"))[0].result
for c in result.components:
    print(c.element, c.level, c.z, c.b, c.N)
```

In a Jupyter notebook, a fit shows its parameters, and `result.plot()` a zoomable plot. Try
[`examples/getting_started.ipynb`](examples/getting_started.ipynb), or
[see it with its output](https://dutta-alankar.github.io/pyvpfit/notebook.html).

## Sample output

`fort.26` for the example, two blended C IV lines at z = 2:

```text
%% civ.txt          1   4642.0000   4648.0000    !    1
%% civ.txt          1   4650.0000   4655.0000    !    2
! Stats:   4     1.0286775  284  278  0.358  0  AICc:     298.28
 C IV     2.0000011964    0.0000026948     8.16113      0.30398  13.308648    0.018285  0 !
 C IV     2.0001989283    0.0000123168    12.30508      1.41128  12.872399    0.049712  0 !
```

The browser interface:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="manual/_static/gui-dark.png">
  <img alt="Browser interface with a spectrum, two regions and two lines" src="manual/_static/gui.png">
</picture>

The interactive report:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="manual/_static/report-dark.png">
  <img alt="Report with parameters and plots of the fit" src="manual/_static/report.png">
</picture>

## Agreement with VPFIT 12.4

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="manual/_static/overlay-dark.png">
  <img alt="The same line fitted by both programs" src="manual/_static/overlay.png">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="manual/_static/differences-dark.png">
  <img alt="Largest parameter difference of every test fit, in units of its error" src="manual/_static/differences.png">
</picture>

GitHub Actions compiles the original programs on every push, runs both on the same input, and updates this section.
*Explained* means that a difference exceeds the tolerance for the reason given; it is not counted as agreement.

<!-- comparison:start -->
**78 of 79 comparisons agree within tolerance; 1 differ for an understood reason; 0 fail** (Linux x86_64, Python 3.12.16).

| Fit | What it tests | χ²/ν original | χ²/ν pyvpfit | Largest parameter difference (σ) | Model difference at same parameters | Status |
|---|---|---|---|---|---|---|
| `basic` | Two blended C IV components, two regions | 1.0286738 | 1.0286775 | 0.00015 | 3.6e-06 | pass |
| `add` | Automatic line addition from one component | 1.0286738 | 1.0286775 | 0.00082 | 3.6e-06 | pass |
| `guess` | No first guesses: found and fitted automatically | 1.0449260 | 1.0449288 | 0.00091 | 2.7e-06 | pass |
| `continuum` | Continuum level and slope, and zero level | 1.0321423 | 1.0321447 | 0.00036 | 2.3e-06 | pass |
| `shift` | Velocity shift between regions | 1.0264115 | 1.0264152 | 0.00107 | 3.6e-06 | pass |
| `fixed` | Fixed redshift and fixed Doppler parameter | 1.0777141 | 1.0777118 | 0.00032 | 2.1e-06 | pass |
| `summed` | Summed column density | 1.0286738 | 1.0286775 | 0.00037 | 3.6e-06 | pass |
| `tied_b` | Tied Doppler parameters | 1.0662666 | 1.0662698 | 0.00290 | 3.0e-06 | pass |
| `alpha` | Fourth parameter: change in the fine-structure constant | 1.0264113 | 1.0264151 | 0.00123 | 3.7e-06 | pass |
| `errors` | Error estimates and statistics without fitting | 2.2176407 | 2.2176623 | 0.00000 | 9.7e-06 | pass |
| `include` | Earlier results held fixed; VPFIT's derivatives | 0.9768184 | 0.9768245 | 0.00683 | 5.2e-06 | pass |
| `linear` | Linear column densities | 1.0286738 | 1.0286775 | 0.00444 | 9.5e-05 | pass |
| `lyman` | Saturated H I: Ly-alpha and Ly-beta together | 1.0402933 | 1.0402924 | 0.00041 | 8.6e-07 | pass |
| `damped` | Damped Ly-alpha line | 1.0176633 | 1.0176633 | 0.01437 | 5.9e-08 | pass |
| `kramers` | Kramers-Heisenberg profile: errors and statistics at the best fit | 1.0401689 | 1.0401963 | 0.00000 | 2.6e-05 | pass |
| `scaling` | Internal scaling of log N and other step sizes | 1.0286738 | 1.0286775 | 0.00022 | 3.6e-06 | pass |
| `thermal` | C IV and Si IV tied, with b thermally scaled | 1.1101548 | 1.1017163 | 1.71071 | 4.0e-05 | explained |
| `thermal_at` | The original evaluated at pyvpfit's solution of the case above; VPFIT's derivatives | 1.1017056 | 1.1017163 | 0.00000 | 9.7e-06 | pass |
| `assumed` | C IV and Si IV tied, turbulence assumed; VPFIT's derivatives | 0.9081633 | 0.9081723 | 0.00083 | 9.9e-06 | pass |
| `turbulent` | C IV and Si IV tied: turbulence and temperature solved for | 0.9105718 | 0.9105809 | 0.00071 | 9.9e-06 | pass |

| Other output | Largest difference | Status |
|---|---|---|
| Generated Voigt profile (gp) | 2.5e-06 | pass |
| Divide by continuum (dc) | 3.8e-06 | pass |
| Divide by continuum with a threshold (dc p1) | 3.8e-06 | pass |
| Multiply by continuum (mc) | 2.5e-06 | pass |
| Unit continuum (un) | 0 | pass |
| Exponential of the continuum (de) | 2.5e-06 | pass |
| Data minus continuum (dm d=d-c) | 2.5e-06 | pass |
| Data times continuum (dm d=d*c) | 2.5e-06 | pass |
| Multiply data and errors (dx) | 4.4e-16 | pass |
| Add a constant (d+) | 2.2e-16 | pass |
| Copy continuum to data (cy cd) | 2.5e-06 | pass |
| Copy data to continuum (cy dc) | 0 | pass |
| Constant error (ec) | 0 | pass |
| Set error and fluctuations (se) | 0 | pass |
| Error from the data (el) | 5e-10 | pass |
| Errors times a function of wavelength (em) | 4e-12 | pass |
| Raise errors in line cores (me) | 5e-12 | pass |
| Flag large errors (te) | 5e-12 | pass |
| Scale the fluctuations (rx) | 0 | pass |
| Flag bad pixels (bd) | 4.3e-10 | pass |
| Replace flagged data (db) | 0 | pass |
| Interpolate errors across flags (ie) | 4.3e-10 | pass |
| Boxcar smoothing, odd width (sm 5) | 2.2e-16 | pass |
| Boxcar smoothing, even width (sm 4) | 2.2e-16 | pass |
| Running median (mf 21) | 2.2e-16 | pass |
| Running median with a lower quantile (mf 21 0.3) | 2.2e-16 | pass |
| Store and recall (st, rc) | 0 | pass |
| Store and swap (st, sw) | 0 | pass |
| Truncate (le) | 0 | pass |
| Rest wavelengths (zr) | 3.3e-07 | pass |
| Saved wavelength scale (zr p1 n, zr p1 b) | 5e-07 | pass |
| Scale wavelengths (wx) | 5e-07 | pass |
| Wavelength coefficients (wa) | 3.7e-10 | pass |
| Linear wavelengths, truncated (wl) | 0 | pass |
| Linear wavelengths, extended (wl) | 0 | pass |
| Log-linear wavelengths (wl) | 5e-07 | pass |
| Wavelengths from velocities (vw) | 5e-07 | pass |
| Black body in mJy (bb) | 7e-05 (relative) | pass |
| Redshift search, near the true value (zt) | 4.4e-16 | pass |
| Commands from a file (<) | 4.4e-16 | pass |
| Reads an IRAF .imh image, version 1 | 5e-10 | pass |
| Reads an IRAF .imh image, version 2 | 5e-10 | pass |
| Kramers-Heisenberg, 1032-1100 A at rest, log N = 20.5 | 4.2e-06 flux | pass |
| Kramers-Heisenberg, 1032-1100 A at rest, log N = 21.5 | 4e-05 flux | pass |
| Kramers-Heisenberg, 1032-1100 A at rest, log N = 22.5 | 0.0002 flux | pass |
| Kramers-Heisenberg, 1100-1200 A at rest, log N = 20.5 | 5.1e-07 flux | pass |
| Kramers-Heisenberg, 1100-1200 A at rest, log N = 21.5 | 4.8e-06 flux | pass |
| Kramers-Heisenberg, 1100-1200 A at rest, log N = 22.5 | 3.4e-05 flux | pass |
| Kramers-Heisenberg, 1230-1330 A at rest, log N = 20.5 | 5.6e-06 flux | pass |
| Kramers-Heisenberg, 1230-1330 A at rest, log N = 21.5 | 3.3e-05 flux | pass |
| Kramers-Heisenberg, 1230-1330 A at rest, log N = 22.5 | 5.5e-05 flux | pass |
| Mean depth and its error (tm) | 7.4e-12 | pass |
| Printed wavelengths (pw) | 0 A | pass |
| Equivalent width (ew) | 0 A | pass |
| Column density upper limit (uc) | 0 dex | pass |
| Fitted profile of the basic case | 1.1e-05 flux | pass |
| Total chi-squared of many fits (chisum26) | identical | pass |
| Insert lines into a file (ginsert) | identical | pass |
| Edit a FITS header (rhedit) | identical | pass |

Understood differences:

* `thermal`: the original never stops, and is stuck short of the minimum: it reports a lower chi-squared itself at the solution of pyvpfit (next case); its last iteration is shown (parameters differ by 1.71 (limit 0.02); chi-squared differ by 0.0076 (limit 0.0001)).

Parameters of the `basic` case, with 1σ errors:

| Component | Parameter | Original | pyvpfit | Difference (σ) |
|---|---|---|---|---|
| 1 (C IV) | z | 2.000001196 ± 0.000002694 | 2.000001196 ± 0.000002695 | 0.00015 |
| 1 (C IV) | b | 8.1612 ± 0.3039 | 8.1611 ± 0.3040 | 0.00010 |
| 1 (C IV) | log N | 13.30865 ± 0.01828 | 13.30865 ± 0.01828 | 0.00006 |
| 2 (C IV) | z | 2.000198928 ± 0.000012315 | 2.000198928 ± 0.000012317 | 0.00002 |
| 2 (C IV) | b | 12.3051 ± 1.4112 | 12.3051 ± 1.4113 | 0.00001 |
| 2 (C IV) | log N | 12.87240 ± 0.04971 | 12.87240 ± 0.04971 | 0.00006 |
<!-- comparison:end -->

[Differences from VPFIT](https://dutta-alankar.github.io/pyvpfit/differences.html) lists the conventions that
pyvpfit follows, the points where it differs on purpose, and what could not be compared.

## Development

    pip install -e ".[test,docs,dev]"
    ruff check . && ruff format --check . && mypy && pytest -n auto
    python reference/build_reference.py build/reference        # needs gfortran and CFITSIO
    python reference/compare.py build/reference --output build/comparison
    bash manual/build.sh                                       # HTML manual, into docs/

On each push to `main` the manual is rebuilt, committed to `docs/` and published with GitHub Pages.

## Licence

MIT, © Alankar Dutta. VPFIT and RDGEN are by R. F. Carswell and J. K. Webb under the GNU General Public License; the
unmodified copy in `reference/` keeps that licence and is not part of the installed package. If you use the method,
please cite VPFIT (Carswell & Webb 2014, ascl:1408.015).
