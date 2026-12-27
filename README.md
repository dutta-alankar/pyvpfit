# pyvpfit

[![CI](https://github.com/dutta-alankar/pyvpfit/actions/workflows/ci.yml/badge.svg)](https://github.com/dutta-alankar/pyvpfit/actions/workflows/ci.yml)
[![Manual](https://github.com/dutta-alankar/pyvpfit/actions/workflows/docs.yml/badge.svg)](https://dutta-alankar.github.io/pyvpfit/)

Voigt profile fitting of absorption lines in spectra, in Python: a replacement for VPFIT 12.4 and RDGEN that reads the
same start files, setup files, atomic data and spectra, and writes the same summaries. No Fortran compiler, PGPLOT or
CFITSIO is needed.

**[Read the manual](https://dutta-alankar.github.io/pyvpfit/)**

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

![Browser interface with a spectrum, two regions and two lines](manual/_static/gui.png)

The interactive report:

![Report with parameters and plots of the fit](manual/_static/report.png)

## Agreement with VPFIT 12.4

![The same line fitted by both programs](manual/_static/overlay.png)

![Largest parameter difference of every test fit, in units of its error](manual/_static/differences.png)

GitHub Actions compiles the original programs on every push, runs both on the same input, and updates this section.
*Explained* means that a difference exceeds the tolerance for the reason given; it is not counted as agreement.

<!-- comparison:start -->
**24 of 29 comparisons agree within tolerance; 5 differ for an understood reason; 0 fail** (Darwin arm64, Python 3.12.13).

| Fit | What it tests | χ²/ν original | χ²/ν pyvpfit | Largest parameter difference (σ) | Model difference at same parameters | Status |
|---|---|---|---|---|---|---|
| `basic` | Two blended C IV components, two regions | 1.0286738 | 1.0286775 | 0.00015 | 3.6e-06 | pass |
| `add` | Automatic line addition from one component | 1.0286738 | 1.0286775 | 0.00082 | 3.6e-06 | pass |
| `guess` | No first guesses: found and fitted automatically | 1.0449260 | 1.0449289 | 0.00091 | 2.8e-06 | pass |
| `continuum` | Continuum level and slope, and zero level | 1.0321423 | 1.0321447 | 0.00036 | 2.3e-06 | pass |
| `shift` | Velocity shift between regions | 1.0264115 | 1.0264152 | 0.00107 | 3.6e-06 | pass |
| `fixed` | Fixed redshift and fixed Doppler parameter | 1.0777141 | 1.0777119 | 0.00032 | 2.1e-06 | pass |
| `summed` | Summed column density | 1.0286738 | 1.0286775 | 0.00037 | 3.6e-06 | pass |
| `tied_b` | Tied Doppler parameters | 1.0662666 | 1.0662699 | 0.00290 | 3.0e-06 | pass |
| `alpha` | Fourth parameter: change in the fine-structure constant | 1.0264113 | 1.0264151 | 0.00123 | 3.7e-06 | pass |
| `errors` | Error estimates and statistics without fitting | 2.2176407 | 2.2176632 | 0.00000 | 1.0e-05 | pass |
| `include` | Earlier results held fixed | 0.9768184 | 0.9768182 | 0.02493 | 5.2e-06 | explained |
| `linear` | Linear column densities | 1.0286780 | 1.0286775 | 0.06560 | 1.4e-04 | explained |
| `lyman` | Saturated H I: Ly-alpha and Ly-beta together | 1.0402933 | 1.0402924 | 0.00044 | 8.8e-07 | pass |
| `damped` | Damped Ly-alpha line | 1.0176633 | 1.0176638 | 0.19253 | 2.5e-05 | explained |
| `thermal` | C IV and Si IV tied, with b thermally scaled | 1.1101548 | 1.1017138 | n/a | 3.9e-05 | explained |
| `assumed` | C IV and Si IV tied, turbulence assumed | 0.9081633 | 0.9081724 | 0.00071 | 1.0e-05 | explained |
| `turbulent` | C IV and Si IV tied: turbulence and temperature solved for | 0.9105718 | 0.9105810 | 0.00071 | 1.0e-05 | pass |

| Other output | Largest difference | Status |
|---|---|---|
| Generated Voigt profile (gp) | 2.5e-06 flux | pass |
| Divide by continuum (dc) | 3.8e-06 flux | pass |
| Multiply data and errors (dx) | 4.4e-16 flux | pass |
| Constant error (ec) | 0 flux | pass |
| Raise errors in line cores (me) | 5e-12 flux | pass |
| Boxcar smoothing (sm) | 2.2e-16 flux | pass |
| Rest wavelengths (zr) | 3.3e-07 flux | pass |
| Scale wavelengths (wx) | 5e-07 flux | pass |
| Truncate (le) | 0 flux | pass |
| Equivalent width (ew) | 0 A | pass |
| Column density upper limit (uc) | 0 dex | pass |
| Fitted profile of the basic case | 1.1e-05 flux | pass |

Understood differences:

* `include`: the original's errors are up to 4% smaller, and a direct chi-squared scan gives values 2 to 5% larger than those of pyvpfit (parameters differ by 0.0249 (limit 0.02); error estimates differ by 0.0377 (limit 0.01)).
* `linear`: the original stops at a slightly higher chi-squared when columns are linear; use logs (parameters differ by 0.0656 (limit 0.02); error estimates differ by 0.102 (limit 0.01); quality statistics differ by 0.0535 (limit 0.005)).
* `damped`: far damping wings of the original are 0.065% below the exact Voigt function, which moves log N by 0.0003; b is unconstrained by such a line (parameters differ by 0.193 (limit 0.02)).
* `thermal`: the original does not terminate: it stalls at a higher chi-squared; its last iteration is shown (chi-squared differ by 0.0076 (limit 0.0001)).
* `assumed`: the original's error on b is 20% smaller; a direct chi-squared scan gives the pyvpfit value (error estimates differ by 0.241 (limit 0.01)).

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

Not everything has been compared: see
[Differences from VPFIT](https://dutta-alankar.github.io/pyvpfit/differences.html) for what is left out, and for the
Kramers–Heisenberg option, whose results are known to differ.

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
