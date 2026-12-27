import shutil
from pathlib import Path

import matplotlib
import pytest

matplotlib.use("agg")
CASES = Path(__file__).parent.parent / "reference" / "cases"
SETUP = """bvalmax 100
bvalmin 0.15
bltdrop 0.099
clogltdrop 14.3
nsubmin 9
nsubmax 9
chisqthres 1e-6 15 1e-5 2
nchext 50
vform long
"""
START = """   *
civ.txt  1  4642.0 4648.0
civ.txt  1  4650.0 4655.0
   *
 C IV  13.2  2.00001  9.0
 C IV  12.8  2.00022  10.0
"""


@pytest.fixture
def work(tmp_path, monkeypatch):
    """A working directory holding the C IV spectrum, a setup file and a start file."""
    monkeypatch.chdir(tmp_path)
    for name in ("ATOMDIR", "VPFPLOTS", "RDSTART"):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setenv("VPFSETUP", "setup.dat")
    shutil.copy(CASES / "civ.txt", tmp_path)
    (tmp_path / "setup.dat").write_text(SETUP)
    (tmp_path / "fort.13").write_text(START)
    return tmp_path


@pytest.fixture
def replies(monkeypatch):
    """Feed text to the prompts of the interactive programs."""
    import io

    return lambda text: monkeypatch.setattr("sys.stdin", io.StringIO(text))


@pytest.fixture
def reference_cases():
    return CASES
