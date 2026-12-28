"""Use in a Jupyter notebook, and the example files shown in the manual."""

import os
import shutil
import socket
import subprocess
import sys
from pathlib import Path

import pytest

from pyvpfit import Setup, fit_file

EXAMPLES = Path(__file__).parent.parent / "examples"


@pytest.fixture
def examples(tmp_path, monkeypatch):
    folder = tmp_path / "examples"
    shutil.copytree(EXAMPLES, folder)
    monkeypatch.chdir(folder)
    monkeypatch.setenv("VPFSETUP", "setup.dat")
    monkeypatch.setenv("PATH", f"{Path(sys.executable).parent}{os.pathsep}{os.environ['PATH']}")
    return folder


def execute(book):
    nbclient = pytest.importorskip("nbclient")
    nbclient.NotebookClient(book, timeout=120, resources={"metadata": {"path": "."}}).execute()
    return [out for cell in book.cells if cell.cell_type == "code" for out in cell.outputs]


def test_fit_displays_itself(work):
    done = fit_file("fort.13", Setup.load())[0]
    page = done._repr_html_()
    assert "<table>" in page and "2.00000120" in page and "278 degrees of freedom" in page
    assert {t.name for t in done.plot(1).data} >= {"data", "fit", "residual"}


def test_example_notebook(examples):
    nbformat = pytest.importorskip("nbformat")
    outputs = execute(nbformat.read("getting_started.ipynb", 4))
    assert not [o for o in outputs if o.output_type == "error"]
    kinds = [kind for o in outputs for kind in o.get("data", {})]
    assert kinds.count("application/vnd.plotly.v1+json") == 2
    text = "".join(o.get("text", "") for o in outputs)
    assert "Rescaled parameter errors" in text and "log N = 13.309" in text


def test_prompts_and_browser_interface_in_a_cell(examples):
    """Input boxes work, plots appear in the notebook, and cursor mode does not wait for a window."""
    nbf = pytest.importorskip("nbformat.v4")
    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        port = probe.getsockname()[1]
    replies = ["i", "", "civ.txt", "y", "4642 4648", "CIV 1548 13.2 9 2.00001", "CIV 1548 12.8 10 2.00022", "", "n"]
    replies += ["y", "", "n", "n"]
    prompts = (
        f"%matplotlib inline\nimport builtins\nreplies = iter({replies!r})\nbuiltins.input = lambda p='': next(replies)"
    )
    cells = [
        prompts + "\nfrom pyvpfit.cli import main\nassert main([]) == 0",
        f"from pyvpfit.gui import notebook\nnotebook(start='fort.13', port={port})",
        f"import urllib.request\nprint(urllib.request.urlopen('http://127.0.0.1:{port}/').status)",
    ]
    outputs = execute(nbf.new_notebook(cells=[nbf.new_code_cell(c) for c in cells]))
    text = "".join(o.get("text", "") for o in outputs)
    assert "needs a plot window" in text and "Rescaled parameter errors" in text
    assert sum("image/png" in o.get("data", {}) for o in outputs) == 1
    assert any("iframe" in o.get("data", {}).get("text/html", "") for o in outputs)
    assert text.strip().endswith("200")


@pytest.mark.parametrize("name", ["fit_example.py", "script_example.py"])
def test_example_scripts(examples, name):
    done = subprocess.run([sys.executable, name], capture_output=True, text=True, timeout=120, encoding="utf-8")
    assert done.returncode == 0, done.stderr
    assert "reduced chi-squared 1.0287, probability 0.358" in done.stdout
    assert (examples / "report.html").stat().st_size > 0
