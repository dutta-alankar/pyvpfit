"""Sphinx configuration of the pyvpfit manual."""

import json
import sys
from dataclasses import asdict
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "src"))

import pyvpfit  # noqa: E402
from pyvpfit.cursor import HELP as CURSOR_HELP  # noqa: E402
from pyvpfit.plotting import HELP as PLOT_HELP  # noqa: E402
from pyvpfit.rdgen import COMMANDS  # noqa: E402
from pyvpfit.theme import THEMES  # noqa: E402

project = "pyvpfit"
author = "Alankar Dutta"
copyright = "2026, Alankar Dutta"
release = version = pyvpfit.__version__
extensions = ["sphinx.ext.autodoc", "sphinx.ext.napoleon", "sphinx.ext.viewcode", "myst_nb"]
nb_execution_mode = "off"  # manual/sessions.py has already run the notebook
html_theme = "furo"
html_title = "pyvpfit"
html_static_path = ["_static", "generated/static"]
html_js_files = [("plots.js", {"defer": "defer"})]
html_extra_path = ["_extra"]
html_theme_options = {
    "source_repository": "https://github.com/dutta-alankar/pyvpfit/",
    "source_branch": "main",
    "source_directory": "manual/",
}
exclude_patterns = ["_build", "generated"]
autodoc_member_order = "bysource"
autodoc_typehints = "description"

# Tables taken from the program itself, so that they cannot go out of date
generated = HERE / "generated"
generated.mkdir(exist_ok=True)
rows = "".join(f"   * - ``{key}``\n     - {text}\n" for key, text in COMMANDS.items())
(generated / "rdgen.rst").write_text(f".. list-table::\n   :header-rows: 1\n\n   * - Command\n     - Action\n{rows}")
for name, text in (("plot", PLOT_HELP), ("cursor", CURSOR_HELP)):
    body = "\n".join("   " + line for line in text.splitlines())
    (generated / f"{name}.rst").write_text(f".. code-block:: text\n\n{body}\n")
if not (generated / "comparison.rst").exists():
    (generated / "comparison.rst").write_text("The comparison has not been run for this build.\n")

# The plots of the manual change colour with the page
colours = {name: {k: v for k, v in asdict(p).items() if k != "indices"} for name, p in THEMES.items()}
(generated / "static").mkdir(exist_ok=True)
script = (HERE / "plots.js").read_text(encoding="utf-8").replace("THEMES", json.dumps(colours))
(generated / "static" / "plots.js").write_text(script, encoding="utf-8")
