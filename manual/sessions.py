"""Run the sessions shown in the manual, so that the text always comes from the current program.

python manual/sessions.py    (writes manual/generated/*.txt and manual/notebook.ipynb)
"""

import builtins
import contextlib
import io
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import nbformat
from nbclient import NotebookClient

MANUAL = Path(__file__).parent.resolve()
EXAMPLES = MANUAL.parent / "examples"
GENERATED = MANUAL / "generated"

FIT = ["i", "", "civ.txt", "n", "4642 4648", "CIV 1548", "4644.6", "CIV 1548", "4645.0", "", "sf"]
FIT += ["n", "4650 4655", "", "n", "as", "1", "n", "n"]
RDGEN = ["rd civ.txt", "ew 4644 4646", "sm 3", "wr smoothed.fits", "ex"]


def session(main, replies: list[str]) -> str:
    """The text of a prompted session, with the replies where a user types them."""
    left = iter(replies)

    def reply(prompt: str = "") -> str:
        text = next(left)
        print(f"{prompt}{text}")
        return text

    original, builtins.input = builtins.input, reply
    out = io.StringIO()
    try:
        with contextlib.redirect_stdout(out):
            status = main([])
    finally:
        builtins.input = original
    if status or list(left):
        raise SystemExit(f"the session did not go as planned:\n{out.getvalue()}")
    return "\n".join(line.rstrip() for line in out.getvalue().splitlines()) + "\n"


def notebook() -> None:
    """Execute the example notebook for the manual."""
    os.environ["PLOTLY_RENDERER"] = "notebook_connected"
    book = nbformat.read(EXAMPLES / "getting_started.ipynb", 4)
    NotebookClient(book, timeout=120, record_timing=False, resources={"metadata": {"path": "."}}).execute()
    text = nbformat.writes(book)
    # Plotly draws random names; fixed ones keep the published page unchanged between builds
    names: dict[str, str] = {}
    pattern = r"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}"
    text = re.sub(pattern, lambda m: names.setdefault(m[0], f"plot-{len(names) + 1}"), text)
    (MANUAL / "notebook.ipynb").write_text(text, encoding="utf-8")


if __name__ == "__main__":
    from pyvpfit import cli, rdgen

    os.environ.update(VPFSETUP="setup.dat", MPLBACKEND="agg", PYVPFIT_THEME="light")
    os.environ["PATH"] = f"{Path(sys.executable).parent}{os.pathsep}{os.environ['PATH']}"
    GENERATED.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as folder:
        shutil.copytree(EXAMPLES, folder, dirs_exist_ok=True)
        os.chdir(folder)
        text = session(cli.main, FIT)
        start, end = text.index(" iteration   :   1 "), text.index(" Rescaled parameter errors")
        (GENERATED / "session_fit.txt").write_text(f"{text[:start]} ...\n\n{text[end:]}")
        (GENERATED / "session_rdgen.txt").write_text(session(rdgen.main, RDGEN))
        script = subprocess.run([sys.executable, "script_example.py"], stdout=subprocess.PIPE, check=True)
        (GENERATED / "script.txt").write_bytes(script.stdout)
        os.environ.pop("MPLBACKEND")
        notebook()
        os.chdir(MANUAL)
