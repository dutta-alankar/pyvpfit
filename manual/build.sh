#!/usr/bin/env bash
# Build the HTML manual into docs/. Uses build/comparison if reference/compare.py has been run.
set -euo pipefail
cd "$(dirname "$0")/.."
export SOURCE_DATE_EPOCH="${SOURCE_DATE_EPOCH:-$(git log -1 --format=%ct 2>/dev/null || date +%s)}"
mkdir -p manual/generated manual/_extra
if [ -s build/comparison/comparison.rst ]; then
    cp build/comparison/comparison.rst manual/generated/
    python reference/figures.py build/comparison manual/_static
fi
cd examples
VPFSETUP=setup.dat python - <<'PY'
from pathlib import Path

from pyvpfit import Setup, fit_file
from pyvpfit.report import html_report

done = fit_file("fort.13", Setup.load())[0]
Path("../manual/generated/fort.26").write_text(done.summary())
report = html_report([done], "../manual/_extra/example-report.html", "pyvpfit: example", offline=False, theme="light")
page = report.read_text(encoding="utf-8")
report.write_text(page.replace("</body>", '<script src="_static/plots.js"></script></body>'), encoding="utf-8")
PY
cd ..
python manual/sessions.py
touch manual/_extra/.nojekyll
python -m sphinx -q -W --keep-going -E -d build/doctrees -b html manual docs
