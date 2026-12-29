"""Refresh the screenshots in the manual (needs Google Chrome; run by hand after changing the interface).

python manual/screenshots.py "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
"""

import os
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path

from werkzeug.serving import make_server

from pyvpfit import Setup, fit_file
from pyvpfit.gui import create_app
from pyvpfit.report import html_report

STATIC = Path(__file__).parent.resolve() / "_static"


def shoot(chrome: str, url: str, name: str, height: int) -> None:
    target = STATIC / name
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as profile:
        command = [chrome, "--headless=new", "--disable-gpu", f"--user-data-dir={profile}"]
        command += ["--hide-scrollbars", f"--window-size=1200,{height}", "--virtual-time-budget=8000"]
        command += [f"--screenshot={target}", url]
        target.unlink(missing_ok=True)
        process = subprocess.Popen(command, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        for _ in range(100):  # Chrome may linger after writing the picture
            time.sleep(0.2)
            if process.poll() is not None or (target.exists() and target.stat().st_size):
                break
        time.sleep(0.5)
        process.terminate()
        process.wait()


if __name__ == "__main__":
    os.chdir(STATIC.parent.parent / "examples")
    os.environ["VPFSETUP"] = "setup.dat"
    server = make_server("127.0.0.1", 0, create_app(start="fort.13", theme="light").server, threaded=True)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    shoot(sys.argv[1], f"http://127.0.0.1:{server.port}/", "gui.png", 740)
    server.shutdown()
    server = make_server("127.0.0.1", 0, create_app(start="fort.13", theme="dark").server, threaded=True)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    shoot(sys.argv[1], f"http://127.0.0.1:{server.port}/", "gui-dark.png", 740)
    server.shutdown()
    with tempfile.TemporaryDirectory() as folder:
        page = html_report([fit_file("fort.13", Setup.load())[0]], Path(folder) / "report.html")
        shoot(sys.argv[1], f"file://{page}", "report.png", 780)
