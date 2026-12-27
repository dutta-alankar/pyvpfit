"""Compile the original VPFIT 12.4 and RDGEN from ``vpfit12.4.zip``.

Needs gfortran, a C compiler and CFITSIO. Graphics calls are linked to do-nothing
routines because the comparison uses only the numerical output, so PGPLOT is not needed.
The sources are compiled as supplied.
"""

from __future__ import annotations

import argparse
import hashlib
import os
import re
import shutil
import subprocess
import sys
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHA256 = "50da5a270d80ffea1e270820c3cc76cb928fa6d53241aa0137a63fe510314173"
SLOW = {"vp_khspec.f", "voigt_subroutine.f"}  # very large data tables: optimising them takes minutes


#: Small stand-alone programs, with the other files they need
HELPERS: dict[str, list[str]] = {"chisum26": [], "ginsert": [], "rhedit": ["dsepvar", "sepvar"]}


def _objects(makefile: str, name: str) -> list[str]:
    match = re.search(rf"^{name}=(.*)$", makefile, re.M)
    if match is None:
        raise SystemExit(f"{name} not found in the makefile")
    return list(dict.fromkeys(o[:-2] for o in re.findall(r"\S+\.o\b", match.group(1))))


def _run(command: list[str], cwd: Path) -> subprocess.CompletedProcess:
    return subprocess.run(command, cwd=cwd, capture_output=True, text=True)


def build(target: Path, jobs: int | None = None) -> Path:
    """Build into ``target``, unless this has been done; returns the source directory."""
    archive = HERE / "vpfit12.4.zip"
    if hashlib.sha256(archive.read_bytes()).hexdigest() != SHA256:
        raise SystemExit(f"{archive} is not the expected file")
    source = target / "vpfit12.4"
    if all((source / name).exists() for name in ("vpfit", "rdgen", *HELPERS)):
        return source
    shutil.rmtree(source, ignore_errors=True)
    with zipfile.ZipFile(archive) as z:
        z.extractall(target, [n for n in z.namelist() if n.startswith("vpfit12.4/") and "/." not in n])
    makefile = (source / "makefile").read_text(errors="replace").replace("\\\n", " ")
    lists = {"vpfit": ["vpgti", *_objects(makefile, "vpobj")], "rdgen": ["rd_gen", *_objects(makefile, "rdobj")]}
    names = sorted({n for objects in lists.values() for n in objects})
    names = [n for n in names if (source / f"{n}.f").exists()]
    (source / "obj").mkdir()

    def compile_one(name: str) -> str:
        level = "-O0" if f"{name}.f" in SLOW else "-O1"
        flags = [level, "-std=legacy", "-w", "-c", f"{name}.f", "-o", f"obj/{name}.o"]
        result = _run(["gfortran", *flags], source)
        return "" if result.returncode == 0 else f"{name}: {result.stderr[-1500:]}"

    with ThreadPoolExecutor(jobs or os.cpu_count()) as pool:
        errors = [e for e in pool.map(compile_one, sorted(names, key=lambda n: f"{n}.f" not in SLOW)) if e]
    if errors:
        raise SystemExit("compilation failed:\n" + "\n".join(errors))
    libs = [f"-L{p}" for p in ("/opt/homebrew/lib", "/usr/local/lib") if Path(p).is_dir()] + ["-lcfitsio"]
    for program, objects in lists.items():
        files = [f"obj/{n}.o" for n in dict.fromkeys(objects) if (source / f"obj/{n}.o").exists()]
        link = ["gfortran", "-o", program, *files]
        missing = sorted(
            {
                m.strip("_'`\"")
                for m in re.findall(
                    r"undefined reference to [`']?(\w+)|\"_(\w+)\", referenced", _run([*link, *libs], source).stderr
                )
                for m in m
                if m.strip("_").startswith("pg")
            }
        )
        stub = source / f"stub_{program}.c"
        stub.write_text("".join(f"int {n}_(void) {{ return {0 if n == 'pgband' else 1}; }}\n" for n in missing))
        compiled = _run(["cc", "-w", "-c", stub.name, "-o", f"obj/stub_{program}.o"], source)
        result = _run([*link, f"obj/stub_{program}.o", *libs], source)
        if compiled.returncode or result.returncode:
            raise SystemExit(f"linking {program} failed:\n{compiled.stderr}{result.stderr[-3000:]}")
    for program, objects in HELPERS.items():
        files = [f"obj/{n}.o" for n in objects]
        for part in (program, *objects):
            compile_one(part)
        result = _run(["gfortran", "-o", program, f"obj/{program}.o", *files, *libs], source)
        if result.returncode:
            raise SystemExit(f"linking {program} failed:\n{result.stderr[-3000:]}")
    return source


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("target", type=Path, nargs="?", default=Path("build/reference"))
    parser.add_argument("-j", "--jobs", type=int)
    args = parser.parse_args()
    args.target.mkdir(parents=True, exist_ok=True)
    print(build(args.target.resolve(), args.jobs))
    sys.exit(0)
