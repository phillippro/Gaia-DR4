"""Compile the optional multi-instrument orbit fitter in the supplied directory."""
from pathlib import Path
import shutil
import subprocess
import sys


def compile_system(directory):
    cc = shutil.which("cc")
    if not cc or sys.platform not in ("linux", "darwin"):
        raise RuntimeError("Refitting requires a C99 compiler on Linux or macOS")
    lib = Path(directory) / "systems.so"
    src = Path(__file__).resolve().with_name("systems.c")
    subprocess.run(
        [
            cc,
            "-std=c99",
            "-O3",
            "-fPIC",
            "-Wall",
            "-Wextra",
            "-dynamiclib" if sys.platform == "darwin" else "-shared",
            str(src),
            "-o",
            str(lib),
            "-lm",
        ],
        check=True,
    )
    return lib
