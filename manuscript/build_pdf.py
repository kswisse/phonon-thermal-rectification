"""Build manuscript/manuscript.pdf from manuscript/manuscript.md.

The build uses Pandoc and XeLaTeX.  It does not run simulations or change
any data.  It runs from the manuscript directory so that the relative
figure paths in the Markdown source resolve to manuscript/figures/.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "manuscript.md"
OUTPUT = HERE / "manuscript.pdf"
HEADER = HERE / "pdf_header.tex"
FILTER = HERE / "pdf_layout.lua"


def find_pandoc() -> str:
    candidates = [
        os.environ.get("PANDOC"),
        shutil.which("pandoc"),
        r"C:\Program Files\Quarto\bin\tools\pandoc.exe",
    ]
    for candidate in candidates:
        if candidate and Path(candidate).is_file():
            return candidate
    raise SystemExit("pandoc was not found; set the PANDOC environment variable")


def ensure_tex_on_path() -> dict[str, str]:
    env = os.environ.copy()
    if shutil.which("xelatex", path=env.get("PATH")):
        return env
    tinytex_bin = Path.home() / "AppData/Roaming/TinyTeX/bin/windows"
    if (tinytex_bin / "xelatex.exe").is_file():
        env["PATH"] = str(tinytex_bin) + os.pathsep + env.get("PATH", "")
        return env
    raise SystemExit("xelatex was not found; install TinyTeX (quarto install tinytex)")


def main() -> int:
    env = ensure_tex_on_path()
    command = [
        find_pandoc(),
        str(SOURCE),
        "--from",
        "markdown+tex_math_dollars",
        "--pdf-engine=xelatex",
        "--resource-path",
        str(HERE),
        "--include-in-header",
        str(HEADER),
        "--lua-filter",
        str(FILTER),
        "-V",
        "geometry:a4paper,margin=2.2cm",
        "-V",
        "fontsize=10pt",
        "-V",
        "linkcolor=blue",
        "-V",
        "urlcolor=blue",
        "-o",
        str(OUTPUT),
    ]
    result = subprocess.run(command, cwd=HERE, env=env)
    if result.returncode == 0:
        print(f"Wrote {OUTPUT}")
    return result.returncode


if __name__ == "__main__":
    sys.exit(main())
