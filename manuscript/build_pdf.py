"""Build manuscript PDF from a Markdown source file.

The build uses Pandoc and XeLaTeX.  It does not run simulations or change
any data.  It runs from the manuscript directory so that the relative
figure paths in the Markdown source resolve to manuscript/figures/.

By default it builds manuscript/manuscript.pdf from manuscript/manuscript.md.
Use --source, --output, and --header to build another edition, for example
the Vietnamese edition (manuscript/manuscript_vi.pdf).
"""
from __future__ import annotations

import argparse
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


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", default=str(SOURCE), help="Markdown source file")
    parser.add_argument("--output", default=str(OUTPUT), help="PDF output file")
    parser.add_argument("--header", default=str(HEADER), help="LaTeX header file")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    source = Path(args.source).resolve()
    output = Path(args.output).resolve()
    header = Path(args.header).resolve()
    env = ensure_tex_on_path()
    command = [
        find_pandoc(),
        str(source),
        "--from",
        "markdown+tex_math_dollars",
        "--pdf-engine=xelatex",
        "--resource-path",
        str(HERE),
        "--include-in-header",
        str(header),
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
        str(output),
    ]
    result = subprocess.run(command, cwd=HERE, env=env)
    if result.returncode == 0:
        print(f"Wrote {output}")
    return result.returncode


if __name__ == "__main__":
    sys.exit(main())
