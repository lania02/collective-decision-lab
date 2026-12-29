"""Compile PAPER.tex with pdfLaTeX into PAPER-en.pdf (two passes, isolated build dir)."""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def find_pdflatex() -> str:
    exe = shutil.which("pdflatex")
    if exe:
        return exe
    candidates = [
        Path(os.environ.get("LOCALAPPDATA", "")) / "Programs/MiKTeX/miktex/bin/x64/pdflatex.exe",
        Path(r"C:\Program Files\MiKTeX\miktex\bin\x64\pdflatex.exe"),
        Path(r"C:\Program Files\MiKTeX\miktex\bin\pdflatex.exe"),
    ]
    for cand in candidates:
        if cand.is_file():
            return str(cand)
    raise FileNotFoundError("pdflatex not found; install MiKTeX or TeX Live and retry")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--src", type=Path, default=HERE / "PAPER.tex")
    parser.add_argument("--out", type=Path, default=HERE / "PAPER-en.pdf")
    args = parser.parse_args()
    src = args.src.resolve()
    out = args.out.resolve()
    if not src.is_file():
        raise FileNotFoundError(src)
    pdflatex = find_pdflatex()
    with tempfile.TemporaryDirectory(prefix="texbuild-", dir=str(HERE)) as td:
        tmp = Path(td)
        shutil.copy2(src, tmp / src.name)
        cmd = [pdflatex, "-interaction=nonstopmode", "-halt-on-error", "-enable-installer", src.name]
        for i in range(2):
            proc = subprocess.run(cmd, cwd=tmp, capture_output=True, text=True, errors="replace", timeout=180)
            if proc.returncode != 0:
                tail = "\n".join((proc.stdout or proc.stderr).splitlines()[-30:])
                print(tail, file=sys.stderr)
                return proc.returncode
        pdf = tmp / (src.stem + ".pdf")
        if not pdf.is_file():
            print("pdfLaTeX produced no PDF", file=sys.stderr)
            return 1
        shutil.copy2(pdf, out)
        log = (tmp / (src.stem + ".log")).read_text(errors="replace")
        warnings = [line for line in log.splitlines()
                    if any(key in line for key in ("Warning:", "Overfull", "Underfull"))]
        print(f"Wrote {out.name} ({out.stat().st_size} bytes); warnings={len(warnings)}")
        for line in warnings[:20]:
            print("  " + line)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())