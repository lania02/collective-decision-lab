"""Pack the 06 A-package review bundle and write SHA256SUMS."""

from __future__ import annotations

import argparse
from hashlib import sha256
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

HERE = Path(__file__).resolve().parent

ROOT_FILES = (
    "PLAN.md", "REPORT.md", "REPRODUCE.md", "REVIEW.md", "LITERATURE.md",
    "BENCHMARK_08.md", "PAPER.md", "PAPER.pdf", "PAPER-en.pdf", "PAPER.tex", "PAPER.html",
    "Overview-zh.pdf", "Overview-zh.html", "CONCLUSION.md", "MODEL.md",
    "forward.csv", "CLOSED_FORM_STATIC.md", "RESOURCE_POLICY.md", "hp_values.txt",
    "reproduce.py", "typeset.py", "build_tex.py", "exact_static.py",
)

TREES = ("static", "seq", "close")


def collect_payload() -> dict[str, bytes]:
    payload: dict[str, bytes] = {}
    for name in ROOT_FILES:
        path = HERE / name
        if not path.is_file():
            raise FileNotFoundError(f"missing bundle file: {name}")
        payload[name] = path.read_bytes()
    for tree in TREES:
        base = HERE / tree
        if not base.is_dir():
            raise FileNotFoundError(f"missing bundle directory: {tree}")
        for path in sorted(base.rglob("*")):
            if not path.is_file() or "__pycache__" in path.parts or path.suffix in (".pyc", ".pyo"):
                continue
            payload[path.relative_to(HERE).as_posix()] = path.read_bytes()
    return payload


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="A new .zip file outside this directory")
    args = parser.parse_args()
    output = args.destination.resolve()
    if output.suffix.lower() != ".zip" or output.is_relative_to(HERE):
        parser.error("Choose a .zip filename outside the experiment directory.")
    payload = collect_payload()
    manifest = "".join(
        f"{sha256(data).hexdigest()}  {name}\n" for name, data in sorted(payload.items())
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    with ZipFile(output, "x", compression=ZIP_DEFLATED) as archive:
        for name, data in payload.items():
            archive.writestr(name, data)
        archive.writestr("SHA256SUMS", manifest)
    print(f"Packed {len(payload)} files and SHA256SUMS in {output} ({output.stat().st_size} bytes).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())