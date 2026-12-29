"""Run the fixed R5-R20 verification chain from the experiment root."""

from __future__ import annotations

import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent

CHECKS = (
    ("static certificate", "static/certify_static.py", "ALL PASS: static certificate verified."),
    ("sequential certificate", "seq/certify_seq.py", "ALL PASS in"),
    ("minimal polynomial", "close/minpoly/verify_all.py", "m_V | T: True"),
    ("R12 dual coverage", "close/round12/static_dual_analytic/check_r12.py", "合计 6 行"),
    ("R12 kappa* tight", "close/round12/kstar_struct/check_r12_tight.py", "检查 40 条；ALL PASS"),
    ("R13/R14 field membership and minpolys", "close/round13/vseq_algebra/check_r13.py", "R13/R14 check: 9/9 PASS"),
    ("R16 orbit-prior dual bound", "close/round16/orbit_cover/orbit_cover.py", "strategies=960 L0=5543/18000"),
    ("R17 full-prior cover and R12 audit", "close/round17/check_r17.py", "R17 check: 2/2 PASS"),
    ("R18 piecewise cover and R12 route-c audit", "close/round18/check_r18.py", "R18 check: 2/2 PASS"),
    ("R19 dual switch bracket and mixed active decomposition", "close/round19/check_r19.py", "R19 dual switch: PASS"),
    ("R20 legacy ivutil even-power fix and historical recertification", "close/round20/check_r20.py", "R20 ivutil audit: PASS"),
)


def main() -> int:
    env = os.environ.copy()
    env.setdefault("PYTHONIOENCODING", "utf-8")
    env.setdefault("OMP_NUM_THREADS", "4")
    total = 0.0
    for label, relpath, marker in CHECKS:
        script = HERE / relpath
        if not script.is_file():
            print(f"[FAIL] {label}: missing {relpath}")
            return 1
        print(f"=== {label}: {relpath}", flush=True)
        t0 = time.monotonic()
        proc = subprocess.run(
            [sys.executable, str(script)],
            cwd=HERE,
            env=env,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
        elapsed = time.monotonic() - t0
        total += elapsed
        tail = "\n".join(proc.stdout.strip().splitlines()[-3:])
        if proc.returncode != 0 or marker not in proc.stdout:
            print(proc.stdout[-4000:])
            print(proc.stderr[-2000:], file=sys.stderr)
            print(f"[FAIL] {label}: exit={proc.returncode}, marker={marker!r}, {elapsed:.1f}s")
            return 1
        print(f"[PASS] {label} ({elapsed:.1f}s)")
        if tail:
            print("       " + tail.replace("\n", "\n       "))
    print(f"All {len(CHECKS)} checks passed in {total:.1f}s.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())