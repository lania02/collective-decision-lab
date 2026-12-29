# -*- coding: utf-8 -*-
"""R18 一键检查：R12 路线(c) 可行域审计 + ε0=1/28 分段固定先验证书。"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
CHECKS = (
    ("R18 R12 route-c audit", os.path.join("audit_r12_route_c", "audit_r12_route_c.py"),
     "R18 route-c audit:"),
    ("R18 piecewise cover eps0=1/28", os.path.join("piecewise_cover", "verify_cover.py"),
     "R18 piecewise cover:"),
)


def main():
    total = 0.0
    for label, rel, marker in CHECKS:
        script = os.path.join(HERE, rel)
        t0 = time.monotonic()
        proc = subprocess.run(
            [sys.executable, script],
            cwd=HERE,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
        elapsed = time.monotonic() - t0
        total += elapsed
        if proc.returncode != 0 or marker not in proc.stdout or "PASS" not in proc.stdout:
            print(proc.stdout[-4000:])
            print(proc.stderr[-2000:], file=sys.stderr)
            print(f"[FAIL] {label}: exit={proc.returncode}, marker={marker!r}, {elapsed:.1f}s")
            return 1
        print(f"[PASS] {label} ({elapsed:.2f}s)")
        tail = proc.stdout.strip().splitlines()[-2:]
        for line in tail:
            print("       " + line)
    print(f"R18 check: {len(CHECKS)}/{len(CHECKS)} PASS in {total:.2f}s.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())