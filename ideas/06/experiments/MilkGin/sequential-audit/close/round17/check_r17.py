# -*- coding: utf-8 -*-
"""R17 一键检查：整段单先验证书 + R12 覆盖口径审计。"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
CHECKS = (
    ("R17 full-prior cover h∈[2/3,1]", os.path.join("full_cover", "full_cover.py"), "strategies=960 L0=49/162"),
    ("R17 R12 cover audit", os.path.join("audit_r12", "audit_r12.py"), "centers=48"),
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
        if proc.returncode != 0 or marker not in proc.stdout:
            print(proc.stdout[-4000:])
            print(proc.stderr[-2000:], file=sys.stderr)
            print(f"[FAIL] {label}: exit={proc.returncode}, marker={marker!r}, {elapsed:.1f}s")
            return 1
        print(f"[PASS] {label} ({elapsed:.1f}s)")
        tail = "\n".join(proc.stdout.strip().splitlines()[-2:])
        print("       " + tail.replace("\n", "\n       "))
    print(f"R17 check: {len(CHECKS)}/{len(CHECKS)} PASS in {total:.1f}s.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())