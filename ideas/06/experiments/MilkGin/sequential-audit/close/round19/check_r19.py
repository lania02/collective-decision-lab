# -*- coding: utf-8 -*-
"""R19 一键检查：κ_entry / κ_switch 严格夹逼 + 混合段活动集符号分解。"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "dual_switch", "verify_r19.py")


def main():
    t0 = time.monotonic()
    proc = subprocess.run(
        [sys.executable, SCRIPT],
        cwd=HERE,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    elapsed = time.monotonic() - t0
    ok = proc.returncode == 0 and '"ok": true' in proc.stdout and '"n_fail": 0' in proc.stdout
    if not ok:
        print(proc.stdout[-4000:])
        print(proc.stderr[-2000:], file=sys.stderr)
        print(f"[FAIL] R19 dual switch certificate ({elapsed:.1f}s)")
        return 1
    print(f"[PASS] R19 dual switch certificate ({elapsed:.2f}s)")
    for line in proc.stdout.strip().splitlines():
        print("       " + line)
    print(f"R19 dual switch: PASS in {elapsed:.2f}s.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())