# -*- coding: utf-8 -*-
"""R20 一键检查：python close/round20/check_r20.py（转调 ivutil_audit/verify_r20.py）。"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    script = os.path.join(HERE, "ivutil_audit", "verify_r20.py")
    raise SystemExit(subprocess.call([sys.executable, script]))


if __name__ == "__main__":
    main()