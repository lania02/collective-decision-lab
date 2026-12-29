# -*- coding: utf-8 -*-
"""R20 独立重认证入口：验证修复后的 ivutil 与 R8/R11/R12 存量证书关键声明。

用法：
  python close/round20/ivutil_audit/verify_r20.py
检查：
  A. IV.__pow__ / iev 跨零偶次幂精确单元测试（16 项）；
  B. R8 krawczyk_coverage 7 个 included 点（含 4 个区间包含）与 cert_e 7 行松弛；
  C. R11 switch_r11.json 50 个 entry 细盒包含标记与修复后重算一致（0 漂移）；
  D. R12 switch_r12.json 147 个 entry 细盒包含标记与修复后重算一致；
     修正后 true=39（kkt 8 / kkt_fine 19 / kkt_vfine 12），14 条旧假阳性全部为 false，
     entry_bracket 的 *_inc_first 更新为 1.7000 / 1.6975 / 1.6965；
  E. r20_certificate.json 与现场检查结果一致。
"""
import os
import sys
import json

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import r20_core as core  # noqa: E402


def main():
    fails = []
    ut = core.unit_tests()
    if not ut["all_ok"]:
        fails.append(f"unit tests: {ut['failures']}")
    print(f"[{'OK' if ut['all_ok'] else 'FAIL'}] A unit tests {ut['n'] - ut['n_fail']}/{ut['n']}")

    r8 = core.recheck_r8()
    ok8 = r8["krawczyk_ok"] and r8["cert_e_ok"]
    if not ok8:
        fails.append("R8 recertification mismatch")
    print(f"[{'OK' if ok8 else 'FAIL'}] B R8: krawczyk_points={r8['krawczyk_points']} "
          f"cert_e_rows={r8['cert_e_rows']}")

    r11 = core.recheck_r11_switch()
    if not r11["all_match"]:
        fails.append(f"R11 switch mismatch: {r11['n_flips']}")
    print(f"[{'OK' if r11['all_match'] else 'FAIL'}] C R11 switch: rows={r11['rows']} "
          f"stored_true={r11['stored_true']} computed_true={r11['computed_true']} flips={r11['n_flips']}")

    r12 = core.recheck_r12_switch()
    if not r12["all_match"]:
        fails.append(f"R12 switch mismatch: {r12['flips'][:5]}")
    sw_path = os.path.join(core.R12, "switch_r12.json")
    sw = json.load(open(sw_path, encoding="utf-8"))
    per_tag = {}
    for tag in ("kkt", "kkt_fine", "kkt_vfine"):
        per_tag[tag] = sum(1 for v in sw["entry"].values() if v[tag]["inclusion"])
    want_counts = {"kkt": 8, "kkt_fine": 19, "kkt_vfine": 12}
    want_bracket = {"kkt_inc_first": "1.7000", "kkt_fine_inc_first": "1.6975",
                    "kkt_vfine_inc_first": "1.6965"}
    meta = sw.get("r20_ivutil_recert", {})
    flips = meta.get("flipped_old_true_to_false", [])
    ok12 = (r12["all_match"] and per_tag == want_counts
            and sw["entry_bracket"]["kkt_inc_first"] == want_bracket["kkt_inc_first"]
            and sw["entry_bracket"]["kkt_fine_inc_first"] == want_bracket["kkt_fine_inc_first"]
            and sw["entry_bracket"]["kkt_vfine_inc_first"] == want_bracket["kkt_vfine_inc_first"]
            and len(flips) == 14 and meta.get("old_true") == 53 and meta.get("new_true") == 39
            and all(not sw["entry"][k][tag]["inclusion"] for k, tag in flips))
    if not ok12:
        fails.append(f"R12 switch final state mismatch: per_tag={per_tag} bracket={sw['entry_bracket']}")
    print(f"[{'OK' if ok12 else 'FAIL'}] D R12 switch: rows={r12['rows']} true={per_tag} "
          f"flips_recorded={len(flips)} bracket={sw['entry_bracket']['kkt_inc_first']}/"
          f"{sw['entry_bracket']['kkt_fine_inc_first']}/{sw['entry_bracket']['kkt_vfine_inc_first']}")

    cert_path = os.path.join(HERE, "r20_certificate.json")
    okc = os.path.isfile(cert_path)
    if okc:
        cert = json.load(open(cert_path, encoding="utf-8"))
        okc = (cert.get("unit_tests", {}).get("all_ok") is True
               and cert.get("r8", {}).get("krawczyk_ok") is True
               and cert.get("r8", {}).get("cert_e_ok") is True
               and cert.get("r11_switch", {}).get("all_match") is True
               and cert.get("r12_switch", {}).get("all_match") is True
               and len(cert.get("r12_flipped_old_true_to_false", [])) == 14)
    if not okc:
        fails.append("r20_certificate.json missing or inconsistent")
    print(f"[{'OK' if okc else 'FAIL'}] E r20_certificate.json consistent")

    if fails:
        for f in fails:
            print("FAIL:", f)
        print("R20 ivutil audit: FAIL")
        return 1
    print("R20 ivutil audit: PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())