# -*- coding: utf-8 -*-
"""R13/R14 复核入口：重跑短证书并检查落盘结果。"""
import os, sys, json, subprocess, time

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable
steps = [
    ('verify_R.py', 'verify_R.json', lambda j: j.get('is_zero') is True),
    ('cert_kkt_root.py', 'kkt_root_cert.json', lambda j: j.get('inside') is True),
    ('cert_R_identify.py', 'R_identity_cert.json', lambda j: j.get('V_star_equals_R') is True),
    ('cert_q5_irreducible.py', 'q5_irreducible_cert.json', lambda j: j.get('Q_beta_irreducible') is True and j.get('Q_beta_deg') == 5),
    ('verify_S.py', 'verify_S.json', lambda j: j.get('is_zero') is True),
    ('cert_S_identify.py', 'S_identity_cert.json', lambda j: j.get('S_equals_s_star') is True),
    ('verify_kkt_field.py', 'verify_kkt_field.json', lambda j: j.get('all_EQ_zero') is True and j.get('all_degree_42_nonconstant') is True),
    ('cert_kkt_field_identify.py', 'kkt_field_identify_cert.json', lambda j: j.get('all_coords_in_K') is True),
    ('verify_minpolys.py', 'minpoly_verify.json', lambda j: j.get('all_pass') is True),
]
t0 = time.time()
npass = 0
for script, outjson, check in steps:
    t1 = time.time()
    p = subprocess.run([PY, os.path.join(HERE, script)], cwd=HERE,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding='utf-8')
    ok = (p.returncode == 0)
    tail = p.stdout.strip().splitlines()[-3:] if p.stdout.strip() else []
    if ok:
        j = json.load(open(os.path.join(HERE, outjson), encoding='utf-8'))
        ok = bool(check(j))
    npass += int(ok)
    print(f"{'PASS' if ok else 'FAIL'} {script} ({time.time()-t1:.2f}s)")
    for line in tail:
        print('   ', line)
    if not ok:
        print(p.stdout)
        sys.exit(1)
print(f'R13/R14 check: {npass}/{len(steps)} PASS, elapsed {time.time()-t0:.2f}s')