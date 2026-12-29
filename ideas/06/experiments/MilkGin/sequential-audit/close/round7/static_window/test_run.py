# -*- coding: utf-8 -*-
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cert_bnb

plans = json.load(open(os.path.join(HERE, "..", "..", "round6", "static_window",
                    "witness_cutplane.json"), encoding="utf-8"))
for k in ["1.68", "1.7", "1.75", "1.8", "2.0"]:
    x = plans[k]["x"]
    r = cert_bnb.certify(x, float(plans[k]["kappa"]))
    print(f"κ={k} ψ/c={r['psi_c_float']:.6f} U/c={r['U_c_float']:.6f} "
          f"margin={r['margin_c_float']:.6f} boxes={r['boxes']} PASS={r['PASS']}")
    for ch, v in r["chambers"].items():
        print(f"    {ch}: U/c={v['U_c_float']:.6f} boxes={v['boxes']} closed={v['closed']}")
