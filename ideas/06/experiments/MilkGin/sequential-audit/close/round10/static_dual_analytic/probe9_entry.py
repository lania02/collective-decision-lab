# -*- coding: utf-8 -*-
import json, os
here = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(here, "switch_r10.json"), encoding="utf-8"))
for k, v in d["entry"].items():
    print(k, f"q={v['q']:.5f} kkt_sign={v['kkt']['sign']} qc={v['kkt']['q_center']:.5f} "
             f"qlo={v['kkt']['q_lo']} qhi={v['kkt']['q_hi']} cost={v['kkt']['cost']:.1e}")
print("bracket:", d["entry_bracket"])
