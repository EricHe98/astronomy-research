"""Rebuild the analysis, check gates and compare products against the saved run."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import subprocess
import sys

HERE = Path(__file__).resolve().parent
GROUPS = ["webb1","roman1","webb2","roman2"]
OUTPUTS = ["early.json","all.json","forward.json","colour.json","lens.png"]


def run(script,*args):
    subprocess.run([sys.executable,str(HERE/(script+".py")),*args],check=True,
                   env={**os.environ,"OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1"})


def digest():
    return {s:hashlib.sha256((HERE/s).read_bytes()).hexdigest() for s in OUTPUTS if (HERE/s).exists()}


def gates():
    data = json.loads((HERE/"all.json").read_text())
    early = json.loads((HERE/"early.json").read_text())
    web = data["webb"]
    assert early["webb"]["F115W"]==web["F115W"][:1]
    epochs = [e for e in web["epochs"] if e["band"]=="F115W"]
    pairs = web["F115W"]
    assert len(epochs)==len(pairs)==3
    assert all(.8<t["span"][0]<=t["span"][1]<1.4 for t in epochs)
    assert all(.6<t["response_min"]<=t["response_max"]<1.05 for t in epochs)
    assert all(t["max_control"]<4 and t["control_rms"]<2 for t in pairs)
    assert all(t["worst_factor"]<1.5 for t in pairs)
    assert abs(pairs[0]["score"])<5
    for name,g in data["roman"].items():
        assert early["roman"][name]["early"]==g["early"]
        assert abs(g["comparison"]["score"])<5
        late = g["late"]
        assert all(g[k]["excess"]>0 for k in g if k.startswith("2026-12"))
        assert late["worst_score"]>0
        assert .36<=late["null_recovery"][0]<=late["null_recovery"][1]<=.56
        assert .35<=late["injection_response"][0]<=late["injection_response"][1]<=.65
        assert (late["score"]>=3)==(name=="F062")
    assert json.loads((HERE/"forward.json").read_text())["n"]==12
    print("Webb coarse stability passed. Temporal detections failed. Roman two-band gate failed.")


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--fetch",action="store_true",help="Fetch missing stamps from the frozen list")
    args = parser.parse_args()
    previous = digest()
    for group in GROUPS:
        if args.fetch:
            run("images",group)
        run("measure",group)
    for stage in ["early","all"]:
        run("compare",stage)
    for script in ["forward","colour","figure"]:
        run(script)
    gates()
    current = digest()
    assert len(current)==len(OUTPUTS)
    changed = [k for k,v in previous.items() if current[k]!=v]
    if changed:
        raise SystemExit("Products changed, inspect for environment or input drift: "+", ".join(changed))
    print("Products checked",len(current),"compared to previous bytes",len(previous))
