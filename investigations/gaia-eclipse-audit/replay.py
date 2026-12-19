"""Reproduce the published stages, each in a fresh interpreter.

No arguments run only offline tests. An explicit stage runs archive-dependent code.
"""
from pathlib import Path
import argparse
import os
import subprocess
import sys
import time
from hashlib import sha256

HERE=Path(__file__).resolve().parent
STAGES={
    "selection":["catalogues","footprints","models","samples","links","physical","acquire --visit plan"],
    "optical":["gaia_download","optical","ogle","short_links","short_series",
               "dr3_download","paired","paired_stress"],
    "outside":["outer_select","outer_download both","outside","comparable"],
    "geometry":["axis_frames","directions","astrometry","axis_test","axis_stress"],
    "archive":["acquire --workers 8"],
    "roman":["register --redo","roman","joint"],
    "labels":["labels"],
    "images":["images","illustrations","population","width_figure"],
    "check":["test_optical","test_roman","test_diagnostics","verify"],
}


def snapshot():
    return {p.name:sha256(p.read_bytes()).hexdigest() for p in HERE.iterdir()
            if p.suffix in [".csv",".png"]}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stages",nargs="*",help="Selection of "+", ".join(STAGES)+" or all")
    p.add_argument("--check-existing",action="store_true",help="Fail if existing evidence changes")
    a=p.parse_args()
    tasks=a.stages or ["check"]
    if tasks==["all"]:
        tasks=list(STAGES)
    if not set(tasks)<=set(STAGES):
        p.error("Unknown stage")
    env=os.environ.copy()
    env.update(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",PYTHONIOENCODING="utf-8")
    before=snapshot()
    for k in tasks:
        start=time.monotonic()
        for call in STAGES[k]:
            script,*args=call.split()
            print("RUN",k,call,flush=True)
            subprocess.run([sys.executable,str(HERE/(script+".py")),*args],env=env,
                           cwd=HERE.parents[1],check=True)
        print("PASS",k,round(time.monotonic()-start,1),"seconds",flush=True)
    after=snapshot()
    changed=sorted(name for name,h in before.items() if after.get(name)!=h)
    print("Evidence files",len(after),"changed",changed,flush=True)
    if a.check_existing and changed:
        raise RuntimeError("Review the differences before treating the replay as identical.")


if __name__=="__main__":
    main()
