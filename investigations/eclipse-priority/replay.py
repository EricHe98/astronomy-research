"""Rebuild all analysis outputs. Network use requires --download."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import runpy
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parent
ORDER="""pilot census associations links models literature precursor
bulk3 bulk4_index bulk4 assemble test_scores scores test_policy
test_ground_phase orbits references uncertainty comparison guard clock_audit
selection_effects physical optical optical_scores ground_summary replacement figures""".split()


def deny_network(*args,**kwargs):
    raise FileNotFoundError("Missing cached public input. Use --download in a fresh checkout.")


def snapshot():
    return {p.name:sha256(p.read_bytes()).hexdigest() for p in ROOT.iterdir()
            if p.suffix in (".csv",".png")}


def main():
    p=argparse.ArgumentParser()
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument("--cached",action="store_true",help="Rebuild from the complete local cache")
    g.add_argument("--download",action="store_true",help="Allow missing downloads, about 58 GB total")
    g.add_argument("--local-script",choices=ORDER,help=argparse.SUPPRESS)
    opts=p.parse_args()
    if opts.local_script:
        import requests
        requests.sessions.Session.request=deny_network
        sys.argv=[str(ROOT/(opts.local_script+".py"))]
        runpy.run_path(sys.argv[0],run_name="__main__")
        return
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",
             PYTHONIOENCODING="utf-8",MPLBACKEND="Agg")
    cache=ROOT.parents[1]/"data/cache/eclipse-priority"
    cache.mkdir(exist_ok=True,parents=True)
    initial=snapshot()
    start=time.monotonic()
    for tag in ORDER:
        print(tag,round(time.monotonic()-start,1),"s",flush=True)
        cmd=[sys.executable]
        if opts.cached:
            cmd+=[str(ROOT/"replay.py"),"--local-script",tag]
        else:
            cmd+=[str(ROOT/(tag+".py"))]
        with (cache/("log_"+tag+".txt")).open("w",encoding="utf-8") as log:
            job=subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT)
        if job.returncode:
            print((cache/("log_"+tag+".txt")).read_text(encoding="utf-8")[-1400:])
            raise RuntimeError(tag)
    rebuilt=snapshot()
    different=[n for n in sorted(set(rebuilt)|set(initial)) if initial.get(n)!=rebuilt.get(n)]
    print("Evidence files",len(rebuilt),"changed",different,"elapsed seconds",round(time.monotonic()-start,1))
    if different:
        raise SystemExit("Review the differences before using the rebuilt results")


if __name__=="__main__":
    main()
