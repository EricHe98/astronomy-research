"""Run each stage in a clean interpreter. Recreates evidence in place."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

STEPS=[
    "test_tess", "census", "release4", "pilot", "history", "forecast", "controls",
    "periods", "excess", "followup", "scale", "coverage", "season_roster",
    "cutouts control", "cutouts pilot", "cutouts remaining", "cutouts new",
    "tess_fit control", "tess_rules control", "tess_fit pilot", "tess_rules pilot",
    "tess_fit remaining", "hardware", "fields", "shape", "series", "seasons",
    "australia", "noirlab", "nsc_epochs", "transfer", "duration", "scan", "figures",
    "sensitivity", "daylight", "audit"
]
BASE=Path(__file__).resolve().parent
# Disallow network requests on a cache replay. A missing response must stop the run.
START="""import os,sys,runpy
def local_only(event,args):
    if event in ('socket.connect','socket.getaddrinfo','socket.sendto'):
        raise RuntimeError('Missing cached input or unexpected network access')
if os.environ['CACHED_ONLY']=='yes':
    sys.addaudithook(local_only)
sys.argv=sys.argv[1:]
sys.path.insert(0,os.path.dirname(sys.argv[0]))
runpy.run_path(sys.argv[0],run_name='__main__')
"""


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cached",action="store_true",help="Fail on a network attempt")
    parser.add_argument("--start",type=int,default=1,choices=range(1,len(STEPS)+1))
    args=parser.parse_args()
    env=dict(os.environ,CACHED_ONLY="yes" if args.cached else "no",
             OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",PYTHONIOENCODING="utf-8")
    for i,step in enumerate(STEPS,1):
        if i<args.start:
            continue
        print(i,"of",len(STEPS),step,flush=True)
        name,*options=step.split()
        result=subprocess.run([sys.executable,"-c",START,str(BASE/(name+".py")),*options],
                              env=env,cwd=BASE.parents[1],capture_output=True)
        if result.returncode:
            sys.stdout.buffer.write(result.stdout[-1500:])
            sys.stderr.buffer.write(result.stderr[-2500:])
            sys.exit(result.returncode)
        if result.stderr:
            sys.stderr.buffer.write(result.stderr[-900:])
    print("Finished",len(STEPS),"stages. Compare regenerated files against the release.")


if __name__=="__main__":
    main()
