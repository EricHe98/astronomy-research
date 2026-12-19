"""Replay a single stage or the complete investigation in fresh Python processes."""
import argparse
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
import os

HERE = Path(__file__).resolve().parent
STEPS = {
    "catalogue": ["inputs", "forecast", "match", "timing", "legacy", "alternating", "figures"],
    "optical": ["optical_files", "ground", "secondary", "geometry_figure", "audit"],
    "images": ["stamps", "spatial", "fields"],
    "photometry": ["acquire both", "lightcurves early --redo", "lightcurves late --redo",
                   "score early", "score late", "evaluate", "replay", "examples",
                   "order early", "order late"],
    "review": ["ranking", "watch_figure", "check_direct"],
    "scatter": ["stress", "check_scatter"],
}


def hashes():
    return {p.name:sha256(p.read_bytes()).hexdigest() for p in HERE.iterdir()
            if p.is_file() and p.suffix in (".csv",".json",".png")}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage",choices=list(STEPS),nargs="+",default=list(STEPS))
    parser.add_argument("--verify",action="store_true",help="fail if existing evidence files differ")
    parser.add_argument("--workers",type=int,default=None,help="override acquisition worker counts")
    args = parser.parse_args()
    if args.workers is not None:
        assert args.workers>0
    env = dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",
               PYTHONIOENCODING="utf-8")
    before = hashes()
    for group in args.stage:
        for step in STEPS[group]:
            name,*options = step.split()
            if name in ("acquire","stamps") and args.workers is not None:
                options.extend(["--workers",str(args.workers)])
            print("Running",step,flush=True)
            subprocess.run([sys.executable,str(HERE/(name+".py")),*options],
                           check=True,cwd=HERE.parents[1],env=env)
    after = hashes()
    delta = sorted(k for k in before.keys()|after.keys() if before.get(k)!=after.get(k))
    print("Changed evidence files",delta)
    if args.verify and delta:
        raise SystemExit("Investigate differences before using rebuilt evidence.")


if __name__ == "__main__":
    main()
