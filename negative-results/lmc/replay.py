"""Run the public catalog, two-epoch, control and figure stages in decision order."""
from pathlib import Path
import hashlib
import subprocess
import sys

HERE = Path(__file__).resolve().parent
STEPS = ["coverage", "optical", "timing", "catalog", "frames", "field",
         "validation --fetch", "multiband", "colors", "reserve --fetch",
         "validation --extra", "astrometry", "stress", "figure", "check --cache"]


def hashes():
    return {p.name:hashlib.sha256(p.read_bytes().replace(b"\r\n",b"\n")
                                  if p.suffix==".json" else p.read_bytes()).hexdigest()
            for p in HERE.iterdir() if p.suffix in (".png",".json")}


if __name__=="__main__":
    before = hashes()
    for s in STEPS:
        key,*args = s.split()
        print("Replaying",s,flush=True)
        subprocess.run([sys.executable,str(HERE/(key+".py")),*args],check=True)
    after = hashes()
    print(len(after),"products. Files changed since start",
          sorted({k for k in set(before)|set(after) if before.get(k)!=after.get(k)}))
