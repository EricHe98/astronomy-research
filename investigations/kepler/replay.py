"""Re-run all stages from the checkout root. Raw data are downloaded only on cache misses."""
import hashlib
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
STAGES = ["footprints", "neighbors", "roman", "geometry_check",
          "kepler_files early", "difference early", "paired_check early",
          "kepler_files late", "difference late", "paired_check late",
          "empirical", "tess", "prior", "assess", "figure", "assess --check"]


def hashes():
    return {f.name:hashlib.sha256(f.read_bytes().replace(b"\r\n",b"\n") if f.suffix==".json"
                                  else f.read_bytes()).hexdigest()
            for f in (HERE/"evidence").iterdir() if f.is_file()}


if __name__=="__main__":
    before = hashes()
    for stage in STAGES:
        name,*args = stage.split()
        print("Running",stage,flush=True)
        subprocess.run([sys.executable,str(HERE/(name+".py")),*args],check=True)
    after = hashes()
    changed = sorted(k for k in set(before)|set(after) if before.get(k)!=after.get(k))
    print(len(after),"evidence files. Changed since start",changed)
